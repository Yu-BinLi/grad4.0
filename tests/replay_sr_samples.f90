program case21
    use mpi
    use sr_solver
    use iso_fortran_env, only: dp=>real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    type(sr_context) :: ctx
    type(sr_result) :: old,new
    integer,parameter :: nb=16,ns=16,p=512,n=10008
    real(dp),allocatable :: raw(:,:),cov(:,:),energy(:),mean(:),force(:),x(:),y(:)
    real(dp) :: err0,err1,diff,refnorm
    integer :: r,nr,ierr,stat,k,j,b,s,ix,unit,i0,dl,info,nlocal
    character(512) :: folder,path,line
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,r,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,nr,ierr)
    call get_environment_variable('DATA21',folder)
    nlocal=0
    do k=r,23,nr
        nlocal=nlocal+417
    enddo
    call sr_allocate(ctx,nb,ns,nlocal,MPI_COMM_WORLD,stat)
    if(stat/=0) error stop 'bad allocation'
    allocate(raw(p,nlocal),cov(p,p),energy(nlocal),mean(p),force(p),x(p),y(p))
    raw=0
    j=0
    do k=r,23,nr
        write(path,'(a,"/SR_samples_state0_rank",i0,".dat")') trim(folder),k
        open(newunit=unit,file=path,status='old',action='read')
        read(unit,'(a)') line
        read(unit,'(a)') line
        do ix=1,417
            j=j+1
            read(unit,*) dl,ctx%energy(j),ctx%state(:,j),((ctx%jac(b,j,s),b=1,nb),s=1,ns)
            if(dl/=ix) error stop 'data sequence'
            do s=1,ns
                i0=(2*(s-1)+ctx%state(s,j)-1)*nb
                raw(i0+1:i0+nb,j)=ctx%jac(:,j,s)
            enddo
        enddo
        close(unit)
    enddo
    ! Independent dense construction from the original ungrouped derivative rows.
    mean=sum(raw,dim=2)
    call MPI_Allreduce(MPI_IN_PLACE,mean,p,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    do j=1,nlocal
        raw(:,j)=raw(:,j)-mean/real(n,dp)
    enddo
    energy=ctx%energy
    call dgemm('N','T',p,p,nlocal,1.0_dp/n,raw,p,raw,p,0.0_dp,cov,p)
    call MPI_Allreduce(MPI_IN_PLACE,cov,p*p,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    call dgemv('N',p,nlocal,16.0_dp/n,raw,p,energy,1,0.0_dp,force,1)
    call MPI_Allreduce(MPI_IN_PLACE,force,p,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
    do j=1,p
        cov(j,j)=cov(j,j)+1d-3
    enddo
    call dposv('U',p,1,cov,p,force,p,info)
    if(info/=0) error stop 'dense solve'
    call sr_prepare(ctx,1d-3,stat)
    if(stat/=0.or.ctx%ntotal/=n) error stop 'prepare'
    ctx%rhs=ctx%rhs*16.0_dp
    call sr_sample_pcg(ctx,16.0_dp,x,1d-10,1d-13,1000,old,.false.)
    call sr_sample_pcg(ctx,16.0_dp,y,1d-10,1d-13,1000,new,.true.)
    refnorm=norm2(force)
    err0=norm2(x-force)/refnorm
    err1=norm2(y-force)/refnorm
    diff=norm2(y-x)/refnorm
    if(r==0) write(*,*) 'REAL21',nr,n,old%status,new%status,old%iterations,new%iterations,err0,err1,diff, &
             old%residual_norm/old%rhs_norm,new%residual_norm/new%rhs_norm
    if(.not.all(ieee_is_finite([err0,err1,diff])).or.max(err0,err1,diff)>1d-7) error stop 'wrong step'
    if(new%status/=0.or.old%status/=0.or.new%residual_norm>max(1d-13,1d-10*new%rhs_norm)) error stop 'residual'
    call sr_release(ctx)
    call MPI_Finalize(ierr)
end program
