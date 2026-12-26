program perf21
    use mpi
    use sr_solver
    use iso_fortran_env, only: dp=>real64
    implicit none
    integer :: i,r,nr,ierr,passes
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,r,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,nr,ierr)
    call one(6561,36,(10000+nr-1)/nr,20,1)
    call MPI_Finalize(ierr)
contains
    subroutine one(nb,ns,nl,limit,part)
        use ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: nb,ns,nl,limit,part
        type(sr_context) :: ctx
        type(sr_result) :: result
        real(dp),allocatable :: x(:),ref(:)
        integer,allocatable :: seeds(:)
        integer :: length,stat,k,pass,s,j,i,count
        real(dp) :: t,delta,worst,v,scale,score(4),init,den,err
        logical :: split
        call sr_allocate(ctx,nb,ns,nl,MPI_COMM_WORLD,stat)
        if(stat/=0)error stop 'allocation failed'
        allocate(x(ctx%nparam),ref(ctx%nparam))
        call random_seed(size=length)
        allocate(seeds(length))
        seeds=[(12345+982451*r+37*i,i=1,length)]
        call random_seed(put=seeds)
        scale=1.0_dp/sqrt(real(nb*ns,dp))
        do s=1,ns
            do j=1,nl
                call random_number(v)
                ctx%state(s,j)=merge(1,2,v<.5_dp)
                call random_number(ctx%jac(:,j,s))
                ctx%jac(:,j,s)=scale*(ctx%jac(:,j,s)-0.5_dp)
                ! Deliberately nonuniform column norms to measure many iterations to convergence.
                do k=1,min(nb,64)
                    ctx%jac(k,j,s)=ctx%jac(k,j,s)*(1.0_dp+1500.0_dp*exp(-real(k-1,dp)/10.0_dp))
                enddo
            enddo
        enddo
        call random_number(ctx%energy)
        ctx%energy=ctx%energy-.5_dp
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
        t=MPI_Wtime()
        call sr_prepare(ctx,1d-3,stat)
        if(stat/=0)error stop 'prepare failed'
        ctx%rhs=ctx%rhs*576.0_dp
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
        init=MPI_Wtime()-t
        if(r==0)then
            write(*,*)'READY21',nr,nb,ns,nl,init
            flush(6)
        endif
        do pass=1,2
            split=(pass==2)
            call MPI_Barrier(MPI_COMM_WORLD,ierr)
            t=MPI_Wtime()
            call sr_sample_pcg(ctx,576.0_dp,x,1d-8,1d-12,1000,result,split)
            delta=MPI_Wtime()-t
            call MPI_Allreduce(delta,worst,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
            if(result%status/=SR_SUCCESS)error stop 'true residual failure'
            if(pass==1)ref=x
            err=norm2(x-ref)/norm2(ref)
            if(.not.ieee_is_finite(err).or.err>1d-7)error stop 'solution mismatch'
            if(r==0)then
                write(*,*)'SOLVE21',nb,ns,nl,nr,split,result%iterations,worst,err,result%residual_norm/result%rhs_norm
                flush(6)
            endif
        enddo
        call sr_release(ctx)
    end subroutine
end program
