module sr_solver
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use mpi
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter, public :: SR_SUCCESS=0, SR_ZERO_RHS=1, SR_MAXITER=2
    integer, parameter, public :: SR_NONFINITE=3, SR_BREAKDOWN=4, SR_INVALID=5
    type, public :: sr_result
        integer :: status=SR_INVALID, iterations=0
        ! Residual of the last attempted iterate; a failed solve discards that iterate and returns x=0.
        real(dp) :: residual_norm=huge(1.0_dp), rhs_norm=0.0_dp
    end type
    type, public :: sr_context
        integer :: nblock=0, nsite=0, nlocal=0, nparam=0, comm=MPI_COMM_NULL
        integer, private :: node_comm=MPI_COMM_NULL, leader_comm=MPI_COMM_NULL, node_rank=0
        integer(int64) :: ntotal=0_int64
        logical :: prepared=.false.
        ! Only the occupied physical slice is stored. prepare centers the columns
        ! and groups them by spin at each site; state and energy stay in sample order.
        ! Vector index: block + nblock*((physical-1)+2*(site-1)).
        real(dp), allocatable :: jac(:,:,:), energy(:), mean(:), rhs(:), diagonal(:)
        integer, allocatable :: state(:,:)
        integer, allocatable, private :: sample_order(:,:), up_count(:)
        real(dp) :: energy_mean=0.0_dp, shift=0.0_dp
        real(dp), allocatable, private :: send(:), received(:), projected(:), weights(:)
        real(dp), allocatable, private :: r(:), z(:), direction(:), applied(:), residual_work(:)
    end type
    public :: sr_allocate, sr_prepare, sr_apply, sr_pcg, sr_sample_pcg, sr_release
    interface
        subroutine dgemv(trans,m,n,alpha,a,lda,x,incx,beta,y,incy)
            import dp
            character(1), intent(in) :: trans
            integer, intent(in) :: m,n,lda,incx,incy
            real(dp), intent(in) :: alpha,beta,a(lda,*),x(*)
            real(dp), intent(inout) :: y(*)
        end subroutine
    end interface
contains
    subroutine sr_allocate(ctx,nblock,nsite,nlocal,comm,status)
        type(sr_context), intent(inout) :: ctx
        integer, intent(in) :: nblock,nsite,nlocal,comm
        integer, intent(out) :: status
        integer :: bad,global_bad,ierr,dimensions(2),minimum(2),maximum(2),allocation_status
        integer(int64) :: local_count
        ! Reallocation also releases communicators owned by a previous solve.
        if(ctx%comm/=MPI_COMM_NULL) call sr_release(ctx)
        bad=0
        if(nblock<=0.or.nsite<=0.or.nlocal<0) bad=SR_INVALID
        call MPI_Allreduce(bad,global_bad,1,MPI_INTEGER,MPI_MAX,comm,ierr)
        status=global_bad
        if(status/=SR_SUCCESS) return
        dimensions=[nblock,nsite]
        call MPI_Allreduce(dimensions,minimum,2,MPI_INTEGER,MPI_MIN,comm,ierr)
        call MPI_Allreduce(dimensions,maximum,2,MPI_INTEGER,MPI_MAX,comm,ierr)
        if(any(minimum/=maximum)) then
            status=SR_INVALID
            return
        endif
        ctx%nblock=nblock
        ctx%nsite=nsite
        ctx%nlocal=nlocal
        ctx%nparam=2*nblock*nsite
        ctx%comm=comm
        local_count=int(nlocal,int64)
        call MPI_Allreduce(local_count,ctx%ntotal,1,MPI_INTEGER8,MPI_SUM,comm,ierr)
        if(ctx%ntotal<=0_int64) then
            status=SR_INVALID
            return
        endif
        allocate(ctx%jac(nblock,nlocal,nsite),ctx%state(nsite,nlocal),ctx%energy(nlocal), &
            ctx%mean(ctx%nparam),ctx%rhs(ctx%nparam),ctx%diagonal(ctx%nparam), &
            ctx%send(2*ctx%nparam+1),ctx%received(2*ctx%nparam+1), &
            ctx%projected(nlocal),ctx%weights(nlocal),ctx%sample_order(nlocal,nsite),ctx%up_count(nsite), &
            ctx%r(ctx%nparam),ctx%z(ctx%nparam),ctx%direction(ctx%nparam), &
            ctx%applied(ctx%nparam),ctx%residual_work(ctx%nparam),stat=allocation_status)
        bad=SR_SUCCESS
        if(allocation_status/=0) bad=SR_INVALID
        call MPI_Allreduce(bad,status,1,MPI_INTEGER,MPI_MAX,comm,ierr)
        if(status/=SR_SUCCESS) then
            call sr_release(ctx)
        else if(ctx%nparam>=524288) then
            ! The first measured multi-node gain is at a 4 MiB packed vector.
            call setup_node_reductions(ctx)
        endif
    end subroutine

    subroutine setup_node_reductions(ctx)
        type(sr_context), intent(inout) :: ctx
        integer :: ierr,rank,ranks,leader_count,is_leader,color
        call MPI_Comm_rank(ctx%comm,rank,ierr)
        call MPI_Comm_size(ctx%comm,ranks,ierr)
        call MPI_Comm_split_type(ctx%comm,MPI_COMM_TYPE_SHARED,rank,MPI_INFO_NULL,ctx%node_comm,ierr)
        call MPI_Comm_rank(ctx%node_comm,ctx%node_rank,ierr)
        is_leader=merge(1,0,ctx%node_rank==0)
        call MPI_Allreduce(is_leader,leader_count,1,MPI_INTEGER,MPI_SUM,ctx%comm,ierr)
        if(leader_count==1.or.leader_count==ranks) then
            call MPI_Comm_free(ctx%node_comm,ierr)
            return
        endif
        color=merge(0,MPI_UNDEFINED,ctx%node_rank==0)
        call MPI_Comm_split(ctx%comm,color,rank,ctx%leader_comm,ierr)
    end subroutine

    subroutine sr_prepare(ctx,shift,status)
        type(sr_context), intent(inout) :: ctx
        real(dp), intent(in) :: shift
        integer, intent(out) :: status
        integer :: bad,ierr,rank,source,sample,site,physical,first,last,nb,p
        real(dp) :: count_total,delta_energy
        if(ctx%comm==MPI_COMM_NULL) then
            status=SR_INVALID
            return
        endif
        bad=SR_SUCCESS
        if(.not.allocated(ctx%jac).or.ctx%prepared) bad=SR_INVALID
        if(.not.ieee_is_finite(shift)) then
            bad=SR_NONFINITE
        else if(shift<=0.0_dp) then
            bad=SR_INVALID
        endif
        if(allocated(ctx%jac)) then
            if(.not.all(ieee_is_finite(ctx%jac)).or..not.all(ieee_is_finite(ctx%energy))) bad=SR_NONFINITE
            if(any(ctx%state<1).or.any(ctx%state>2)) bad=SR_INVALID
        endif
        call MPI_Allreduce(bad,status,1,MPI_INTEGER,MPI_MAX,ctx%comm,ierr)
        if(status/=SR_SUCCESS) return
        nb=ctx%nblock
        p=ctx%nparam
        count_total=real(ctx%ntotal,dp)
        call MPI_Comm_rank(ctx%comm,rank,ierr)
        source=huge(1)
        if(ctx%nlocal>0) source=rank
        call MPI_Allreduce(MPI_IN_PLACE,source,1,MPI_INTEGER,MPI_MIN,ctx%comm,ierr)
        ctx%received=0.0_dp
        if(rank==source) then
            do site=1,ctx%nsite
                first=nb*((ctx%state(site,1)-1)+2*(site-1))+1
                ctx%received(first:first+nb-1)=ctx%jac(:,1,site)
            enddo
            ctx%received(p+1)=ctx%energy(1)
        endif
        call MPI_Bcast(ctx%received,p+1,MPI_DOUBLE_PRECISION,source,ctx%comm,ierr)
        ctx%mean=ctx%received(1:p)
        ctx%energy_mean=ctx%received(p+1)
        ! Sum deviations from one global anchor, avoiding large raw moment sums.
        ctx%send=0.0_dp
        do sample=1,ctx%nlocal
            do site=1,ctx%nsite
                do physical=1,2
                    first=nb*((physical-1)+2*(site-1))+1
                    last=first+nb-1
                    if(ctx%state(site,sample)==physical) then
                        ctx%send(first:last)=ctx%send(first:last)+(ctx%jac(:,sample,site)-ctx%mean(first:last))
                    else
                        ctx%send(first:last)=ctx%send(first:last)-ctx%mean(first:last)
                    endif
                enddo
            enddo
            ctx%send(p+1)=ctx%send(p+1)+(ctx%energy(sample)-ctx%energy_mean)
        enddo
        call MPI_Allreduce(ctx%send,ctx%received,p+1,MPI_DOUBLE_PRECISION,MPI_SUM,ctx%comm,ierr)
        ctx%mean=ctx%mean+ctx%received(1:p)/count_total
        ctx%energy_mean=ctx%energy_mean+ctx%received(p+1)/count_total
        ctx%send=0.0_dp
        do sample=1,ctx%nlocal
            delta_energy=ctx%energy(sample)-ctx%energy_mean
            do site=1,ctx%nsite
                first=nb*((ctx%state(site,sample)-1)+2*(site-1))+1
                ctx%jac(:,sample,site)=ctx%jac(:,sample,site)-ctx%mean(first:first+nb-1)
                do physical=1,2
                    first=nb*((physical-1)+2*(site-1))+1
                    last=first+nb-1
                    if(ctx%state(site,sample)==physical) then
                        ctx%send(first:last)=ctx%send(first:last)+ctx%jac(:,sample,site)*delta_energy
                        ctx%send(p+first:p+last)=ctx%send(p+first:p+last)+ctx%jac(:,sample,site)**2
                    else
                        ctx%send(first:last)=ctx%send(first:last)-ctx%mean(first:last)*delta_energy
                        ctx%send(p+first:p+last)=ctx%send(p+first:p+last)+ctx%mean(first:last)**2
                    endif
                enddo
            enddo
        enddo
        call MPI_Allreduce(ctx%send,ctx%received,2*p,MPI_DOUBLE_PRECISION,MPI_SUM,ctx%comm,ierr)
        ctx%rhs=ctx%received(1:p)/count_total
        ctx%diagonal=ctx%received(p+1:2*p)/count_total+shift
        ctx%shift=shift
        status=SR_SUCCESS
        if(.not.all(ieee_is_finite(ctx%rhs)).or..not.all(ieee_is_finite(ctx%diagonal))) status=SR_NONFINITE
        if(status==SR_SUCCESS) call group_site_columns(ctx)
        ctx%prepared=status==SR_SUCCESS
    end subroutine

    subroutine group_site_columns(ctx)
        type(sr_context), intent(inout) :: ctx
        real(dp) :: column(ctx%nblock)
        integer :: site,left,right,sample
        ! Partition in place. Only one column of scratch storage is needed.
        do site=1,ctx%nsite
            do sample=1,ctx%nlocal
                ctx%sample_order(sample,site)=sample
            enddo
            left=1
            right=ctx%nlocal
            do while(left<=right)
                if(ctx%state(site,ctx%sample_order(left,site))==1) then
                    left=left+1
                else if(ctx%state(site,ctx%sample_order(right,site))==2) then
                    right=right-1
                else
                    column=ctx%jac(:,left,site)
                    ctx%jac(:,left,site)=ctx%jac(:,right,site)
                    ctx%jac(:,right,site)=column
                    sample=ctx%sample_order(left,site)
                    ctx%sample_order(left,site)=ctx%sample_order(right,site)
                    ctx%sample_order(right,site)=sample
                    left=left+1
                    right=right-1
                endif
            enddo
            ctx%up_count(site)=left-1
        enddo
    end subroutine

    subroutine project_samples(ctx,x)
        type(sr_context), intent(inout) :: ctx
        real(dp), intent(in) :: x(:)
        integer :: site,physical,col,sample,first,last,nb,edges(0:2),lo,width
        real(dp) :: absent_projection(2)
        nb=ctx%nblock
        ctx%projected=0.0_dp
        do site=1,ctx%nsite
            edges=[0,ctx%up_count(site),ctx%nlocal]
            do physical=1,2
                first=nb*((physical-1)+2*(site-1))+1
                last=first+nb-1
                absent_projection(physical)=dot_product(ctx%mean(first:last),x(first:last))
            enddo
            do physical=1,2
                lo=edges(physical-1)+1
                width=edges(physical)-lo+1
                if(width==0) cycle
                first=nb*((physical-1)+2*(site-1))+1
                call dgemv('T',nb,width,1.0_dp,ctx%jac(:,lo:edges(physical),site),nb,x(first:),1, &
                    0.0_dp,ctx%weights(lo:),1)
                do col=lo,edges(physical)
                    sample=ctx%sample_order(col,site)
                    ctx%projected(sample)=ctx%projected(sample)+ctx%weights(col)-absent_projection(3-physical)
                enddo
            enddo
        enddo
    end subroutine

    subroutine reduce_transpose(ctx,bad,status)
        type(sr_context), intent(inout) :: ctx
        integer, intent(inout) :: bad
        integer, intent(out) :: status
        integer :: site,physical,col,first,last,nb,p,ierr,edges(0:2),lo,width
        real(dp) :: group_sum(2)
        nb=ctx%nblock
        p=ctx%nparam
        ctx%send(1:p+2)=0.0_dp
        if(bad==SR_SUCCESS.and.ctx%nlocal>0) then
            do site=1,ctx%nsite
                edges=[0,ctx%up_count(site),ctx%nlocal]
                do col=1,ctx%nlocal
                    ctx%weights(col)=ctx%projected(ctx%sample_order(col,site))
                enddo
                group_sum=[sum(ctx%weights(1:edges(1))),sum(ctx%weights(edges(1)+1:ctx%nlocal))]
                do physical=1,2
                    first=nb*((physical-1)+2*(site-1))+1
                    last=first+nb-1
                    lo=edges(physical-1)+1
                    width=edges(physical)-lo+1
                    if(width>0) call dgemv('N',nb,width,1.0_dp,ctx%jac(:,lo:edges(physical),site),nb, &
                        ctx%weights(lo:),1,0.0_dp,ctx%send(first:),1)
                    ctx%send(first:last)=ctx%send(first:last)-ctx%mean(first:last)*group_sum(3-physical)
                enddo
            enddo
            if(.not.all(ieee_is_finite(ctx%send(1:p)))) bad=SR_NONFINITE
        endif
        if(bad/=SR_SUCCESS) ctx%send(1:p)=0.0_dp
        if(bad==SR_NONFINITE) ctx%send(p+1)=1.0_dp
        if(bad==SR_INVALID) ctx%send(p+2)=1.0_dp
        ! Carry the two status flags through the same sum as the metric product.
        if(ctx%node_comm==MPI_COMM_NULL) then
            call MPI_Allreduce(ctx%send,ctx%received,p+2,MPI_DOUBLE_PRECISION,MPI_SUM,ctx%comm,ierr)
        else
            call MPI_Reduce(ctx%send,ctx%received,p+2,MPI_DOUBLE_PRECISION,MPI_SUM,0,ctx%node_comm,ierr)
            if(ctx%node_rank==0) then
                call MPI_Allreduce(MPI_IN_PLACE,ctx%received,p+2,MPI_DOUBLE_PRECISION,MPI_SUM,ctx%leader_comm,ierr)
            endif
            call MPI_Bcast(ctx%received,p+2,MPI_DOUBLE_PRECISION,0,ctx%node_comm,ierr)
        endif
        status=SR_SUCCESS
        if(ctx%received(p+2)>0.0_dp) then
            status=SR_INVALID
            return
        endif
        if(ctx%received(p+1)>0.0_dp) then
            status=SR_NONFINITE
            return
        endif
    end subroutine

    subroutine sr_apply(ctx,x,y,status)
        type(sr_context), intent(inout) :: ctx
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y(:)
        integer, intent(out) :: status
        integer :: bad
        y=0.0_dp
        if(ctx%comm==MPI_COMM_NULL.or..not.allocated(ctx%send)) then
            status=SR_INVALID
            return
        endif
        bad=SR_SUCCESS
        if(.not.ctx%prepared.or.size(x)/=ctx%nparam.or.size(y)/=ctx%nparam) bad=SR_INVALID
        if(.not.all(ieee_is_finite(x))) bad=SR_NONFINITE
        if(bad==SR_SUCCESS) call project_samples(ctx,x)
        call reduce_transpose(ctx,bad,status)
        if(status/=SR_SUCCESS) return
        y=ctx%received(1:ctx%nparam)/real(ctx%ntotal,dp)+ctx%shift*x
        if(.not.all(ieee_is_finite(y))) status=SR_NONFINITE
    end subroutine

    subroutine sample_diagonal(ctx,diagonal)
        type(sr_context), intent(in) :: ctx
        real(dp), intent(out) :: diagonal(:)
        integer :: site,spin,first,col,sample,edges(0:2),nb
        real(dp) :: absent
        nb=ctx%nblock
        diagonal=0.0_dp
        do site=1,ctx%nsite
            edges=[0,ctx%up_count(site),ctx%nlocal]
            do spin=1,2
                first=nb*((2-spin)+2*(site-1))+1
                absent=dot_product(ctx%mean(first:first+nb-1),ctx%mean(first:first+nb-1))
                do col=edges(spin-1)+1,edges(spin)
                    sample=ctx%sample_order(col,site)
                    diagonal(sample)=diagonal(sample)+absent+ &
                        dot_product(ctx%jac(:,col,site),ctx%jac(:,col,site))
                enddo
            enddo
        enddo
        diagonal=ctx%shift+diagonal/real(ctx%ntotal,dp)
    end subroutine

    ! For centered sample rows J and energies e, solve
    ! (J J^T/N + shift I)y = force_scale*e, and accumulate x = J^T y/N.
    ! The stopping certificate always uses the original parameter-space equation.
    subroutine sr_sample_pcg(ctx,force_scale,x,rtol,atol,maxiter,result,distributed)
        type(sr_context), intent(inout) :: ctx
        real(dp), intent(in) :: force_scale,rtol,atol
        real(dp), intent(out) :: x(:)
        integer, intent(in) :: maxiter
        type(sr_result), intent(out) :: result
        logical, optional, intent(in) :: distributed
        integer :: enabled
        real(dp), allocatable :: diagonal(:),residual(:),direction(:),applied(:),preconditioned(:)
        real(dp) :: tolerance,rho,rho_new,curvature,alpha,initial_rho
        integer :: ierr,iteration,status,bad
        result=sr_result()
        x=0.0_dp
        if(.not.ctx%prepared.or.size(x)/=ctx%nparam.or.maxiter<0) return
        if(.not.all(ieee_is_finite([force_scale,rtol,atol]))) then
            result%status=SR_NONFINITE
            return
        endif
        if(rtol<0.or.atol<0) return
        result%rhs_norm=norm2(ctx%rhs)
        result%residual_norm=result%rhs_norm
        if(.not.ieee_is_finite(result%rhs_norm)) then
            result%status=SR_NONFINITE
            return
        endif
        tolerance=max(atol,rtol*result%rhs_norm)
        if(result%rhs_norm<=tolerance) then
            result%status=merge(SR_ZERO_RHS,SR_SUCCESS,result%rhs_norm==0.0_dp)
            return
        endif
        result%status=SR_MAXITER
        if(maxiter==0) return
        enabled=0
        if(present(distributed)) enabled=merge(1,0,distributed)
        ! One collective decision, even if an MPI launcher drops an env var.
        call MPI_Allreduce(MPI_IN_PLACE,enabled,1,MPI_INTEGER,MPI_MIN,ctx%comm,ierr)
        if(enabled==1.and.ctx%ntotal<int(huge(1),int64)) then
            call shard_solve(ctx,force_scale,x,rtol,maxiter,tolerance,result)
            if(result%status/=SR_INVALID) return
            ! A temporary allocation failed collectively. Use the original layout.
            result%status=SR_MAXITER
        endif
        allocate(diagonal(ctx%nlocal),residual(ctx%nlocal),direction(ctx%nlocal), &
                 applied(ctx%nlocal),preconditioned(ctx%nlocal))
        call sample_diagonal(ctx,diagonal)
        residual=force_scale*(ctx%energy-ctx%energy_mean)
        preconditioned=residual/diagonal
        direction=preconditioned
        rho=dot_product(residual,preconditioned)
        call MPI_Allreduce(MPI_IN_PLACE,rho,1,MPI_DOUBLE_PRECISION,MPI_SUM,ctx%comm,ierr)
        initial_rho=rho
        do iteration=1,maxiter
            if(.not.ieee_is_finite(rho).or.rho<=0.0_dp) then
                result%status=SR_BREAKDOWN
                exit
            endif
            bad=SR_SUCCESS
            ctx%projected=direction
            call reduce_transpose(ctx,bad,status)
            if(status/=SR_SUCCESS) then
                result%status=status
                exit
            endif
            ctx%applied=ctx%received(1:ctx%nparam)/real(ctx%ntotal,dp)
            call project_samples(ctx,ctx%applied)
            applied=ctx%projected+ctx%shift*direction
            curvature=dot_product(direction,applied)
            call MPI_Allreduce(MPI_IN_PLACE,curvature,1,MPI_DOUBLE_PRECISION,MPI_SUM,ctx%comm,ierr)
            if(.not.ieee_is_finite(curvature).or.curvature<=0.0_dp) then
                result%status=SR_BREAKDOWN
                exit
            endif
            alpha=rho/curvature
            x=x+alpha*ctx%applied
            residual=residual-alpha*applied
            preconditioned=residual/diagonal
            rho_new=dot_product(residual,preconditioned)
            call MPI_Allreduce(MPI_IN_PLACE,rho_new,1,MPI_DOUBLE_PRECISION,MPI_SUM,ctx%comm,ierr)
            result%iterations=iteration
            if(mod(iteration,20)==0.or.iteration==maxiter.or.rho_new<=rtol**2*initial_rho) then
                call sr_apply(ctx,x,ctx%residual_work,status)
                if(status/=SR_SUCCESS) then
                    result%status=status
                    exit
                endif
                result%residual_norm=norm2(ctx%rhs-ctx%residual_work)
                if(result%residual_norm<=tolerance) then
                    result%status=SR_SUCCESS
                    return
                endif
            endif
            direction=preconditioned+(rho_new/rho)*direction
            rho=rho_new
        enddo
        x=0.0_dp
    end subroutine

    ! Sample-space PCG can store a column slice of J for ALL samples on each
    ! rank.  The original row layout remains available for sr_apply, so every
    ! candidate solution is checked against the original parameter equation.
    ! Split only the virtual index, into equal-width tiles within each site.
    subroutine shard_build(ctx,v,counts,offsets,diag,rhs,scale,status)
        type(sr_context), intent(in) :: ctx
        type(sr_context), intent(out) :: v
        integer, allocatable, intent(out) :: counts(:),offsets(:)
        real(dp), allocatable, intent(out) :: diag(:),rhs(:)
        real(dp), intent(in) :: scale
        integer, intent(out) :: status
        integer :: me,nr,ierr,w,nt,ng,ntile,base,extra,nb,sub,dst,src,step
        integer :: g,site,k,j,src_col,lo,ix,beg,rec,send_len,recv_len
        integer :: st(MPI_STATUS_SIZE),rc,bad
        integer, allocatable :: rows(:),start(:),back(:)
        integer(int64) :: capacity
        real(dp), allocatable :: tx(:),rx(:),part(:)
        call MPI_Comm_rank(ctx%comm,me,ierr)
        call MPI_Comm_size(ctx%comm,nr,ierr)
        nb=ctx%nblock
        ng=int(ctx%ntotal)
        w=min(256,nb)
        do while(w>1)
            if(mod(nb,w)==0.and.(nb/w)*ctx%nsite>=nr) exit
            w=w-1
        enddo
        sub=nb/w
        nt=sub*ctx%nsite
        base=nt/nr
        extra=mod(nt,nr)
        allocate(rows(0:nr-1),start(0:nr-1),counts(0:nr-1),offsets(0:nr-1))
        call MPI_Allgather(ctx%nlocal,1,MPI_INTEGER,rows,1,MPI_INTEGER,ctx%comm,ierr)
        start(0)=0
        do j=0,nr-1
            if(j>0) start(j)=start(j-1)+rows(j-1)
            counts(j)=2*w*(base+merge(1,0,j<extra))
            offsets(j)=2*w*(base*j+min(j,extra))
        enddo
        ntile=counts(me)/(2*w)
        capacity=int(maxval(counts)/(2*w),int64)*(w+1)*maxval(rows)
        status=SR_INVALID
        if(capacity>huge(1).or.sum(rows)/=ng) return
        v%nsite=ntile
        v%nparam=counts(me)
        v%nblock=w
        v%nlocal=ng
        v%ntotal=ctx%ntotal
        v%comm=MPI_COMM_SELF
        v%shift=ctx%shift
        allocate(v%jac(w,ng,ntile),v%mean(v%nparam),v%sample_order(ng,ntile),v%up_count(ntile), &
                 v%weights(ng),v%projected(ng+1), &
                 tx(max(1_int64,capacity)),rx(max(1_int64,capacity)),part(ctx%nlocal), &
                 diag(ng),rhs(ng),back(ntile),stat=rc)
        bad=merge(SR_INVALID,SR_SUCCESS,rc/=0)
        call MPI_Allreduce(bad,status,1,MPI_INTEGER,MPI_MAX,ctx%comm,ierr)
        if(status/=SR_SUCCESS) return
        call sample_diagonal(ctx,part)
        call MPI_Allgatherv(part,ctx%nlocal,MPI_DOUBLE_PRECISION,diag,rows,start,MPI_DOUBLE_PRECISION,ctx%comm,ierr)
        part=scale*(ctx%energy-ctx%energy_mean)
        call MPI_Allgatherv(part,ctx%nlocal,MPI_DOUBLE_PRECISION,rhs,rows,start,MPI_DOUBLE_PRECISION,ctx%comm,ierr)
        do j=1,ntile
            g=offsets(me)/(2*w)+j-1
            lo=2*nb*(g/sub)+mod(g,sub)*w+1
            beg=2*w*(j-1)+1
            v%mean(beg:beg+w-1)=ctx%mean(lo:lo+w-1)
            v%mean(beg+w:beg+2*w-1)=ctx%mean(lo+nb:lo+nb+w-1)
        enddo
        v%up_count=0
        back=ng+1
        ! A bounded pair of messages instead of two more full Jacobians.
        ! A signed, one-based sample number carries the occupied physical slice.
        do step=0,nr-1
            dst=modulo(me+step,nr)
            src=modulo(me-step,nr)
            send_len=0
            do j=1,counts(dst)/(2*w)
                g=offsets(dst)/(2*w)+j-1
                site=g/sub+1
                lo=mod(g,sub)*w+1
                do k=1,ctx%nlocal
                    ix=ctx%sample_order(k,site)
                    tx(send_len+1)=real(merge(ix,-ix,k<=ctx%up_count(site)),dp)
                    tx(send_len+2:send_len+w+1)=ctx%jac(lo:lo+w-1,k,site)
                    send_len=send_len+w+1
                enddo
            enddo
            recv_len=ntile*(w+1)*rows(src)
            call MPI_Sendrecv(tx,send_len,MPI_DOUBLE_PRECISION,dst,7311,rx,recv_len,MPI_DOUBLE_PRECISION, &
                              src,7311,ctx%comm,st,ierr)
            rec=0
            do j=1,ntile
                do k=1,rows(src)
                    src_col=int(rx(rec+1))
                    if(src_col>0) then
                        v%up_count(j)=v%up_count(j)+1
                        ix=v%up_count(j)
                    else
                        back(j)=back(j)-1
                        ix=back(j)
                    endif
                    v%sample_order(ix,j)=start(src)+abs(src_col)
                    v%jac(:,ix,j)=rx(rec+2:rec+w+1)
                    rec=rec+w+1
                enddo
            enddo
        enddo
    end subroutine

    subroutine shard_collect(ctx,v,counts,offsets,local_x,x)
        type(sr_context), intent(inout) :: ctx
        type(sr_context), intent(in) :: v
        integer, intent(in) :: counts(0:),offsets(0:)
        real(dp), intent(in) :: local_x(:)
        real(dp), intent(out) :: x(:)
        integer :: w,nb,sub,g,first,lo,ierr
        w=v%nblock
        nb=ctx%nblock
        sub=nb/w
        call MPI_Allgatherv(local_x,v%nparam,MPI_DOUBLE_PRECISION,ctx%send,counts,offsets, &
                            MPI_DOUBLE_PRECISION,ctx%comm,ierr)
        do g=0,sub*ctx%nsite-1
            first=g*2*w+1
            lo=2*nb*(g/sub)+mod(g,sub)*w+1
            x(lo:lo+w-1)=ctx%send(first:first+w-1)
            x(lo+nb:lo+nb+w-1)=ctx%send(first+w:first+2*w-1)
        enddo
    end subroutine

    ! Transpose and forward products share the same local column tile.
    ! Apply the absent-spin mean only after both physical blocks are ready.
    subroutine shard_multiply(v,direction,status)
        type(sr_context),intent(inout) :: v
        real(dp),intent(in) :: direction(:)
        integer,intent(out) :: status
        integer :: site,nb,first,last,physical,lo,width,edges(0:2),col,sample
        real(dp) :: group_sum(2),absent(2)
        nb=v%nblock
        v%projected=0.0_dp
        v%applied=0.0_dp
        do site=1,v%nsite
            edges=[0,v%up_count(site),v%nlocal]
            do col=1,v%nlocal
                v%weights(col)=direction(v%sample_order(col,site))
            enddo
            group_sum=[sum(v%weights(1:edges(1))),sum(v%weights(edges(1)+1:v%nlocal))]
            do physical=1,2
                first=nb*((physical-1)+2*(site-1))+1
                last=first+nb-1
                lo=edges(physical-1)+1
                width=edges(physical)-lo+1
                if(width>0) call dgemv('N',nb,width,1.0_dp,v%jac(:,lo:edges(physical),site),nb, &
                    v%weights(lo:),1,0.0_dp,v%applied(first:),1)
                v%applied(first:last)=(v%applied(first:last)-v%mean(first:last)*group_sum(3-physical))/real(v%ntotal,dp)
                absent(physical)=dot_product(v%mean(first:last),v%applied(first:last))
                if(width>0) call dgemv('T',nb,width,1.0_dp,v%jac(:,lo:edges(physical),site),nb, &
                    v%applied(first:),1,0.0_dp,v%weights(lo:),1)
            enddo
            do physical=1,2
                do col=edges(physical-1)+1,edges(physical)
                    sample=v%sample_order(col,site)
                    v%projected(sample)=v%projected(sample)+v%weights(col)-absent(3-physical)
                enddo
            enddo
        enddo
        status=merge(SR_SUCCESS,SR_NONFINITE,all(ieee_is_finite(v%applied)))
    end subroutine

    subroutine shard_solve(ctx,force_scale,x,rtol,maxiter,tolerance,result)
        type(sr_context), intent(inout) :: ctx
        real(dp), intent(in) :: force_scale,rtol,tolerance
        integer, intent(in) :: maxiter
        real(dp), intent(inout) :: x(:)
        type(sr_result), intent(inout) :: result
        type(sr_context) :: v
        integer, allocatable :: counts(:),offsets(:)
        real(dp), allocatable :: diagonal(:),residual(:),direction(:),applied(:),preconditioned(:),local_x(:)
        real(dp) :: rho,initial_rho,alpha,rho_new,curvature
        integer :: ng,status,iteration,ierr
        call shard_build(ctx,v,counts,offsets,diagonal,residual,force_scale,status)
        if(status/=SR_SUCCESS) then
            result%status=status
            return
        endif
        ng=v%nlocal
        allocate(direction(ng),applied(ng+1),preconditioned(ng),local_x(v%nparam),v%applied(v%nparam))
        local_x=0.0_dp
        preconditioned=residual/diagonal
        direction=preconditioned
        ! Keep the recurrence identical across ranks, including mixed CPU models.
        rho=dot_product(residual,preconditioned)
        call MPI_Bcast(rho,1,MPI_DOUBLE_PRECISION,0,ctx%comm,ierr)
        initial_rho=rho
        do iteration=1,maxiter
            if(.not.ieee_is_finite(rho).or.rho<=0.0_dp) then
                result%status=SR_BREAKDOWN
                exit
            endif
            call shard_multiply(v,direction,status)
            v%projected(ng+1)=merge(0.0_dp,1.0_dp,status==SR_SUCCESS)
            call MPI_Allreduce(v%projected,applied,ng+1,MPI_DOUBLE_PRECISION,MPI_SUM,ctx%comm,ierr)
            if(applied(ng+1)/=0.0_dp.or..not.all(ieee_is_finite(applied(1:ng)))) then
                result%status=SR_NONFINITE
                exit
            endif
            applied(1:ng)=applied(1:ng)+ctx%shift*direction
            curvature=dot_product(direction,applied(1:ng))
            call MPI_Bcast(curvature,1,MPI_DOUBLE_PRECISION,0,ctx%comm,ierr)
            if(.not.ieee_is_finite(curvature).or.curvature<=0.0_dp) then
                result%status=SR_BREAKDOWN
                exit
            endif
            alpha=rho/curvature
            local_x=local_x+alpha*v%applied
            residual=residual-alpha*applied(1:ng)
            preconditioned=residual/diagonal
            rho_new=dot_product(residual,preconditioned)
            call MPI_Bcast(rho_new,1,MPI_DOUBLE_PRECISION,0,ctx%comm,ierr)
            result%iterations=iteration
            if(mod(iteration,20)==0.or.iteration==maxiter.or.rho_new<=rtol**2*initial_rho) then
                call shard_collect(ctx,v,counts,offsets,local_x,x)
                call sr_apply(ctx,x,ctx%residual_work,status)
                if(status/=SR_SUCCESS) then
                    result%status=status
                    exit
                endif
                result%residual_norm=norm2(ctx%rhs-ctx%residual_work)
                call MPI_Bcast(result%residual_norm,1,MPI_DOUBLE_PRECISION,0,ctx%comm,ierr)
                if(result%residual_norm<=tolerance) then
                    result%status=SR_SUCCESS
                    return
                endif
            endif
            direction=preconditioned+(rho_new/rho)*direction
            rho=rho_new
        enddo
        x=0.0_dp
    end subroutine

    subroutine sr_pcg(ctx,x,rtol,atol,maxiter,result)
        type(sr_context), intent(inout) :: ctx
        real(dp), intent(out) :: x(:)
        real(dp), intent(in) :: rtol,atol
        integer, intent(in) :: maxiter
        type(sr_result), intent(out) :: result
        real(dp) :: tolerance,rho,rho_new,curvature,alpha,beta,recursive_norm,true_norm,residual_gap
        integer :: iteration,status
        logical :: replaced
        result=sr_result()
        x=0.0_dp
        if(.not.ctx%prepared.or.size(x)/=ctx%nparam.or.maxiter<0) return
        if(.not.ieee_is_finite(rtol).or..not.ieee_is_finite(atol)) then
            result%status=SR_NONFINITE
            return
        endif
        if(rtol<0.0_dp.or.atol<0.0_dp) return
        result%rhs_norm=norm2(ctx%rhs)
        result%residual_norm=result%rhs_norm
        if(.not.ieee_is_finite(result%rhs_norm)) then
            result%status=SR_NONFINITE
            return
        endif
        tolerance=max(atol,rtol*result%rhs_norm)
        if(result%rhs_norm==0.0_dp) then
            result%status=SR_ZERO_RHS
            return
        endif
        if(result%rhs_norm<=tolerance) then
            result%status=SR_SUCCESS
            return
        endif
        result%status=SR_MAXITER
        if(maxiter==0) return
        ctx%r=ctx%rhs
        ctx%z=ctx%r/ctx%diagonal
        ctx%direction=ctx%z
        rho=dot_product(ctx%r,ctx%z)
        do iteration=1,maxiter
            call sr_apply(ctx,ctx%direction,ctx%applied,status)
            if(status/=SR_SUCCESS) then
                result%status=status
                exit
            endif
            curvature=dot_product(ctx%direction,ctx%applied)
            if(.not.ieee_is_finite(curvature).or..not.ieee_is_finite(rho)) then
                result%status=SR_NONFINITE
                exit
            endif
            if(curvature<=0.0_dp.or.rho<=0.0_dp) then
                result%status=SR_BREAKDOWN
                exit
            endif
            alpha=rho/curvature
            if(.not.ieee_is_finite(alpha)) then
                result%status=SR_NONFINITE
                exit
            endif
            x=x+alpha*ctx%direction
            ctx%r=ctx%r-alpha*ctx%applied
            result%iterations=iteration
            result%residual_norm=norm2(ctx%r)
            recursive_norm=result%residual_norm
            replaced=.false.
            if(mod(iteration,20)==0.or.recursive_norm<=tolerance.or.iteration==maxiter) then
                call sr_apply(ctx,x,ctx%residual_work,status)
                if(status/=SR_SUCCESS) then
                    result%status=status
                    exit
                endif
                ctx%residual_work=ctx%rhs-ctx%residual_work
                true_norm=norm2(ctx%residual_work)
                result%residual_norm=true_norm
                if(result%residual_norm<=tolerance) then
                    result%status=SR_SUCCESS
                    return
                endif
                residual_gap=norm2(ctx%residual_work-ctx%r)
                ! Check the true residual periodically without discarding CG's
                ! conjugate directions. Replace/restart only after real drift,
                ! or when a recursive convergence estimate fails certification.
                if(residual_gap>0.1_dp*max(true_norm,tolerance).or.recursive_norm<=tolerance) then
                    ctx%r=ctx%residual_work
                    replaced=.true.
                endif
            endif
            if(.not.ieee_is_finite(result%residual_norm)) then
                result%status=SR_NONFINITE
                exit
            endif
            ctx%z=ctx%r/ctx%diagonal
            rho_new=dot_product(ctx%r,ctx%z)
            if(.not.ieee_is_finite(rho_new)) then
                result%status=SR_NONFINITE
                exit
            endif
            if(replaced) then
                ctx%direction=ctx%z
            else
                beta=rho_new/rho
                ctx%direction=ctx%z+beta*ctx%direction
            endif
            rho=rho_new
        enddo
        ! An unconverged or invalid solve can never accidentally update the tensors.
        x=0.0_dp
    end subroutine

    subroutine sr_release(ctx)
        type(sr_context), intent(inout) :: ctx
        type(sr_context) :: empty
        integer :: ierr
        if(ctx%leader_comm/=MPI_COMM_NULL) call MPI_Comm_free(ctx%leader_comm,ierr)
        if(ctx%node_comm/=MPI_COMM_NULL) call MPI_Comm_free(ctx%node_comm,ierr)
        ctx=empty
    end subroutine
end module
