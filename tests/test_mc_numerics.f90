! Define LEGACY_NUMERICS only to reproduce the original acceptance/statistics failures.
#ifdef LEGACY_NUMERICS
#define LEGACY_MODULE mc_numerics
module LEGACY_MODULE
    use iso_fortran_env, only: real64, int64
    use mpi
    implicit none
    type mc_stats
        integer(int64) :: count=0
        real(real64) :: mean=0, variance=0, sem_naive=0, sem_block=0, ess=0, tau_int=0
        integer :: block_size=1, block_count=0, status=0
    end type
contains
    function metropolis_probability(w0,w1,c0,c1,valid) result(p)
        real(real64), intent(in) :: w0,w1
        integer, intent(in) :: c0,c1
        logical, optional, intent(out) :: valid
        real(real64) :: p
        p=(w1**2*c0)/(w0**2*c1)
        if (present(valid)) valid=.true.
    end function
    function scaled_weight_ratio(numerator,denominator,factor,valid) result(r)
        real(real64), intent(in) :: numerator,denominator,factor
        logical, optional, intent(out) :: valid
        real(real64) :: r
        r=factor*numerator/denominator
        if (present(valid)) valid=.true.
    end function
    subroutine compute_chain_stats(x,comm,s)
        real(real64), intent(in) :: x(:)
        integer, intent(in) :: comm
        type(mc_stats), intent(out) :: s
        integer :: nd,ierr,nlocal
        real(real64) :: local_sum,global_sum,local_var,global_var
        nlocal=size(x)
        call MPI_Allreduce(nlocal,nd,1,MPI_INTEGER,MPI_SUM,comm,ierr)
        local_sum=sum(x)
        call MPI_Allreduce(local_sum,global_sum,1,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
        s%count=int(nd,int64)
        s%mean=global_sum/nd
        local_var=sum((x-s%mean)**2)
        call MPI_Allreduce(local_var,global_var,1,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
        s%variance=global_var/(nd-1)
        s%sem_naive=sqrt(global_var/(nd*(nd-1)))
        s%sem_block=s%sem_naive
        s%ess=nd
        s%tau_int=0.5_real64
    end subroutine
    subroutine compute_local_stats(x,s)
        real(real64), intent(in) :: x(:)
        type(mc_stats), intent(out) :: s
        call compute_chain_stats(x,MPI_COMM_SELF,s)
    end subroutine
end module
#endif

program test_mc_numerics
    use iso_fortran_env, only: real64,int64
    use, intrinsic :: ieee_arithmetic
    use mpi
    use mc_numerics
    implicit none
    type(mc_stats) :: s
    real(real64), allocatable :: x(:)
    real(real64) :: p,nan,inf,expect_mean,expect_var,total_sum,total_sq,total_n
    integer :: rank,nproc,ierr,i,j,failures,total_failures
    logical :: valid
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierr)
    failures=0
    nan=ieee_value(0.0_real64,ieee_quiet_nan)
    inf=ieee_value(0.0_real64,ieee_positive_inf)

    p=metropolis_probability(2.0e200_real64,1.0e200_real64,3,6,valid)
    call check(valid.and.close(p,0.125_real64,1.0e-13_real64),'overflowing squared weights retain ratio')
    p=metropolis_probability(2.0e-200_real64,-1.0e-200_real64,3,6,valid)
    call check(valid.and.close(p,0.125_real64,1.0e-13_real64),'underflowing squared weights retain ratio')
    p=metropolis_probability(2.0_real64,-1.0_real64,3,6,valid)
    call check(valid.and.close(p,0.125_real64,1.0e-14_real64),'ordinary ratio includes proposal channels')
    p=metropolis_probability(1.0_real64,2.0_real64,3,6,valid)
    call check(valid.and.p==1.0_real64,'probability is bounded by one')
    p=metropolis_probability(0.0_real64,1.0_real64,2,2,valid)
    call check(valid.and.p==1.0_real64,'escape a zero-weight current state')
    p=metropolis_probability(1.0_real64,0.0_real64,2,2,valid)
    call check(valid.and.p==0.0_real64,'reject a zero-weight proposal')
    p=metropolis_probability(0.0_real64,0.0_real64,2,2,valid)
    call check((.not.valid).and.p==0.0_real64,'undefined zero-to-zero ratio is explicit')
    p=metropolis_probability(nan,1.0_real64,2,2,valid)
    call check((.not.valid).and.p==0.0_real64,'NaN current weight never accepts')
    p=metropolis_probability(1.0_real64,inf,2,2,valid)
    call check((.not.valid).and.p==0.0_real64,'infinite proposed weight never accepts')
    p=metropolis_probability(1.0_real64,1.0_real64,0,2,valid)
    call check((.not.valid).and.p==0.0_real64,'zero proposal-channel count is invalid')
    p=scaled_weight_ratio(-1.0e308_real64,1.0e308_real64,2.0_real64,valid)
    call check(valid.and.close(p,-2.0_real64,1.0e-13_real64),'signed ratio avoids numerator intermediate overflow')
    p=scaled_weight_ratio(1.0e308_real64,0.5_real64,0.5_real64,valid)
    call check(valid.and.close(p,1.0e308_real64,1.0e-13_real64),'factor prevents otherwise overflowing quotient')
    p=scaled_weight_ratio(1.0_real64,0.0_real64,0.5_real64,valid)
    call check((.not.valid),'local energy denominator zero is explicit')
    p=scaled_weight_ratio(huge(1.0_real64),0.75_real64,0.75_real64,valid)
    call check(valid.and.p==huge(p),'representable boundary ratio is not rejected by intermediate rounding')

    allocate(x(56000))
    do i=1,size(x)
        x(i)=real(2*mod(i,2)-1,real64)
    enddo
    call compute_local_stats(x,s)
    call check(s%status==0.and.s%count==56000_int64,'large sample count succeeds')
    call check(close(s%mean,0.0_real64,1.0e-14_real64),'balanced sequence mean')
    call check(close(s%variance,56000.0_real64/55999.0_real64,1.0e-12_real64),'sample variance')
    call check(close(s%sem_naive,1.0_real64/sqrt(55999.0_real64),1.0e-12_real64), &
        '56000-sample SEM avoids integer denominator overflow')
    call check(close(s%sem_block,s%sem_naive,1.0e-12_real64),'alternating sequence has no positive blocking correction')
    x=x+1.0e12_real64
    call compute_local_stats(x,s)
    call check(close(s%mean,1.0e12_real64,1.0e-15_real64),'large offset mean')
    call check(close(s%variance,56000.0_real64/55999.0_real64,1.0e-5_real64),'large offset retains variance')
    x=1.0e308_real64
    call compute_local_stats(x,s)
    call check(s%status==0.and.close(s%mean,1.0e308_real64,1.0e-14_real64),'finite huge constant mean')
    call check(s%variance==0.0_real64.and.s%sem_naive==0.0_real64,'huge constant zero variance')
    deallocate(x)

    allocate(x(3))
    x=[-1.0e308_real64,1.0e-100_real64,1.0e308_real64]
    call compute_local_stats(x,s)
    call check(abs(s%mean/(1.0e-100_real64/3)-1)<1.0e-13_real64,'cancelling extreme weights retain small mean')
    x=[-1.0e16_real64,9999999999999998.0_real64,0.0_real64]
    call compute_local_stats(x,s)
    call check(abs(s%mean+2.0_real64/3)<1.0e-14_real64,'cancellation occurs before division rounding')
    x=[-1.0_real64,nearest(1.0_real64,-1.0_real64),0.0_real64]
    call compute_local_stats(x,s)
    call check(abs(s%mean/(-2.0_real64**(-53)/3)-1)<1.0e-13_real64,'sub-ulp cancellation residual survives division')
    deallocate(x)
    allocate(x(2))
    x=[-9.480751908109176e153_real64,9.480751908109176e153_real64]
    call compute_local_stats(x,s)
    call check(s%status==0.and.ieee_is_finite(s%variance),'representable boundary variance stays finite')
    x=[-9.480751908109177e153_real64,9.480751908109177e153_real64]
    call compute_local_stats(x,s)
    call check(s%status/=0.and..not.ieee_is_finite(s%variance),'true variance overflow is diagnosed without trapping')
    call check(ieee_is_finite(s%sem_naive),'true variance overflow retains representable SEM')
    deallocate(x)

    allocate(x(1024))
    do i=1,size(x)
        x(i)=real(2*mod((i-1)/32,2)-1,real64)
    enddo
    call compute_local_stats(x,s)
    call check(s%sem_block>4*s%sem_naive,'blocking detects repeated correlated values')
    call check(s%ess<64.0_real64.and.s%ess>1.0_real64,'correlated sequence effective sample size')
    call check(s%block_size>=16.and.s%block_count>=16,'blocking retains enough blocks')
    x=2.5_real64
    call compute_local_stats(x,s)
    call check(s%variance==0.0_real64.and.s%sem_block==0.0_real64,'constant chain uncertainty')
    call check(s%ess==1024.0_real64,'constant-chain diagnostic stays finite')
    deallocate(x)

    allocate(x(rank))
    x=1.0_real64
    call compute_chain_stats(x,MPI_COMM_WORLD,s)
    if (nproc>1) then
        call check(s%count==int(nproc*(nproc-1)/2,int64).and.s%status==0,'empty local ranks join nonempty chains')
        call check(s%mean==1.0_real64,'empty local ranks preserve global mean')
    else
        call check(s%count==0.and.s%status/=0,'all ranks empty is explicit')
    endif
    deallocate(x)

    allocate(x(4+rank))
    x=real(rank+1,real64)
    call compute_chain_stats(x,MPI_COMM_WORLD,s)
    total_n=0; total_sum=0; total_sq=0
    do j=0,nproc-1
        total_n=total_n+real(4+j,real64)
        total_sum=total_sum+real((4+j)*(j+1),real64)
        total_sq=total_sq+real((4+j)*(j+1)**2,real64)
    enddo
    expect_mean=total_sum/total_n
    expect_var=(total_sq-total_sum*expect_mean)/(total_n-1)
    call check(s%count==int(total_n,int64),'MPI accepts unequal independent chain lengths')
    call check(close(s%mean,expect_mean,1.0e-13_real64),'MPI weighted global mean')
    call check(close(s%variance,expect_var,1.0e-13_real64),'MPI global raw variance')
    call check(s%block_size==1,'MPI chain boundaries do not create autocorrelation')
    call check(close(s%sem_block,s%sem_naive,1.0e-13_real64),'independent chain boundary correction')
    deallocate(x)

    allocate(x(1)); x=3
    call compute_local_stats(x,s)
    call check(s%count==1.and.s%mean==3.and.s%sem_naive==0,'single observation is handled')
    x=nan
    call compute_local_stats(x,s)
    call check(s%status/=0,'nonfinite observations return failure')
    deallocate(x)
    allocate(x(0))
    call compute_local_stats(x,s)
    call check(s%count==0.and.s%status/=0,'empty observations return failure')
    deallocate(x)
    call MPI_Allreduce(failures,total_failures,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    if (rank==0) then
        if (total_failures==0) then
            write(*,'(a,i0,a)') 'PASS mc_numerics (',nproc,' ranks)'
        else
            write(*,'(a,i0)') 'FAIL mc_numerics assertions: ',total_failures
        endif
    endif
    call MPI_Finalize(ierr)
    if (total_failures/=0) stop 1
contains
    logical function close(a,b,tol)
        real(real64), intent(in) :: a,b,tol
        close=.false.
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) return
        close=abs(a-b)<=tol*max(1.0_real64,abs(b))
    end function
    subroutine check(ok,name)
        logical, intent(in) :: ok
        character(*), intent(in) :: name
        if (ok) return
        failures=failures+1
        if (rank==0) write(*,'(a)') 'FAIL: '//name
    end subroutine
end program
