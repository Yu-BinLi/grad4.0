program test_sr_solver
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use mpi
    use sr_solver
    implicit none
    integer, parameter :: dp=real64, nb=2, nsite=3, np=2*nb*nsite
    type(sr_context) :: ctx
    type(sr_result) :: result
    real(dp) :: raw(np,11), energies(11), mean(np), centered(np,11)
    real(dp) :: covariance(np,np), force(np), reference(np), vector(np), actual(np)
    real(dp) :: matrix(np,np), rhs_lapack(np,1), shift, emean
    integer :: rank, ranks, ierr, failures, global_failures, status, info, i, j, k, mode

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,ranks,ierr)
    failures=0
    do mode=1,2
        call fill_case(11,mode)
        call dense_reference(11)
        shift=0.07_dp
        if(mode==2) shift=1.0e-3_dp ! rank deficient covariance remains positive definite after the shift.
        call sr_prepare(ctx,shift,status)
        call check(status==SR_SUCCESS,'prepare finite samples')
        call check(maxval(abs(ctx%rhs-force))<2.0e-12_dp,'centered force matches independent reference')
        do i=1,np
            covariance(i,i)=covariance(i,i)+shift
            vector(i)=sin(real(i,dp))
        enddo
        call check(maxval(abs(ctx%diagonal-[(covariance(i,i),i=1,np)]))<2.0e-12_dp, &
            'Jacobi diagonal matches independent reference')
        reference=matmul(covariance,vector)
        call sr_apply(ctx,vector,actual,status)
        call check(status==SR_SUCCESS,'operator finite status')
        call check(maxval(abs(actual-reference))<3.0e-12_dp,'matrix-free operator matches dense covariance')
        matrix=covariance
        rhs_lapack(:,1)=force
        call dposv('U',np,1,matrix,np,rhs_lapack,np,info)
        call check(info==0,'independent LAPACK reference is positive definite')
        call sr_pcg(ctx,actual,1.0e-11_dp,1.0e-13_dp,200,result)
        call check(result%status==SR_SUCCESS,'PCG converges')
        call check(maxval(abs(actual-rhs_lapack(:,1)))<2.0e-9_dp,'PCG solution matches LAPACK')
        reference=force-matmul(covariance,actual)
        call check(abs(result%residual_norm-sqrt(dot_product(reference,reference)))<2.0e-12_dp, &
            'reported residual is a recomputed true residual')
        call check(result%residual_norm<=max(1.0e-13_dp,1.0e-11_dp*result%rhs_norm), &
            'relative and absolute residual contract')
        ctx%rhs=16.0_dp*force
        call sr_sample_pcg(ctx,16.0_dp,actual,1.0e-11_dp,1.0e-13_dp,200,result,.true.)
        call check(result%status==SR_SUCCESS,'sample-space PCG converges')
        call check(maxval(abs(actual-16.0_dp*rhs_lapack(:,1)))<3.2e-8_dp,'sample-space solution and total force')
        call check(norm2(ctx%rhs-matmul(covariance,actual))<=max(1d-13,1.01d-11*norm2(ctx%rhs)), &
            'sample-space iterate satisfies the original parameter-space residual')
        call sr_sample_pcg(ctx,16.0_dp,actual,0d0,0d0,0,result,.true.)
        call check(result%status==SR_MAXITER.and.all(actual==0),'sample-space iteration limit rejects update')
        ctx%rhs=force
        call sr_pcg(ctx,actual,0.0_dp,2.0_dp*norm2(force),0,result)
        call check(result%status==SR_SUCCESS.and.result%iterations==0.and.all(actual==0.0_dp), &
            'absolute tolerance can accept the initial residual')
        ctx%rhs=1.0e-10_dp*force
        call sr_pcg(ctx,actual,1.0e-10_dp,0.0_dp,200,result)
        call check(result%status==SR_SUCCESS,'relative tolerance solves a small nonzero force')
        call check(maxval(abs(actual-1.0e-10_dp*rhs_lapack(:,1)))<2.0e-18_dp, &
            'small force is not mistaken for zero by a fixed absolute cutoff')
        ctx%rhs=force
        call sr_pcg(ctx,actual,1.0e-12_dp,0.0_dp,0,result)
        call check(result%status==SR_MAXITER,'zero iteration budget returns maxiter')
        call check(result%iterations==0.and.all(actual==0.0_dp),'maxiter does not invent an update')
        call sr_pcg(ctx,actual,1.0e-14_dp,0.0_dp,1,result)
        call check(result%status==SR_MAXITER.and.all(actual==0.0_dp),'unconverged iterate cannot become an update')
        if(rank==ranks-1) vector(1)=ieee_value(0.0_dp,ieee_quiet_nan)
        call sr_apply(ctx,vector,actual,status)
        call check(status==SR_NONFINITE,'operator rejects nonfinite vector collectively')
        call sr_release(ctx)
    enddo

    call fill_case(3,1) ! With four ranks this also exercises one rank with no local samples.
    call dense_reference(3)
    call sr_prepare(ctx,0.07_dp,status)
    call sr_sample_pcg(ctx,1.0_dp,actual,1.0e-10_dp,1.0e-12_dp,100,result,.true.)
    call check(result%status==SR_SUCCESS,'sample-space nonzero force with an empty or uneven rank')
    reference=force-matmul(covariance,actual)-0.07_dp*actual
    call check(norm2(reference)<=max(1d-12,1.01d-10*norm2(force)),'empty-rank parameter residual')
    call sr_release(ctx)
    call fill_case(3,1)
    ctx%energy=2.75_dp
    call sr_prepare(ctx,1.0e-3_dp,status)
    call sr_pcg(ctx,actual,1.0e-10_dp,1.0e-12_dp,100,result)
    call check(result%status==SR_ZERO_RHS,'constant energy returns explicit zero RHS')
    call check(result%iterations==0.and.all(actual==0.0_dp),'zero RHS returns finite zero without division')
    call sr_sample_pcg(ctx,1d0,actual,1.0e-10_dp,1.0e-12_dp,100,result,.true.)
    call check(result%status==SR_ZERO_RHS.and.all(actual==0d0),'sample-space zero force')
    call sr_release(ctx)

    call fill_case(11,1)
    if(rank==0) ctx%jac(1,1,1)=ieee_value(0.0_dp,ieee_quiet_nan)
    call sr_prepare(ctx,1.0e-3_dp,status)
    call check(status==SR_NONFINITE,'prepare rejects one-rank nonfinite input collectively')
    call sr_release(ctx)

    call fill_case(11,3)
    call dense_reference(11)
    call sr_prepare(ctx,0.03_dp,status)
    call check(status==SR_SUCCESS,'large offset prepare')
    call check(maxval(abs(ctx%rhs-force))<2.0e-10_dp,'large offset force uses stable global centering')
    call sr_release(ctx)
    call test_ill_conditioned_covariance()

    call MPI_Allreduce(failures,global_failures,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    if(rank==0) then
        if(global_failures==0) then
            write(*,'(a,i0,a)') 'PASS sr_solver dense/zero/maxiter/nonfinite/offset tests on ',ranks,' ranks'
        else
            write(*,'(a,i0)') 'FAIL sr_solver assertions: ',global_failures
        endif
    endif
    call MPI_Finalize(ierr)
    if(global_failures/=0) stop 1
contains
    subroutine check(condition,label)
        logical, intent(in) :: condition
        character(*), intent(in) :: label
        if(condition) return
        write(*,'(a,i0,2a)') 'rank ',rank,': FAIL ',label
        failures=failures+1
    end subroutine

    subroutine fill_case(ns,kind)
        integer, intent(in) :: ns,kind
        integer :: sample,site,b,state,p,local_sample,nlocal
        real(dp) :: value
        raw=0.0_dp
        do sample=1,ns
            energies(sample)=sin(0.43_dp*sample)+0.07_dp*sample
            if(kind==2) energies(sample)=0.2_dp*sample
            if(kind==3) energies(sample)=1.0e12_dp+0.125_dp*sample
            do site=1,nsite
                state=1+mod(sample+site,2)
                if(kind==3) state=1
                do b=1,nb
                    value=sin(real(3*b+site*sample,dp))+0.13_dp*b*sample
                    if(kind==2) value=real(b+site,dp)*sample
                    if(kind==3) value=1.0e12_dp+0.0625_dp*(b+site*sample)
                    p=b+nb*(state-1)+2*nb*(site-1)
                    raw(p,sample)=value
                enddo
            enddo
        enddo
        nlocal=0
        do sample=1,ns
            if(mod(sample-1,ranks)==rank) nlocal=nlocal+1
        enddo
        call sr_allocate(ctx,nb,nsite,nlocal,MPI_COMM_WORLD,status)
        call check(status==SR_SUCCESS,'sample allocation')
        local_sample=0
        do sample=1,ns
            if(mod(sample-1,ranks)/=rank) cycle
            local_sample=local_sample+1
            ctx%energy(local_sample)=energies(sample)
            do site=1,nsite
                state=1+mod(sample+site,2)
                if(kind==3) state=1
                ctx%state(site,local_sample)=state
                do b=1,nb
                    p=b+nb*(state-1)+2*nb*(site-1)
                    ctx%jac(b,local_sample,site)=raw(p,sample)
                enddo
            enddo
        enddo
    end subroutine

    subroutine dense_reference(ns)
        integer, intent(in) :: ns
        integer :: row,column,sample
        ! Build the complete physical Jacobian independently; center via a fixed anchor.
        do row=1,np
            mean(row)=raw(row,1)+sum(raw(row,1:ns)-raw(row,1))/real(ns,dp)
            centered(row,1:ns)=raw(row,1:ns)-mean(row)
        enddo
        emean=energies(1)+sum(energies(1:ns)-energies(1))/real(ns,dp)
        covariance=0.0_dp
        force=0.0_dp
        do sample=1,ns
            do row=1,np
                force(row)=force(row)+centered(row,sample)*(energies(sample)-emean)/real(ns,dp)
                do column=1,np
                    covariance(row,column)=covariance(row,column)+ &
                        centered(row,sample)*centered(column,sample)/real(ns,dp)
                enddo
            enddo
        enddo
    end subroutine

    subroutine test_ill_conditioned_covariance()
        integer, parameter :: active=100,total_parameters=2*active,ns=2*active
        type(sr_context) :: difficult
        type(sr_result) :: solved
        real(dp) :: covariance(active,active),cholesky(active,active),reference_rhs(active,1)
        real(dp) :: u(active),solution(total_parameters),sign_value
        integer :: sample,column,local_sample,nlocal,i,j,status,info
        ! A one-dimensional Laplacian has a broad SPD spectrum. Restarting CG
        ! every 20 steps loses its conjugate directions and stalls on this case.
        covariance=0.0_dp
        do i=1,active
            covariance(i,i)=200.0_dp
            if(i<active) then
                covariance(i,i+1)=-100.0_dp
                covariance(i+1,i)=-100.0_dp
            endif
            u(i)=real(i*(active+1-i),dp)/200.0_dp
        enddo
        cholesky=covariance
        call dpotrf('L',active,cholesky,active,info)
        call check(info==0,'Laplacian covariance Cholesky fixture')
        do j=1,active
            cholesky(1:j-1,j)=0.0_dp
        enddo
        nlocal=0
        do sample=1,ns
            if(mod(sample-1,ranks)==rank) nlocal=nlocal+1
        enddo
        call sr_allocate(difficult,active,1,nlocal,MPI_COMM_WORLD,status)
        call check(status==SR_SUCCESS,'allocate ill-conditioned covariance')
        local_sample=0
        do sample=1,ns
            if(mod(sample-1,ranks)/=rank) cycle
            local_sample=local_sample+1
            column=(sample+1)/2
            sign_value=1.0_dp
            if(mod(sample,2)==0) sign_value=-1.0_dp
            difficult%state(1,local_sample)=1
            difficult%jac(:,local_sample,1)=sign_value*sqrt(real(active,dp))*cholesky(:,column)
            difficult%energy(local_sample)=dot_product(difficult%jac(:,local_sample,1),u)
        enddo
        call sr_prepare(difficult,1.0e-3_dp,status)
        call check(status==SR_SUCCESS,'prepare ill-conditioned covariance')
        call check(maxval(abs(difficult%rhs(1:active)-1.0_dp))<2.0e-10_dp,'Laplacian force equals one')
        do i=1,active
            covariance(i,i)=covariance(i,i)+1.0e-3_dp
        enddo
        reference_rhs(:,1)=1.0_dp
        call dposv('U',active,1,covariance,active,reference_rhs,active,info)
        call check(info==0,'Laplacian dense reference solve')
        call sr_pcg(difficult,solution,1.0e-8_dp,0.0_dp,1000,solved)
        call check(solved%status==SR_SUCCESS,'ill-conditioned PCG reaches true relative tolerance')
        call check(solved%iterations<=120,'periodic residual checks preserve CG conjugacy')
        call check(maxval(abs(solution(1:active)-reference_rhs(:,1)))<2.0e-6_dp,'ill-conditioned solution matches LAPACK')
        call check(maxval(abs(solution(active+1:total_parameters)))<1.0e-12_dp,'unused physical slice remains zero')
        if(rank==0) write(*,'(a,i0,a,es14.6,a,i0)') 'Laplacian PCG iterations=',solved%iterations, &
            ' residual=',solved%residual_norm,' status=',solved%status
        call sr_sample_pcg(difficult,1.0_dp,solution,1.0e-8_dp,0.0_dp,1000,solved,.true.)
        call check(solved%status==SR_SUCCESS,'sample-space solve on the broad Laplacian spectrum')
        call check(maxval(abs(solution(1:active)-reference_rhs(:,1)))<2.0e-6_dp,'sample-space Laplacian direction')
        call sr_release(difficult)
    end subroutine
end program
