! Fixed global workload: partitioning changes neither samples nor parameters.
! The independent streaming reference is outside all reported timings.
program benchmark_sr_scaling
    use, intrinsic :: iso_fortran_env, only: real64
    use mpi
    use sr_solver
    implicit none
    integer, parameter :: dp=real64,nb=256,sites=16,global_samples=512
    integer, parameter :: parameters=2*nb*sites,repeats=30
    real(dp), parameter :: shift=1.0e-3_dp
    type(sr_context) :: ctx
    integer :: ierr,rank,ranks,nlocal,sample,local_sample,site,b,status,repetition,failures,all_failures
    real(dp) :: x(parameters),y(parameters),hash_weights(parameters)
    real(dp) :: expected(3),observed(3),minimum(3),maximum(3),t0,elapsed,max_elapsed,error
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,ranks,ierr)
    failures=0
    nlocal=0
    do sample=1,global_samples
        if(mod(sample-1,ranks)==rank) nlocal=nlocal+1
    enddo
    call sr_allocate(ctx,nb,sites,nlocal,MPI_COMM_WORLD,status)
    call require(status==SR_SUCCESS,'allocate')
    local_sample=0
    do sample=1,global_samples
        if(mod(sample-1,ranks)/=rank) cycle
        local_sample=local_sample+1
        ctx%energy(local_sample)=sample_energy(sample)
        do site=1,sites
            ctx%state(site,local_sample)=physical_state(sample,site)
            do b=1,nb
                ctx%jac(b,local_sample,site)=derivative(b,sample,site)
            enddo
        enddo
    enddo
    do b=1,parameters
        x(b)=sin(0.017_dp*b)+0.2_dp*cos(0.003_dp*b)
        hash_weights(b)=sin(0.103_dp*b)
    enddo
    if(rank==0) call streaming_reference(expected)
    call MPI_Bcast(expected,3,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call sr_prepare(ctx,shift,status)
    call require(status==SR_SUCCESS,'prepare')
    do repetition=1,3
        call sr_apply(ctx,x,y,status)
        call require(status==SR_SUCCESS,'warmup apply')
    enddo
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    t0=MPI_Wtime()
    do repetition=1,repeats
        call sr_apply(ctx,x,y,status)
        if(status/=SR_SUCCESS) failures=failures+1
    enddo
    elapsed=MPI_Wtime()-t0
    call MPI_Reduce(elapsed,max_elapsed,1,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
    observed=[norm2(y),norm2(ctx%rhs),dot_product(hash_weights,ctx%rhs)]
    error=maxval(abs(observed-expected)/max(1.0_dp,abs(expected)))
    call require(error<1.0e-10_dp,'streaming independent reference')
    call MPI_Allreduce(observed,minimum,3,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
    call MPI_Allreduce(observed,maximum,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
    call require(maxval(abs(maximum-minimum)/max(1.0_dp,abs(maximum)))<1.0e-13_dp,'all-rank result agreement')
    call MPI_Allreduce(failures,all_failures,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    if(rank==0) then
        write(*,'(a)') 'ranks,parameters,global_samples,repeats,jacobian_bytes_global,seconds_max,'// &
            'milliseconds_per_apply,operator_norm,rhs_norm,rhs_checksum,relative_reference_error,status'
        write(*,'(i0,4(",",i0),6(",",es24.16),",",i0)') ranks,parameters,global_samples,repeats, &
            8*nb*sites*global_samples,max_elapsed,1000.0_dp*max_elapsed/repeats,observed,error,all_failures
    endif
    call sr_release(ctx)
    call MPI_Finalize(ierr)
    if(all_failures/=0) stop 1
contains
    subroutine require(condition,label)
        logical, intent(in) :: condition
        character(*), intent(in) :: label
        if(condition) return
        write(*,'(a,i0,2a)') 'rank ',rank,': FAIL ',label
        failures=failures+1
    end subroutine

    integer function physical_state(sample,site) result(state)
        integer, intent(in) :: sample,site
        state=1+mod(sample+3*site,2)
    end function

    real(dp) function derivative(b,sample,site) result(value)
        integer, intent(in) :: b,sample,site
        value=sin(0.013_dp*b+0.017_dp*sample+0.037_dp*site) &
            +0.2_dp*cos(0.003_dp*b*sample+0.1_dp*site)
    end function

    real(dp) function sample_energy(sample) result(value)
        integer, intent(in) :: sample
        value=sin(0.011_dp*sample)+0.1_dp*cos(0.071_dp*sample)
    end function

    subroutine streaming_reference(summary)
        real(dp), intent(out) :: summary(3)
        real(dp) :: raw(parameters),mean(parameters),centered(parameters),reference(parameters),rhs(parameters)
        real(dp) :: mean_energy,projection,normalization
        integer :: sample,site,b,state,first
        normalization=real(global_samples,dp)
        mean=0.0_dp
        mean_energy=0.0_dp
        do sample=1,global_samples
            mean_energy=mean_energy+sample_energy(sample)/normalization
            do site=1,sites
                state=physical_state(sample,site)
                first=nb*((state-1)+2*(site-1))
                do b=1,nb
                    mean(first+b)=mean(first+b)+derivative(b,sample,site)/normalization
                enddo
            enddo
        enddo
        reference=0.0_dp
        rhs=0.0_dp
        do sample=1,global_samples
            raw=0.0_dp
            do site=1,sites
                state=physical_state(sample,site)
                first=nb*((state-1)+2*(site-1))
                do b=1,nb
                    raw(first+b)=derivative(b,sample,site)
                enddo
            enddo
            centered=raw-mean
            projection=dot_product(centered,x)
            reference=reference+centered*(projection/normalization)
            rhs=rhs+centered*((sample_energy(sample)-mean_energy)/normalization)
        enddo
        reference=reference+shift*x
        summary=[norm2(reference),norm2(rhs),dot_product(hash_weights,rhs)]
    end subroutine
end program
