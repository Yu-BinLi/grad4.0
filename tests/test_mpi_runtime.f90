program test_mpi_runtime
    use mpi
    use, intrinsic :: iso_c_binding, only: c_int
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    implicit none
    interface
#ifdef PBC_MKL_SEQUENTIAL
        function blas_threads() bind(C, name='MKL_Get_Max_Threads') result(threads)
#else
        function blas_threads() bind(C, name='openblas_get_num_threads') result(threads)
#endif
            import c_int
            integer(c_int) :: threads
        end function
    end interface
    integer :: rank, ranks, ierr, host_length, expected_ranks, status, failures, all_failures, i
    integer :: rank_sum, expected_sum, threads
    character(MPI_MAX_PROCESSOR_NAME) :: hostname
    character(8192) :: value
    character(64) :: expected_alpha
    real(real64) :: a(1,1), b(1,1), c(1,1)

    ! This probe uses MPI and the production BLAS runtime, without PEPS sampling.
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, ranks, ierr)
    call MPI_Get_processor_name(hostname, host_length, ierr)
    call get_command_argument(1, value, status=status)
    if (status /= 0) call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
    read(value, *, iostat=status) expected_ranks
    if (status /= 0) call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
    failures=0
    expected_alpha='0.02'
    if (command_argument_count() >= 2) then
        call get_command_argument(2, expected_alpha, status=status)
        if (status /= 0) call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
    endif
    if (ranks /= expected_ranks) failures=failures+1
    call expect_env('OPENBLAS_NUM_THREADS', '1')
    call expect_env('OMP_NUM_THREADS', '1')
    call expect_env('MKL_NUM_THREADS', '1')
    call expect_env('PBC_J2', '0.5')
    call expect_env('PBC_SR_ENERGY', 'total')
    call expect_env('PBC_SR_STEP', trim(expected_alpha))
    call expect_env('PBC_SR_SHIFT', '0.001')
    call expect_env('PBC_THERMAL_SWEEPS', '30')
    call expect_env('PBC_DUMP_SAMPLES', 'false')
    call get_environment_variable('LD_LIBRARY_PATH', value, status=status)
    if (status /= 0 .or. len_trim(value)==0) failures=failures+1
    a=2.0_real64; b=3.0_real64; c=0.0_real64
    call dgemm('N','N',1,1,1,1.0_real64,a,1,b,1,0.0_real64,c,1)
    if (abs(c(1,1)-6.0_real64)>1.0e-14_real64) failures=failures+1
    threads=blas_threads()
    if (threads /= 1) failures=failures+1
    i=rank+1
    call MPI_Allreduce(i,rank_sum,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    expected_sum=ranks*(ranks+1)/2
    if (rank_sum /= expected_sum) failures=failures+1
    call MPI_Allreduce(failures,all_failures,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    do i=0,ranks-1
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
        if (rank==i) then
            write(output_unit,'(A,I0,A,A,A,I0,A,I0,A,I0)') &
                'MPI_RUNTIME rank=',rank,' host=',trim(hostname(:host_length)), &
                ' blas_threads=',threads,' sum=',rank_sum,' failures=',failures
            call report_env('OPENBLAS_NUM_THREADS')
            call report_env('OMP_NUM_THREADS')
            call report_env('MKL_NUM_THREADS')
            call report_env('LD_LIBRARY_PATH')
            call report_env('PBC_J2')
            call report_env('PBC_SR_ENERGY')
            call report_env('PBC_SR_STEP')
            call report_env('PBC_SR_SHIFT')
            call report_env('PBC_THERMAL_SWEEPS')
            call report_env('PBC_DUMP_SAMPLES')
            call flush(output_unit)
        endif
    enddo
    if (all_failures /= 0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    call MPI_Finalize(ierr)
contains
    subroutine report_env(name)
        character(*), intent(in) :: name
        character(8192) :: actual
        call get_environment_variable(name,actual)
        write(output_unit,'(A,I0,4A)') 'MPI_RUNTIME_ENV rank=',rank, &
            ' name=',name,' value=',trim(actual)
    end subroutine

    subroutine expect_env(name, expected)
        character(*), intent(in) :: name, expected
        character(8192) :: actual
        integer :: env_status
        call get_environment_variable(name,actual,status=env_status)
        if (env_status /= 0 .or. trim(actual) /= expected) then
            failures=failures+1
            write(output_unit,'(A,I0,4A)') 'MPI_RUNTIME_ENV_FAIL rank=',rank, &
                ' name=',name,' actual=',trim(actual)
        endif
    end subroutine
end program
