module optimizer_timing
    use iso_fortran_env, only: real64
    use mpi
    use run_config, only: env_logical
    implicit none
    private
    public :: open_step_timing, checkpoint_finished, close_step_timing, timer_stamp, &
              accumulate_time, sample_finished, chain_setup, sweep, energy_eval, derivative, solver, update
    integer, parameter :: chain_setup=1, sweep=2, energy_eval=3, derivative=4, solver=5, update=6
    logical :: enabled=.false.
    integer :: my_rank, step_unit, progress_unit, current_state, balance_unit
    real(real64), allocatable :: by_rank(:,:)
    real(real64) :: checkpoint_time, seconds(6)
contains
    subroutine open_step_timing(rank)
        integer, intent(in) :: rank
        integer :: ios,ierr,nproc
        enabled=env_logical('PBC_STEP_TIMING',.false.)
        if(.not.enabled) return
        my_rank=rank
        seconds=0
        call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierr)
        allocate(by_rank(6,merge(nproc,1,rank==0)))
        if(rank/=0) return
        open(newunit=balance_unit,file='rank_balance.dat',status='new',iostat=ios)
        if(ios/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
        write(balance_unit,'(a)') '# update ranks slowest_rank mean_sampling_s max_sampling_s mean_over_max '// &
            'mean_setup_s mean_sweep_s mean_energy_s mean_derivatives_s mean_solver_s mean_broadcast_s'
        open(newunit=step_unit,file='step_timing.dat',status='new',iostat=ios)
        if(ios/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
        write(step_unit,'(a)') '# completed_update checkpoint_to_checkpoint_s chain_setup_max_s sweep_max_s '// &
            'energy_max_s derivatives_max_s solver_max_s update_broadcast_max_s'
        open(newunit=progress_unit,file='sample_progress.dat',status='new',iostat=ios)
        if(ios/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
        write(progress_unit,'(a)') '# state rank0_samples_done rank0_samples_planned seconds_since_checkpoint'
        flush(step_unit)
        flush(progress_unit)
    end subroutine

    subroutine checkpoint_finished(state)
        integer, intent(in) :: state
        integer :: ierr
        real(real64) :: now,slowest(6),mean(6),peak,average
        real(real64), allocatable :: sampling(:)
        if(.not.enabled) return
        now=MPI_Wtime()
        if(state>0) then
            ! Preserve one collective per update. The largest sum on one rank
            ! can be much smaller than the sum of independent phase maxima.
            call MPI_Gather(seconds,6,MPI_DOUBLE_PRECISION,by_rank,6,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
            if(my_rank==0) then
                slowest=maxval(by_rank,dim=2)
                mean=sum(by_rank,dim=2)/size(by_rank,2)
                sampling=sum(by_rank(chain_setup:derivative,:),dim=1)
                peak=maxval(sampling)
                average=sum(sampling)/size(sampling)
                write(balance_unit,*) state,size(sampling),maxloc(sampling,dim=1)-1,average,peak, &
                    average/max(peak,tiny(peak)),mean
                flush(balance_unit)
                write(step_unit,*) state,now-checkpoint_time,slowest
                flush(step_unit)
            endif
        endif
        current_state=state
        checkpoint_time=now
        seconds=0
    end subroutine

    real(real64) function timer_stamp()
        timer_stamp=0
        if(enabled) timer_stamp=MPI_Wtime()
    end function

    subroutine accumulate_time(phase,stamp)
        integer, intent(in) :: phase
        real(real64), intent(inout) :: stamp
        real(real64) :: now
        if(.not.enabled) return
        now=MPI_Wtime()
        seconds(phase)=seconds(phase)+now-stamp
        stamp=now
    end subroutine

    subroutine sample_finished(done,planned)
        integer, intent(in) :: done,planned
        if(.not.enabled) return
        if(my_rank/=0) return
        if(done<=1.or.done==planned.or.mod(done,max(1,planned/10))==0) then
            write(progress_unit,*) current_state,done,planned,MPI_Wtime()-checkpoint_time
            flush(progress_unit)
        endif
    end subroutine

    subroutine close_step_timing()
        if(.not.enabled) return
        if(my_rank==0) then
            close(balance_unit)
            close(step_unit)
            close(progress_unit)
        endif
        deallocate(by_rank)
        enabled=.false.
    end subroutine
end module
