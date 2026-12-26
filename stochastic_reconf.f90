module stochastic_reconf
    use optimizer_timing, only: open_step_timing, checkpoint_finished, close_step_timing, timer_stamp, &
        accumulate_time, sample_finished, chain_setup, sweep, energy_eval, derivative, solver, update
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use mpi
    use Tensor_type, only: Tensor, assignment(=), mpi_bcast_tensor
    use datas, only: n, D, Tin, spinconfig, plaquette_pool, set_seed, set_output_cpu_info
    use core, only: get_spin_weight
    use init, only: spin_init_tensor, spin_destory
    use sampling, only: n_ind, thermalize_sz0, mc_sweep_sz0, get_channel
    use energy_compute, only: Heis_energy
    use grad_op_mc, only: get_gradient
    use run_config, only: env_int, env_real, env_logical, env_string, seed_for_rank
    use mc_numerics, only: mc_stats, compute_chain_stats, MC_STATS_OK
    use sr_solver
    implicit none
    private
    public :: SR, store_sr_sample, apply_sr_update
    public :: collect_sr_samples
contains
    subroutine SR()
        type(sr_context) :: ctx
        type(sr_result) :: result
        type(mc_stats) :: stats
        type(Tensor) :: chain_bits
        integer :: rank,ranks,ierr,status,state_index,steps,samples,maxiter,energy_unit,diagnostic_unit,ios
        integer :: fallback_maxiter
        real(8) :: eta,shift,rtol,atol,force_scale,t0,times(4),max_times(4)
        real(8), allocatable :: direction(:)
        logical :: initialized,owns_mpi,have_bits,need_gradient,dump_samples,solve_ok,defer_terminal,packed_bcast
        character(:), allocatable :: energy_convention,solver_mode
        call MPI_Initialized(initialized,ierr)
        owns_mpi=.not.initialized
        if(owns_mpi) call MPI_Init(ierr)
        call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
        call MPI_Comm_size(MPI_COMM_WORLD,ranks,ierr)
        ! TNSP rehashes seeds when its MPI flag is set; seed with that flag cleared.
        call set_output_cpu_info(rank,1,ierr)
        call set_seed(seed_for_rank(rank))
        call set_output_cpu_info(0,ranks,ierr)
        steps=env_int('PBC_STEPS',100)
        samples=env_int('PBC_SAMPLES',n_ind)
        eta=env_real('PBC_SR_STEP',0.02d0)
        shift=env_real('PBC_SR_SHIFT',1.0d-3)
        rtol=env_real('PBC_SR_RTOL',1.0d-8)
        atol=env_real('PBC_SR_ATOL',1.0d-12)
        maxiter=env_int('PBC_SR_MAXITER',1000)
        fallback_maxiter=env_int('PBC_SR_FALLBACK_MAXITER',0)
        solver_mode=env_string('PBC_SR_SOLVER','auto')
        energy_convention=env_string('PBC_SR_ENERGY','total')
        dump_samples=env_logical('PBC_DUMP_SAMPLES',.false.)
        ! A continuation segment measures this same tensor before its first update.
        ! Never suppress an evaluation-only run or the final energy by default.
        defer_terminal=env_logical('PBC_DEFER_TERMINAL',.false.).and.steps>0
        call MPI_Bcast(defer_terminal,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
        if(rank==0) packed_bcast=env_logical('PBC_PACKED_BCAST',.false.).and.ranks>1
        call MPI_Bcast(packed_bcast,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
        if(rank==0.and.packed_bcast) write(*,'(a)') 'SR tensor broadcast = packed'
        force_scale=1.0d0
        select case(energy_convention)
        case('per_site')
        case('total'); force_scale=real(n*n,8)
        case default
            if(rank==0) write(*,'(a)') 'PBC_SR_ENERGY must be per_site or total'
            call MPI_Abort(MPI_COMM_WORLD,SR_INVALID,ierr)
        end select
        if(steps<0.or.samples<1.or.eta<0.or.shift<=0.or.rtol<0.or.atol<0.or.maxiter<0.or.fallback_maxiter<0) then
            if(rank==0) write(*,'(a)') 'Invalid SR steps/samples/step/shift/tolerances/iteration limit'
            call MPI_Abort(MPI_COMM_WORLD,SR_INVALID,ierr)
        endif
        if(rank==0) then
            open(newunit=energy_unit,file='SR_E.dat',status='new',action='write',iostat=ios)
            if(ios/=0) call output_failure('SR_E.dat')
            open(newunit=diagnostic_unit,file='SR_diagnostics.dat',status='new',action='write',iostat=ios)
            if(ios/=0) call output_failure('SR_diagnostics.dat')
            write(energy_unit,'(a)') '# state_index energy_per_site sem_block'
            write(diagnostic_unit,'(a)') '# state_index energy_per_site variance sem_naive sem_block ESS tau_int '// &
                'stats_status cg_status cg_iterations true_residual rhs_norm t_sampling t_statistics t_prepare t_cg force_scale eta'
            write(*,'(a,a,a,es12.4,a,es12.4)') 'SR energy=',energy_convention, &
                ' force_scale=',force_scale,' step=',eta
            write(*,'(a)') 'Heis_energy and all reported energies are per site; total multiplies only the SR force by n*n.'
            write(*,'(a)') 'Chain policy: initial thermalization only; reuse terminal spins after each tensor update.'
        endif
        call sr_allocate(ctx,D**4,n*n,samples,MPI_COMM_WORLD,status)
        if(status/=SR_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,status,ierr)
        if(solver_mode=='auto') then
            solver_mode='parameter'
            if(n>=16.and.ctx%nparam>ctx%ntotal) solver_mode='sample'
        endif
        if(solver_mode/='parameter'.and.solver_mode/='sample') then
            if(rank==0) write(*,'(a)') 'PBC_SR_SOLVER must be auto, parameter or sample'
            call MPI_Abort(MPI_COMM_WORLD,SR_INVALID,ierr)
        endif
        if(rank==0) write(*,'(a,a)') 'SR solver space = ',solver_mode
        allocate(direction(ctx%nparam))
        call open_step_timing(rank)
        have_bits=.false.
        do state_index=0,steps
            ! Preserve this completed update before the next long measurement.
            ! A checkpoint may exist before its corresponding energy row.
            if(rank==0) call write_sr_checkpoint(state_index)
            call checkpoint_finished(state_index)
            need_gradient=state_index<steps
            if(defer_terminal.and..not.need_gradient) then
                if(rank==0) write(*,'(a,i0)') 'Terminal measurement deferred to next segment at state ',state_index
                exit
            endif
            times=0.0d0
            t0=MPI_Wtime()
            call collect_sr_samples(ctx,chain_bits,have_bits,need_gradient,status)
            times(1)=MPI_Wtime()-t0
            if(status/=SR_SUCCESS) then
                if(rank==0) write(*,'(a,i0)') 'SR sampling failed, status=',status
                call MPI_Abort(MPI_COMM_WORLD,status,ierr)
            endif
            t0=MPI_Wtime()
            call compute_chain_stats(ctx%energy,MPI_COMM_WORLD,stats)
            times(2)=MPI_Wtime()-t0
            if(stats%status/=MC_STATS_OK) then
                if(rank==0) write(*,'(a,i0)') 'SR statistics failed, status=',stats%status
                call MPI_Abort(MPI_COMM_WORLD,stats%status,ierr)
            endif
            if(dump_samples.and.need_gradient) call dump_sr_samples(ctx,state_index,rank)
            result=sr_result()
            result%status=-1 ! The last state is measured without another update.
            result%residual_norm=0.0d0
            if(need_gradient) then
                t0=MPI_Wtime()
                call sr_prepare(ctx,shift,status)
                times(3)=MPI_Wtime()-t0
                if(status==SR_SUCCESS) then
                    ! C d = cov(O,E_H); there is no factor two in the imaginary-time SR equation.
                    ! The old per-site force with eta=.1 means eta_total=.1/(n*n).
                    ctx%rhs=force_scale*ctx%rhs
                    t0=MPI_Wtime()
                    if(solver_mode=='sample') then
                        call sr_sample_pcg(ctx,force_scale,direction,rtol,atol,maxiter,result, &
                            env_logical('PBC_SR_DISTRIBUTED',.false.))
                        if(fallback_maxiter>0.and.(result%status==SR_MAXITER.or.result%status==SR_BREAKDOWN)) then
                            if(rank==0) write(*,*) 'Retrying parameter-space PCG on the same samples. First solve:', &
                                result%status,result%iterations,result%residual_norm
                            call sr_pcg(ctx,direction,rtol,atol,fallback_maxiter,result)
                        endif
                    else
                        call sr_pcg(ctx,direction,rtol,atol,maxiter,result)
                    endif
                    times(4)=MPI_Wtime()-t0
                    call accumulate_time(solver,t0)
                else
                    result%status=status
                endif
            endif
            call MPI_Reduce(times,max_times,4,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
            if(rank==0) then
                write(energy_unit,*) state_index,stats%mean,stats%sem_block
                flush(energy_unit)
                write(diagnostic_unit,*) state_index,stats%mean,stats%variance,stats%sem_naive,stats%sem_block, &
                    stats%ess,stats%tau_int,stats%status,result%status,result%iterations,result%residual_norm, &
                    result%rhs_norm,max_times,force_scale,eta
                flush(diagnostic_unit)
            endif
            if(.not.need_gradient) exit
            solve_ok=result%status==SR_SUCCESS.or.result%status==SR_ZERO_RHS
            if(.not.solve_ok) then
                if(rank==0) write(*,'(a,i0,a,i0)') 'SR stopped at measured state ',state_index, &
                    ': no parameter update after solver status ',result%status
                if(rank==0) then
                    close(energy_unit)
                    close(diagnostic_unit)
                endif
                ! Every rank waits until the measured checkpoint and diagnostics are written and closed.
                call MPI_Barrier(MPI_COMM_WORLD,ierr)
                call MPI_Abort(MPI_COMM_WORLD,result%status,ierr)
                return
            endif
            status=SR_SUCCESS
            t0=timer_stamp()
            if(rank==0) call apply_sr_update(direction,eta,status)
            call MPI_Bcast(status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
            if(status/=SR_SUCCESS) then
                if(rank==0) write(*,'(a,i0)') 'SR update rejected, status=',status
                if(rank==0) then
                    close(energy_unit)
                    close(diagnostic_unit)
                endif
                call MPI_Barrier(MPI_COMM_WORLD,ierr)
                call MPI_Abort(MPI_COMM_WORLD,status,ierr)
                return
            endif
            if(packed_bcast) then
                ! The solve is finished. Reuse its direction buffer until the next solve.
                if(rank==0) call copy_sr_values(direction,.true.)
                call MPI_Bcast(direction,ctx%nparam,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
                if(rank/=0) call copy_sr_values(direction,.false.)
            else
                call broadcast_sr_tensors()
            endif
            call accumulate_time(update,t0)
        enddo
        call close_step_timing()
        if(rank==0) then
            close(energy_unit)
            close(diagnostic_unit)
        endif
        call chain_bits%deallocate()
        call sr_release(ctx)
        deallocate(direction)
        if(owns_mpi) call MPI_Finalize(ierr)
    end subroutine

    subroutine collect_sr_samples(ctx,chain_bits,have_bits,need_gradient,status)
        type(sr_context), intent(inout) :: ctx
        type(Tensor), intent(inout) :: chain_bits
        logical, intent(inout) :: have_bits
        logical, intent(in) :: need_gradient
        integer, intent(out) :: status
        type(spinconfig) :: spin
        type(plaquette_pool), target :: pool
        logical :: keep,save_chain
        integer :: dump_rank,dump_unit,ix,iy
        character(64) :: dump_file
        integer :: sample,local_status,ierr
        real(8) :: stamp
        ! This local chain never reaches spin_write or move_tn.
        spin%compact_sr=env_logical('PBC_COMPACT_SR',.true.)
        ! Opt in only with a suitable memory budget on every rank.
        keep=spin%compact_sr.and.env_logical('PBC_SR_KEEP_PLAQUETTES',.false.)
        ctx%prepared=.false.
        local_status=SR_SUCCESS
        stamp=timer_stamp()
        if(have_bits) then
            ! Rebuild contractions with updated tensors, retaining only spin bits.
            ! The previous terminal configuration starts the next sampling round.
            call rebuild_chain(spin,chain_bits)
        else
            call thermalize_sz0(spin)
        endif
        call accumulate_time(chain_setup,stamp)
        ! Read-only record of the Markov states before the first update only.
        save_chain=.not.have_bits.and.env_logical('PBC_SAVE_CHAIN',.false.)
        if(save_chain) then
            call MPI_Comm_rank(MPI_COMM_WORLD,dump_rank,ierr)
            write(dump_file,'("state0_chain_",i5.5,".dat")') dump_rank
            open(newunit=dump_unit,file=trim(dump_file),status='new',action='write')
        endif
        call sample_finished(0,ctx%nlocal)
        do sample=1,ctx%nlocal
            if(local_status/=SR_SUCCESS) exit
            stamp=timer_stamp()
            if(keep) then
                call mc_sweep_sz0(spin,n*n,pool)
            else
                call mc_sweep_sz0(spin,n*n)
            endif
            call accumulate_time(sweep,stamp)
            if(.not.ieee_is_finite(spin%spin_weight).or.spin%spin_weight==0.0d0) then
                local_status=SR_NONFINITE
                exit
            endif
            if(keep) then
                call Heis_energy(spin,pool=pool)
            else
                call Heis_energy(spin)
            endif
            call accumulate_time(energy_eval,stamp)
            if(.not.ieee_is_finite(spin%spin_energy)) then
                local_status=SR_NONFINITE
                exit
            endif
            if(save_chain) then
                write(dump_unit,'(i8,2es27.17e3,1x,*(i1))') sample,spin%spin_weight,spin%spin_energy, &
                    (((spin%s%ii([ix,iy])+1)/2,ix=1,n),iy=1,n)
                flush(dump_unit)
            endif
            if(need_gradient) then
                call get_gradient(spin)
                call store_sr_sample(ctx,sample,spin,local_status)
                call accumulate_time(derivative,stamp)
            else
                ctx%energy(sample)=spin%spin_energy
            endif
            ! Retain one chain network for the next Markov sweep. No sample
            ! keeps a network or gradient cache after its compact derivative is stored.
            if(allocated(spin%weight_gradient%Tt)) deallocate(spin%weight_gradient%Tt)
            spin%weight_gradient%tn_stat=0
            call sample_finished(sample,ctx%nlocal)
        enddo
        if(save_chain) close(dump_unit)
        if(local_status==SR_SUCCESS) then
            chain_bits=spin%s
            have_bits=.true.
        endif
#ifdef PBC_POOL_TRACE
        if(keep) write(*,*) 'POOL18',pool%queries,pool%hits
#endif
        if(allocated(pool%cell)) deallocate(pool%cell)
        call spin_destory(spin)
        call MPI_Allreduce(local_status,status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    end subroutine

    subroutine rebuild_chain(spin,bits)
        type(spinconfig), intent(inout) :: spin
        type(Tensor), intent(in) :: bits
        spin%s=bits
        spin%spin_stat=1
        call spin_init_tensor(spin)
        call get_spin_weight(spin)
        call get_channel(spin)
    end subroutine

    subroutine store_sr_sample(ctx,sample,spin,status)
        type(sr_context), intent(inout) :: ctx
        integer, intent(in) :: sample
        type(spinconfig), intent(inout) :: spin
        integer, intent(out) :: status
        real(8), pointer :: elements(:)
        integer :: i,j,site,bit
        status=SR_INVALID
        if(.not.allocated(ctx%jac)) return
        if(ctx%nblock/=D**4.or.ctx%nsite/=n*n.or.sample<1.or.sample>ctx%nlocal) return
        if(.not.allocated(spin%weight_gradient%Tt)) return
        if(.not.ieee_is_finite(spin%spin_weight).or..not.ieee_is_finite(spin%spin_energy)) then
            status=SR_NONFINITE
            return
        endif
        if(spin%spin_weight==0.0d0) then
            status=SR_NONFINITE
            return
        endif
        ctx%prepared=.false.
        ctx%energy(sample)=spin%spin_energy
        do j=1,n
            do i=1,n
                site=i+n*(j-1)
                bit=spin%s%ii([i,j])
                if(abs(bit)/=1) return
                ctx%state(site,sample)=1
                if(bit==-1) ctx%state(site,sample)=2
                call spin%weight_gradient%Tt(i,j)%A%pointer(elements)
                if(size(elements)/=D**4) return
                if(.not.all(ieee_is_finite(elements))) then
                    status=SR_NONFINITE
                    return
                endif
                if(abs(spin%spin_weight)<1.0d0) then
                    if(any(abs(elements)>huge(1.0d0)*abs(spin%spin_weight))) then
                        status=SR_NONFINITE
                        return
                    endif
                endif
                ctx%jac(:,sample,site)=elements/spin%spin_weight
            enddo
        enddo
        status=SR_SUCCESS
    end subroutine

    subroutine apply_sr_update(direction,eta,status)
        real(8), intent(in) :: direction(:),eta
        integer, intent(out) :: status
        real(8), pointer :: elements(:)
        real(8), allocatable :: candidate(:)
        integer :: i,j,site,physical,first,last,nb
        status=SR_INVALID
        nb=D**4
        if(size(direction)/=2*nb*n*n) return
        status=SR_NONFINITE
        if(.not.all(ieee_is_finite(direction)).or..not.ieee_is_finite(eta)) return
        allocate(candidate(size(direction)))
        do j=1,n
            do i=1,n
                site=i+n*(j-1)
                call Tin(i,j)%pointer(elements)
                if(size(elements)/=2*nb) then
                    status=SR_INVALID
                    return
                endif
                do physical=1,2
                    first=nb*((physical-1)+2*(site-1))+1
                    last=first+nb-1
                    candidate(first:last)=elements(physical:2*nb:2)-eta*direction(first:last)
                enddo
            enddo
        enddo
        if(.not.all(ieee_is_finite(candidate))) return
        ! Validate the complete candidate before mutating any tensor.
        do j=1,n
            do i=1,n
                site=i+n*(j-1)
                call Tin(i,j)%pointer(elements)
                do physical=1,2
                    first=nb*((physical-1)+2*(site-1))+1
                    last=first+nb-1
                    elements(physical:2*nb:2)=candidate(first:last)
                enddo
            enddo
        enddo
        status=SR_SUCCESS
    end subroutine

    subroutine copy_sr_values(buffer,pack)
        real(8), intent(inout) :: buffer(:)
        logical, intent(in) :: pack
        real(8), pointer :: elements(:)
        integer, parameter :: block=2*D**4
        integer :: i,j,offset,ierr
        ! Tin_init installs the same named dimensions on every rank. An SR
        ! update changes only the values, in the existing interleaved layout.
        offset=0
        do j=1,n
            do i=1,n
                call Tin(i,j)%pointer(elements)
                if(size(elements)/=block) then
                    write(*,'(a,2i6)') 'Invalid SR tensor size at site ',i,j
                    call MPI_Abort(MPI_COMM_WORLD,SR_INVALID,ierr)
                    return
                endif
                if(pack) then
                    buffer(offset+1:offset+block)=elements
                else
                    elements=buffer(offset+1:offset+block)
                endif
                offset=offset+block
            enddo
        enddo
    end subroutine

    subroutine broadcast_sr_tensors()
        integer :: i,j,ierr
        do j=1,n
            do i=1,n
                call mpi_bcast_tensor(Tin(i,j),0,ierr,MPI_COMM_WORLD)
            enddo
        enddo
    end subroutine

    subroutine write_sr_checkpoint(state_index)
        integer, intent(in) :: state_index
        integer :: unit,ios,i,j
        character(80) :: filename
        write(filename,'(a,i0,a)') 'Tensor_SR',state_index,'.dat'
        open(newunit=unit,file=trim(filename),status='new',action='write',iostat=ios)
        if(ios/=0) call output_failure(trim(filename))
        do j=1,n
            do i=1,n
                call Tin(i,j)%write(unit)
            enddo
        enddo
        close(unit)
    end subroutine

    subroutine dump_sr_samples(ctx,state_index,rank)
        type(sr_context), intent(in) :: ctx
        integer, intent(in) :: state_index,rank
        integer :: unit,ios,sample,b,site
        character(120) :: filename
        write(filename,'(a,i0,a,i0,a)') 'SR_samples_state',state_index,'_rank',rank,'.dat'
        open(newunit=unit,file=trim(filename),status='new',action='write',iostat=ios)
        if(ios/=0) call output_failure(trim(filename))
        write(unit,'(a,3(1x,i0))') '# nblock nsite nlocal',ctx%nblock,ctx%nsite,ctx%nlocal
        write(unit,'(a)') '# sample energy_per_site physical_states_by_site raw_log_derivatives_by_block_then_site'
        do sample=1,ctx%nlocal
            write(unit,*) sample,ctx%energy(sample),ctx%state(:,sample), &
                ((ctx%jac(b,sample,site),b=1,ctx%nblock),site=1,ctx%nsite)
        enddo
        close(unit)
    end subroutine

    subroutine output_failure(filename)
        character(*), intent(in) :: filename
        integer :: ierr
        write(*,'(a)') 'Cannot create new SR output: '//filename
        call MPI_Abort(MPI_COMM_WORLD,SR_INVALID,ierr)
    end subroutine
end module
