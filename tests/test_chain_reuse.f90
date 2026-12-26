! Compare production samplers to a direct, seeded trajectory across tensor changes.
program test_chain_reuse
    use mpi
    use Tensor_type, only: Tensor, assignment(=)
    use datas, only: n,D,Dc,base,Tin,spinconfig,eg_site,set_seed,set_output_cpu_info
    use init, only: spin_init_random,spin_init_tensor,spin_destory
    use core, only: get_spin_weight
    use energy_compute, only: Heis_energy
    use sampling, only: n_ind,n_thermalize,mc_step_sz0,mc_sweep_sz0,get_channel
    use grad_op_mc, only: sampling_grad_sz0,get_gradient
    use sr_solver, only: sr_context,sr_allocate,SR_SUCCESS
    use stochastic_reconf, only: collect_sr_samples
    use small_system_support, only: initialize_fixture
    implicit none
    integer, parameter :: samples=4
    type(sr_context) :: ctx
    type(Tensor) :: sr_bits,reference_bits,delta(n,n),correlation(n,n)
    type(spinconfig) :: gradient_tail
    type(eg_site) :: bonds(n,n)
    real(8), allocatable :: gradient_energies(:)
    real(8) :: reference_energies(samples),max_error
    real(8), pointer :: values(:)
    integer :: ierr,rank,failures,total_failures,status,state,i,j,seed
    integer :: reference_states(n*n,samples)
    logical :: have_bits,need_gradient
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    if(n/=4.or.D/=2.or.Dc/=16.or.base/=2) call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    call initialize_fixture()
    n_ind=samples
    n_thermalize=2*n*n
    call sr_allocate(ctx,D**4,n*n,samples,MPI_COMM_WORLD,status)
    if(status/=SR_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,2,ierr)
    allocate(gradient_energies(samples))
    have_bits=.false.
    failures=0
    call compare_sweeps()
    max_error=0d0
    do state=0,2
        if(state>0) then
            ! Nonuniform change makes rebuilding with new Tin observable.
            call Tin(2,3)%pointer(values)
            values(1::2)=values(1::2)*(1d0+0.08d0*state)
            nullify(values)
        endif
        seed=-9011-17*rank-101*state
        need_gradient=state<2
        call reset_seed(seed)
        call reference_round(state==0)
        call reset_seed(seed)
        call collect_sr_samples(ctx,sr_bits,have_bits,need_gradient,status)
        call require(status==SR_SUCCESS,'SR collection status')
        call require(have_bits,'SR retains terminal spins')
        max_error=max(max_error,maxval(abs(ctx%energy-reference_energies)))
        call require(maxval(abs(ctx%energy-reference_energies))<5d-10,'SR energies match direct trajectory')
        if(need_gradient) call require(all(ctx%state==reference_states),'SR sample configurations match direct trajectory')
        call check_bits(sr_bits,reference_bits,'SR terminal configuration')
        call reset_seed(seed)
        call sampling_grad_sz0(state,rank,gradient_energies,delta,correlation,bonds, &
            spin_in=gradient_tail,measure_gradient=need_gradient)
        call require(gradient_tail%spin_stat==1,'gradient retains terminal spins')
        max_error=max(max_error,maxval(abs(gradient_energies-reference_energies)))
        call require(maxval(abs(gradient_energies-reference_energies))<5d-10, &
            'gradient energies match direct trajectory')
        if(gradient_tail%spin_stat==1) call check_bits(gradient_tail%s,reference_bits,'gradient terminal configuration')
        do j=1,n
            do i=1,n
                call delta(i,j)%deallocate()
                call correlation(i,j)%deallocate()
            enddo
        enddo
    enddo
    call MPI_Allreduce(failures,total_failures,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    if(rank==0) then
        write(*,'(a,es16.8)') 'max local energy error = ',max_error
        if(total_failures==0) write(*,'(a)') &
            'PASS initial thermalization, terminal-spin reuse, updated-tensor rebuild, no update thermalization'
    endif
    if(total_failures/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    call MPI_Finalize(ierr)
contains
    subroutine compare_sweeps()
        type(spinconfig) :: chain,reference,trial
        integer :: batch,move,count
        integer, parameter :: lengths(5)=[0,1,3,n*n,2*n*n]
        call reset_seed(-7321-rank)
        call spin_init_random(chain)
        call get_spin_weight(chain)
        call get_channel(chain)
        reference=chain
        do batch=1,size(lengths)
            count=lengths(batch)
            call get_gradient(chain)
            call get_gradient(reference)
            call reset_seed(-8311-batch-rank)
            do move=1,count
                call mc_step_sz0(reference,trial)
                reference=trial
                call spin_destory(trial)
            enddo
            call reset_seed(-8311-batch-rank)
            call mc_sweep_sz0(chain,count)
            call check_bits(chain%s,reference%s,'paired sweep trajectory')
            call require(chain%spin_channel==reference%spin_channel,'paired proposal channel count')
            call require(abs(chain%spin_weight-reference%spin_weight)<1d-12*max(1d0,abs(reference%spin_weight)), &
                         'paired sweep amplitude')
            call require(chain%weight_gradient%tn_stat==reference%weight_gradient%tn_stat,'gradient cache validity')
            call require(all(chain%Tensor%num_imp==0),'no pending impurities after sweep')
        enddo
        call spin_destory(chain)
        call spin_destory(reference)
    end subroutine
    subroutine reset_seed(value)
        integer,intent(in) :: value
        call set_output_cpu_info(rank,1,ierr)
        call set_seed(value)
    end subroutine
    subroutine require(ok,label)
        logical,intent(in) :: ok
        character(*),intent(in) :: label
        if(.not.ok) then
            failures=failures+1
            write(*,*) 'FAIL rank',rank,trim(label)
        endif
    end subroutine
    subroutine check_bits(a,b,label)
        type(Tensor),intent(in) :: a,b
        character(*),intent(in) :: label
        integer :: x,y
        do y=1,n
            do x=1,n
                call require(a%ii([x,y])==b%ii([x,y]),label)
            enddo
        enddo
    end subroutine
    subroutine reference_round(first)
        logical,intent(in) :: first
        type(spinconfig) :: spin,next
        integer :: move,sample,x,y
        if(first) then
            call spin_init_random(spin)
        else
            spin%s=reference_bits
            spin%spin_stat=1
            call spin_init_tensor(spin)
        endif
        call get_spin_weight(spin)
        call get_channel(spin)
        if(first) then
            do move=1,2*n*n
                call mc_step_sz0(spin,next)
                spin=next
                call spin_destory(next)
            enddo
        endif
        do sample=1,samples
            do move=1,n*n
                call mc_step_sz0(spin,next)
                spin=next
                call spin_destory(next)
            enddo
            call Heis_energy(spin)
            reference_energies(sample)=spin%spin_energy
            do y=1,n
                do x=1,n
                    reference_states(x+n*(y-1),sample)=1
                    if(spin%s%ii([x,y])==-1) reference_states(x+n*(y-1),sample)=2
                enddo
            enddo
        enddo
        reference_bits=spin%s
        call spin_destory(spin)
    end subroutine
end program
