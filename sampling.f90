module sampling
	!core of sampling
    use iso_fortran_env, only: error_unit
    use run_config, only: env_int
    use mc_numerics, only: metropolis_probability
    use TData_module
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	implicit none
	 
    
    private :: initialize_chain_if_needed, draw_pair, accept_pair

    integer :: nc=n*n*30
	integer :: n_thermalize=n*n*30
	integer :: n_ind = 100
    
	integer :: nt_grad=100*n*n
    integer :: nt=100*n*n
     
	type(Tensor) :: spin_thermal
	integer :: spin_thermal_stat=0  !label if spin_thermal has an effective value

	
contains

    subroutine configure_sampling()
        integer :: thermal_sweeps
        n_ind=env_int('PBC_SAMPLES',100)
        thermal_sweeps=env_int('PBC_THERMAL_SWEEPS',30)
        if (n_ind<1.or.thermal_sweeps<0) error stop 'invalid sampling count or thermalization sweeps'
        if (n_ind>huge(n_ind)/(n*n).or.thermal_sweeps>huge(thermal_sweeps)/(n*n)) &
            error stop 'sampling counts exceed integer range'
        n_thermalize=thermal_sweeps*n*n
        nc=n_thermalize
        nt_grad=n_ind*n*n
        nt=nt_grad
    end subroutine
	
	 
    subroutine thermalize_sz0(spin)
        type(spinconfig) :: spin
        call spin_init_random(spin)
        call get_spin_weight(spin)
        call get_channel(spin)
        call mc_sweep_sz0(spin,n_thermalize)
    end subroutine

    subroutine initialize_chain_if_needed(spin)
        type(spinconfig), intent(inout) :: spin
        if(spin%spin_stat==0) error stop 'uninitialized MC configuration'
        if(spin%Tensor(1)%tn_stat==0) then
            call spin_init_tensor(spin)
            call get_spin_weight(spin)
            call get_channel(spin)
        endif
    end subroutine

    subroutine draw_pair(spin,i,j,k,m)
        type(spinconfig), intent(in) :: spin
        integer, intent(out) :: i,j,k,m
        real(8) :: r
        do
            r=randomnumber()
            i=int(r*n)+1
            j=mod(int(r*n**2)+1,n)
            if(j==0) j=n
            if(randomnumber()>=0.5d0) then
                k=i
                m=mod(j,n)+1
            else
                k=mod(i,n)+1
                m=j
            endif
            if(spin%s%ii([i,j])+spin%s%ii([k,m])==0) return
        enddo
    end subroutine

    logical function accept_pair(old_weight,new_weight,old_channels,new_channels)
        real(8), intent(in) :: old_weight,new_weight
        integer, intent(in) :: old_channels,new_channels
        logical :: valid
        real(8) :: p
        p=metropolis_probability(old_weight,new_weight,old_channels,new_channels,valid)
        if(.not.valid) then
            write(error_unit,'(a,2es24.15,2i10)') 'invalid Metropolis weights/channels: ', &
                old_weight,new_weight,old_channels,new_channels
            error stop 'undefined Metropolis ratio; check raw TRG contraction scale'
        endif
        accept_pair=.true.
        if(p<1d0) accept_pair=randomnumber()<p
    end function

    ! Two-state interface for callers that retain the old chain or supply a proposal.
    subroutine mc_step_sz0(spin,spin1)
        type(spinconfig) :: spin,spin1
        integer :: i,j,k,m,level
        call initialize_chain_if_needed(spin)
        if(spin1%spin_stat/=1) then
            call draw_pair(spin,i,j,k,m)
            call spin_flip_pair(spin,spin1,i,j,i22=k,j22=m)
        endif
        call get_channel(spin1)
        if(accept_pair(spin%spin_weight,spin1%spin_weight,spin%spin_channel,spin1%spin_channel)) then
            do level=1,2*l-1
                call ist_imp(spin1%Tensor(level))
            enddo
        else
            spin1=spin
        endif
    end subroutine

    subroutine mc_sweep_sz0(spin,moves,pool)
        type(plaquette_pool), target, optional, intent(inout) :: pool
        type(spinconfig), intent(inout) :: spin
        integer, intent(in) :: moves
        type(terminal_factors), allocatable :: factors
        type(trial_cache) :: cache
        type(spinconfig) :: next
        integer :: move,i,j,k,m,old_bit,old_channels,level,h
        integer, parameter :: top=2*l-1
        real(8) :: old_weight
        if(moves==0) return
#ifdef PBC_REUSE_STATS
        call reset_reuse_counts()
#endif
        call initialize_chain_if_needed(spin)
        if(base==3) allocate(factors)
        call start_trial_cache(cache,spin%s,pool)
        cache%compact_sr=spin%compact_sr
        if(l>=3) call start_sweep_splits(cache)
        do move=1,moves
            ! External energy callers may supply a chain with pending impurities.
            if(any(spin%Tensor%num_imp/=0)) then
                call mc_step_sz0(spin,next)
                spin=next
                call spin_destory(next)
                call start_trial_cache(cache,spin%s,pool)
                cache%compact_sr=spin%compact_sr
                if(l>=3) call start_sweep_splits(cache)
                cycle
            endif
            call draw_pair(spin,i,j,k,m)
            old_weight=spin%spin_weight
            old_channels=spin%spin_channel
            old_bit=spin%s%ii([i,j])
            call spin%s%setValue([i,j],-old_bit)
            call spin%s%setValue([k,m],old_bit)
            call get_channel(spin)
            call set_pair_impurities(spin%Tensor(1),i,j,-old_bit,k,m,old_bit,cache)
            call spin_wf_with_imp(spin,factors,cache)
            if(accept_pair(old_weight,spin%spin_weight,old_channels,spin%spin_channel)) then
                if(allocated(factors)) then
                    do h=1,spin%Tensor(top)%num_imp
                        associate(pos=>spin%Tensor(top)%imp(h)%pos)
                            factors%site(pos(1),pos(2),:)%node_stat=0
                        end associate
                    enddo
                endif
                do level=1,top
                    call ist_imp(spin%Tensor(level))
                enddo
                if(allocated(spin%weight_gradient%Tt)) deallocate(spin%weight_gradient%Tt)
                spin%weight_gradient%tn_stat=0
            else
                call spin%s%setValue([i,j],old_bit)
                call spin%s%setValue([k,m],-old_bit)
                cache%bits(i,j)=1-cache%bits(i,j)
                cache%bits(k,m)=1-cache%bits(k,m)
                spin%spin_channel=old_channels
                spin%spin_weight=old_weight
                do level=1,top
                    deallocate(spin%Tensor(level)%imp)
                    spin%Tensor(level)%num_imp=0
                enddo
            endif
        enddo
#ifdef PBC_REUSE_STATS
        call show_reuse_counts('sweep')
#endif
    end subroutine

	subroutine get_channel(spin)
        implicit none
		type(spinconfig) :: spin
		integer :: i,j,i1,j1
		integer :: channel
		 
		if(spin%spin_stat==0) then
			stop 'error_at_channel!'
		endif
			 
		channel=0
		do i=1,n
			do j=1,n
			i1=i
	        j1=j+1
		    if(j1>n) j1=1
                         
			if(spin%s%ii([i,j])+spin%s%ii([i1,j1])==0) then
				channel=channel+1
	        endif
                            
		    if(spin%s%ii([j,i])+spin%s%ii([j1,i1])==0) then
			    channel=channel+1
	        endif
                         
		    end do
	    end do
		spin%spin_channel=channel
    end subroutine
	 
     
    
end module
