module energy_compute
    use iso_fortran_env, only: error_unit,real64
    use run_config, only: env_logical,seed_for_rank
    use mc_numerics, only: mc_stats, compute_chain_stats, MC_STATS_OK, scaled_weight_ratio
    use TData_module
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	use sampling
	implicit none
     
contains

    subroutine compute_energy_read(init_flag)
		implicit none
		character(len=20),allocatable:: file_name(:)
		 
		character(len=5),optional :: init_flag       
		!init_flag not input (or not 'read'): calculate all the samples in the file; 
		!init_flag='read' :use the last sample as initial sample to get a new MC sequence.
		integer :: file_id 
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		double precision :: E,w1,e1t,w1t,variance
        integer :: dims(5)
		type(eg_site) :: en_t(n,n),en_t1(n,n)
		double precision,allocatable :: E_sample(:)
		type(spinconfig),allocatable :: spin_sample(:),spin
		double precision,allocatable :: e1(:), E0(:) 
		integer :: no_spin            ! No. spins in each file
		integer :: no_sample          ! No. samples if do Monte Carlo
        integer :: summ
		integer :: numproc,ierr,rank,err
        type(spinconfig) :: spin_st
        type(Tensor) :: s_temp
		 
		 
        !if(Tin_stat==0) then 
		!    call Tin_init() 
        !endif
        
		
		call mpi_init(ierr) 
		call mpi_comm_size(MPI_comm_world,numproc,ierr)
		call mpi_comm_rank(mpi_comm_world,rank,ierr)
		 
		 
		no_spin=1000
		allocate(e1(no_spin))
		allocate(E_sample(no_spin*numproc))
		nd=no_spin*numproc
		 
		allocate(file_name(numproc))
		do i=1,numproc
			file_name(i)='step_1_output_rank'+rank+'.txt'
		enddo
		
		file_id=2*rank*rank
		open(file_id,file=file_name(rank))
		read(file_id,*) no_sample		 
		 
        if(present(init_flag).and.(init_flag=='read'))then
			!use the samples read from the files as initial
			 
			 
			 
			do i=1,no_sample
				call spin%s%read(file_id)
			enddo
			 
			r=out_and_set_seed()
			do i=1,rank*no_sample*3
				r=randomnumber()
			enddo
		 
			call mpi_barrier(mpi_comm_world,ierr) 
			 
			call sampling_energy_sz0(rank,e1,en_t,spin)
			 
			 
		else
			!calculate all the energies from the files
			
			call spin%s%read(file_id)
			call spin_init_tensor(spin)
			i0=0
			do while(.not.(err<0))
				 
				i0=i0+1
				call Heis_energy(spin)
				
				e1(i0)=spin%spin_energy
				
                
           		do k=1,n
                	do l=1,n
                     
			        	en_t(k,l)%egx=en_t(k,l)%egx+spin%spin_eg(k,l)%egx 
				        en_t(k,l)%egy=en_t(k,l)%egy+spin%spin_eg(k,l)%egy 
        				en_t(k,l)%egz=en_t(k,l)%egz+spin%spin_eg(k,l)%egz 
	        			en_t(k,l)%egw=en_t(k,l)%egw+spin%spin_eg(k,l)%egw 
                        
	                enddo
    	        enddo
				 
                
				call s_temp%read(file_id)
                call spin_flip_to_target(spin,s_temp)
				
			enddo
			 
			 
			do k=1,n
				do l=1,n
					 
					call MPI_sum_eg(en_t(k,l),en_t1(k,l),ierr)
					
					en_t1(k,l)%egx=en_t1(k,l)%egx/nd
					en_t1(k,l)%egy=en_t1(k,l)%egy/nd
					en_t1(k,l)%egz=en_t1(k,l)%egz/nd
					en_t1(k,l)%egw=en_t1(k,l)%egw/nd
					 
				enddo
			enddo
			 
			call MPI_GATHER(e1,no_spin,MPI_DOUBLE,E_sample,no_spin,MPI_DOUBLE,0,mpi_comm_world,ierr)
			 
			
			E=sum(E_sample)/nd
		 
			 
			!calculate the variance of energy
			variance=0.0d0
			do k=1,nd
				variance=variance+(E_sample(k)-E)**2.0d0
			enddo
			variance=dsqrt(variance/(nd*(nd-1)))
			 
		
			if(rank==0) then
				open(3,file='Energy_out.txt',access='append')
				write(3,*) E
				close(3)
			 	 
				open(44,file='var.txt',access='append')
				write(44,*) variance
				close(44)
			 
				!out bond energy 
				open(444,file='bond_energy.txt',access='append')
				do k=1,n
					do l=1,n
						write(444,*) 'x:',en_t1(k,l)%egx
						write(444,*) 'y:',en_t1(k,l)%egy
						write(444,*) 'z:',en_t1(k,l)%egz
						write(444,*) 'w:',en_t1(k,l)%egw
					enddo
				enddo
				close(444)
			 
			endif
		 
		endif
		
	end subroutine
     
	 
    subroutine compute_energy()
        !compute energy by sampling
		implicit none
		integer :: k,l
		type(eg_site) :: en_t(n,n),en_t1(n,n)
		double precision,allocatable :: e1(:)
		integer :: numproc,ierr,rank
        logical :: initialized,owns_mpi
        type(mc_stats) :: stats
        call MPI_Initialized(initialized,ierr)
        owns_mpi=.not.initialized
        if (owns_mpi) call MPI_Init(ierr)
		call mpi_comm_size(MPI_comm_world,numproc,ierr)
		call mpi_comm_rank(mpi_comm_world,rank,ierr)
        call configure_sampling()
        call set_output_cpu_info(rank,1,ierr)
        call set_seed(seed_for_rank(rank))
        call set_output_cpu_info(0,numproc,ierr)
		 
		call mpi_barrier(mpi_comm_world,ierr)
		 
		allocate(e1(n_ind))
		
			 
		e1=0.0d0
		
		 
			
		call sampling_energy_sz0(rank,e1,en_t)
		call mpi_barrier(mpi_comm_world,ierr)
        call compute_chain_stats(e1,MPI_COMM_WORLD,stats)
        if (stats%status/=MC_STATS_OK) error stop 'invalid sampled energy statistics'
		 
		
		 
		do k=1,n
			do l=1,n
				 
				 
				call MPI_sum_eg(en_t(k,l),en_t1(k,l),ierr)
				
				
				en_t1(k,l)%egx=en_t1(k,l)%egx/real(stats%count,real64)
				en_t1(k,l)%egy=en_t1(k,l)%egy/real(stats%count,real64)
				en_t1(k,l)%egz=en_t1(k,l)%egz/real(stats%count,real64)
				en_t1(k,l)%egw=en_t1(k,l)%egw/real(stats%count,real64)
				 
			enddo
		enddo
		
		if(rank==0) then
			open(3,file='Energy_out.txt',access='append')
			write(3,*) stats%mean
			close(3)
			 
			 
			open(44,file='var.txt',access='append')
			write(44,*) stats%sem_block
			close(44)
            open(45,file='energy_diagnostics.txt',position='append')
            write(45,'(a)') '# count mean variance sem_naive sem_block ess tau_int block_size block_count'
            write(45,*) stats%count,stats%mean,stats%variance,stats%sem_naive,stats%sem_block, &
                stats%ess,stats%tau_int,stats%block_size,stats%block_count
            close(45)
			 
			 
			!out bond energy 
			open(444,file='bond_energy.txt',access='append')
			do k=1,n
				do l=1,n
					write(444,*) 'x:',en_t1(k,l)%egx
					write(444,*) 'y:',en_t1(k,l)%egy
					write(444,*) 'z:',en_t1(k,l)%egz
					write(444,*) 'w:',en_t1(k,l)%egw
				enddo
			enddo
			close(444)
			!!!!!!
			 
			 

		endif
		
		if(allocated(e1)) then
			deallocate(e1)
		endif
		
		
		call mpi_barrier(mpi_comm_world,ierr)

		if (owns_mpi) call mpi_finalize(ierr)
	end subroutine
	

	subroutine MPI_sum_eg(egsite1,egsite2,ierr)
		!sum egsite1 into egsite2 in the rank'th processor.
		implicit none
		type(eg_site) :: egsite1,egsite2
		integer :: ierr
		call MPI_ALLREDUCE(egsite1%egx,egsite2%egx,1,MPI_DOUBLE,MPI_SUM,mpi_comm_world,ierr)
		call MPI_ALLREDUCE(egsite1%egy,egsite2%egy,1,MPI_DOUBLE,MPI_SUM,mpi_comm_world,ierr)
		call MPI_ALLREDUCE(egsite1%egz,egsite2%egz,1,MPI_DOUBLE,MPI_SUM,mpi_comm_world,ierr)
		call MPI_ALLREDUCE(egsite1%egw,egsite2%egw,1,MPI_DOUBLE,MPI_SUM,mpi_comm_world,ierr)
	end subroutine



 	subroutine sampling_energy_sz0(rank,E0,en_t,spin_in)
        !using MPI
		implicit none
		type(spinconfig) :: spin
		type(spinconfig),optional :: spin_in
		integer :: file_id
		integer :: i,i0,rank,j,k,l
		double precision,allocatable :: E0(:)
		double precision :: r
        type(eg_site) :: en_t(n,n)
		integer ::x
        logical :: dump_samples
        integer :: energy_file
        character(len=80) :: filename

        dump_samples=env_logical('PBC_DUMP_SAMPLES',.false.)
		 
		 
		 
        do i=1,n
			do j=1,n
				
				en_t(i,j)%egx=0.0d0
				en_t(i,j)%egy=0.0d0
				en_t(i,j)%egz=0.0d0
				en_t(i,j)%egw=0.0d0
				 

			enddo
		enddo 
         
        if (dump_samples) then
            write(filename,'(a,i0,a)') 'output_rank',rank,'.txt'
            open(newunit=file_id,file=trim(filename),status='new')
            write(file_id,*) n_ind
            write(filename,'(a,i0,a)') 'energy_samples_rank',rank,'.txt'
            open(newunit=energy_file,file=trim(filename),status='new')
        endif
         
		if (allocated(E0)) then
            if (size(E0)/=n_ind) deallocate(E0)
        endif
		if(.not.(allocated(E0))) then
			allocate(E0(n_ind))
		endif
		 
		E0=0.0d0 
		 
		!thermalize
		if(present(spin_in)) then
			spin=spin_in
		else
			call thermalize_sz0(spin)
		endif
		 
		 
		do i0=1,n_ind
			
			 
            call mc_sweep_sz0(spin,n*n)
				  
			call Heis_energy(spin)
				
			E0(i0)=spin%spin_energy
            
                
            do k=1,n
                do l=1,n
                     
                    !!!!!!!!
		        	en_t(k,l)%egx=en_t(k,l)%egx+spin%spin_eg(k,l)%egx 
			        en_t(k,l)%egy=en_t(k,l)%egy+spin%spin_eg(k,l)%egy 
        			en_t(k,l)%egz=en_t(k,l)%egz+spin%spin_eg(k,l)%egz 
	        		en_t(k,l)%egw=en_t(k,l)%egw+spin%spin_eg(k,l)%egw 
			        !!!!!!!!
                        
                enddo
            enddo
            if (dump_samples) then
                write(energy_file,*) spin%spin_energy
                call spin%s%write(file_id)
            endif
			  
            
			
		enddo
        
        if (dump_samples) then
            close(file_id)
            close(energy_file)
        endif
        call spin_destory(spin)
         
    end subroutine
	 
	  
    !energy of a single sample
	subroutine Heis_energy(spin,cache_rows,pool)
		!calculate the energy of the heisenberg hamiltonian, also calculate the values of eigen quantities
		implicit none
		type(spinconfig) :: spin, workspace
        integer, optional, intent(in) :: cache_rows
        type(plaquette_pool), target, optional, intent(inout) :: pool
        integer :: rows
        type(trial_cache) :: cache
        logical :: retain_boundary
		double precision :: ex,ey,ez,ew,ea,eb,ec,ed
		double precision :: Ex1,Ey1,Ez1,Ew1,Ea1,Eb1,Ec1,Ed1
		integer :: x1,x2,x3,x4
		integer :: x11,x22,x33,x44
		  
		 
		!if(spin%spin_energy_stat==0) then
			 
            ! At L=24, Dc=20 the full-lattice defect cache is several GiB per chain.
#ifdef PBC_REUSE_STATS
            call reset_reuse_counts()
#endif
            rows=merge(4,n,n>=32.or.(n==24.and.Dc==20))
            if(spin%compact_sr) rows=min(4,n)
            if(present(cache_rows)) rows=max(1,min(n,cache_rows))
            Ex1=0.0d0
			Ey1=0.0d0
			Ez1=0.0d0
			Ew1=0.0d0
		 
			Ea1=0.0d0
			Eb1=0.0d0
			Ec1=0.0d0
			Ed1=0.0d0

		 
			do x1=1,n
                ! Reuse local defect contractions within a strip of this fixed spin configuration.
                if(mod(x1-1,rows)==0) then
                    retain_boundary=.false.
#ifndef PBC_DISABLE_STRIP_REUSE
                    retain_boundary=x1>1.and.spin%compact_sr.and.allocated(cache%coarse)
#endif
                    if(retain_boundary) then
                        call advance_energy_strip(cache,x1)
                    else
                    call start_trial_cache(cache,spin%s,pool)
                    cache%compact_sr=spin%compact_sr
                    ! Only a fixed energy measurement can reuse single-flip splits.
                    ! The unrotated 3x3 contraction also splits its final layer.
                    if(l>=2.and.base==3) then
                        allocate(cache%coarse(2:2*l-2))
                    else if(l>=3) then
                        allocate(cache%coarse(2:2*l-3))
                    endif
                    endif
                endif
				do x2=1,n
				
					if(mod(x1+x2,2)==0) then
						x11=x1+1
						if(x11>n) x11=1
						x22=x2+1
						if(x22>n) x22=1
						call Heis_energy_bound(spin,x1,x2,'x',ex,workspace,cache)
						call Heis_energy_bound(spin,x1,x22,'y',ey,workspace,cache)
						call Heis_energy_bound(spin,x11,x2,'x',ez,workspace,cache)
						call Heis_energy_bound(spin,x1,x2,'y',ew,workspace,cache)
						Ex1=Ex1+ex
						Ey1=Ey1+ey
						Ez1=Ez1+ez
						Ew1=Ew1+ew
						
                        ea=0.0d0
                        eb=0.0d0
                        ec=0.0d0
                        ed=0.0d0
						if(J222/=0.0d0) then
							call Heis_energy_bound(spin,x1,x2,'w',ea,workspace,cache)
							call Heis_energy_bound(spin,x1,x22,'z',eb,workspace,cache)
							call Heis_energy_bound(spin,x1,x22,'w',ec,workspace,cache)
						 
							x33=x22+1
							if(x33>n) x33=1
							call Heis_energy_bound(spin,x1,x33,'z',ed,workspace,cache)
						
							Ea1=Ea1+ea
							Eb1=Eb1+eb
							Ec1=Ec1+ec
							Ed1=Ed1+ed
						 
						endif
					
						!calculate energy of each bond
					 
						spin%spin_eg(x1,x2)%egx=ex
						spin%spin_eg(x1,x2)%egy=ew
						spin%spin_eg(x1,x2)%egz=J222*ea
						spin%spin_eg(x1,x2)%egw=J222*eb
					 
						spin%spin_eg(x1,x22)%egy=ey
						spin%spin_eg(x1,x22)%egz=J222*ec
						spin%spin_eg(x1,x22)%egw=J222*ed
					 
						spin%spin_eg(x11,x2)%egx=ez
					 
						!bond energy finished
					 
					 
					endif
				enddo
			end do
			spin%spin_energy_x=Ex1/(n**2/2)
#ifdef PBC_REUSE_STATS
            call show_reuse_counts('energy')
#endif
#ifdef PBC_SIDE_TRACE
            if(base==3.and.spin%compact_sr)write(*,*) 'SIDE18',cache%side_calls,cache%side_hits
#endif
			spin%spin_energy_y=Ey1/(n**2/2)
			spin%spin_energy_z=Ez1/(n**2/2)
			spin%spin_energy_w=Ew1/(n**2/2)
			spin%spin_energy=(spin%spin_energy_x+spin%spin_energy_y+spin%spin_energy_z&
			&+spin%spin_energy_w)/2+(J222*(Ea1+Eb1+Ec1+Ed1)/(n**2/2))/2
		 
			!spin%spin_energy_stat=1
		!endif 
		  
		call eigen_quant(spin)
		
	end subroutine
	 
     
     
	subroutine Heis_energy_bound(spin,i1,j1,ch,E,workspace,cache)
		implicit none
		type(spinconfig) :: spin
		integer,intent(in) :: i1,j1
		integer :: i2,j2
		character(len=1),intent(in) :: ch
		type(spinconfig) :: spin1
        type(spinconfig), optional, intent(inout) :: workspace
        type(trial_cache), optional, intent(inout) :: cache
        real(real64) :: flipped_weight
		double precision :: E,e1
        logical :: valid_ratio
    
		if(spin%spin_stat==0) then
			open(1111,file='err.dat')
			call spin%s%write(1111)
			close(1111)
			stop 'error at energy'
		endif
		  
		!   'x'	:   ij---i,j+1
		! 
		!   'y' :   ij
		!            |
		!           i+1,j
		!
		!   'w':    ij
		!             \
		!              i+1,j+1
		!
		!   'z':           ij
		!                 /
		!          i+1,j-1


		 
		if(ch=='x') then
			i2=i1
			j2=j1+1
			if(j2>n) j2=1
		elseif(ch=='y') then 
			i2=i1+1
			if(i2>n) i2=1
			j2=j1
		elseif(ch=='w') then
			i2=i1+1
			if(i2>n) i2=1
			j2=j1+1
			if(j2>n) j2=1
		elseif(ch=='z') then
			i2=i1+1
			if(i2>n) i2=1
			j2=j1-1
			if(j2<1) j2=n
		endif
		 
		E=0.0d0
		e1=2.0d0
	
		if(spin%s%ii([i1,j1])==spin%s%ii([i2,j2])) then
			E=1.0d0
		else
			E=-1.0d0
			 
			 
			if(spin%Tensor(2*l-1)%tn_stat==0) then
				call get_spin_weight(spin)
			endif
			 
            if(present(workspace)) then
                flipped_weight=bond_trial_weight(spin,workspace,i1,j1,i2,j2,cache)
            else
                call spin_flip_pair(spin,spin1,i1,j1,ch)
                flipped_weight=spin1%spin_weight
                call spin_destory(spin1)
            endif
            E=scaled_weight_ratio(flipped_weight,spin%spin_weight,0.5_real64,valid_ratio)
            if (.not.valid_ratio) then
                write(error_unit,'(a,2es24.15)') 'invalid local-energy weights: ', &
                    spin%spin_weight,flipped_weight
                error stop 'undefined local-energy ratio; check raw TRG contraction scale'
            endif
			E=E-0.25_real64
			 

		endif
		 	 
        if (spin%s%ii([i1,j1])==spin%s%ii([i2,j2])) E=E/4.0d0
	end subroutine
	 
    ! The workspace belongs to a single measurement of a fixed configuration.
    ! Only impurity lists change between bonds. Keeping the unrotated 3x3
    ! factors here also isolates them from rotated defect contractions.
    real(real64) function bond_trial_weight(spin,work,i1,j1,i2,j2,cache) result(weight)
        type(trial_cache), optional, intent(inout) :: cache
        type(spinconfig), intent(inout) :: spin,work
        integer, intent(in) :: i1,j1,i2,j2
        integer :: level,i,j
        if(work%spin_stat==0) then
            do level=1,2*l-1
                work%Tensor(level)%Tt=spin%Tensor(level)%Tt
                work%Tensor(level)%tn_stat=1
            enddo
            work%spin_stat=1
            if(base==3) then
                do j=1,3
                    do i=1,3
                        if(i==3.and.j==1) cycle  ! This corner is contracted unsplit.
                        associate(t => work%Tensor(2*l-1)%Tt(i,j))
                            if(t%node_stat==0) then
                                if(mod(i+j,2)==0) then
                                    call svdA(t)
                                else
                                    call svdB(t)
                                endif
                            endif
                        end associate
                    enddo
                enddo
            endif
        endif
        call set_pair_impurities(work%Tensor(1),i1,j1,-spin%s%ii([i1,j1]),i2,j2,-spin%s%ii([i2,j2]),cache)
        call spin_wf_with_imp(work,cache=cache)
        if(present(cache)) then
            cache%bits(i1,j1)=1-cache%bits(i1,j1)
            cache%bits(i2,j2)=1-cache%bits(i2,j2)
        endif
        weight=work%spin_weight
        do level=1,2*l-1
            deallocate(work%Tensor(level)%imp)
            work%Tensor(level)%num_imp=0
        enddo
    end function

	!end energy part 
	 
	 
	 
	!eigen quantities in Sz basis.
	 
	subroutine eigen_quant(spin)
		implicit none 
		type(spinconfig) :: spin 
		integer :: x1,x2,x3,x4,x11,x22,x33,x44
		integer :: i 
		 
		if(spin%spin_stat==0) then
			open(1111,file='err.dat')
			call spin%s%write(1111)
			close(1111)
			stop 'error at spin_cor'
		endif		
		 
		 
		!if(spin%eigen_quantity_stat==0) then

			spin%Sz_r0=0.0d0
			spin%Sz_rr=0.0d0
		 
			do i=1,n/2
			 
				do x1=1,n
					do x2=1,n
					 
						x11=x1+i
						if(x11>n) x11=x11-n
						x22=x2+i
						if(x22>n) x22=x22-n
					 
						spin%Sz_r0(i)=spin%Sz_r0(i)+dble(spin%s%ii([x1,x2])*spin%s%ii([x1,x22]))
						spin%Sz_rr(i)=spin%Sz_rr(i)+dble(spin%s%ii([x1,x2])*spin%s%ii([x11,x22]))
					 
					enddo
				enddo 
				spin%Sz_r0(i)=spin%Sz_r0(i)/(n*n)
				spin%Sz_rr(i)=spin%Sz_rr(i)/(n*n)
			enddo
			 
			 
			spin%Ez=0.0d0
			do x1=1,n
				do x2=1,n
					x11=x1+1
					if(x11>n) x11=1
					x22=x2+1
					if(x22>n) x22=1
					 
					spin%Ez=spin%Ez+spin%s%ii([x1,x2])*spin%s%ii([x1,x22])
					spin%Ez=spin%Ez+spin%s%ii([x1,x2])*spin%s%ii([x11,x2])
					spin%Ez=spin%Ez+spin%s%ii([x1,x2])*spin%s%ii([x11,x22])*j222
					spin%Ez=spin%Ez+spin%s%ii([x11,x2])*spin%s%ii([x1,x22])*j222
				enddo
			enddo
			spin%Ez=spin%Ez/(n*n)
		
			
		!endif
		 
	 
	end subroutine
	 
	!end eigen quantities  
endmodule
