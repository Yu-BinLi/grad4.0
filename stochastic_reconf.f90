module stochastic_reconf
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	use sampling
	use energy_compute
	use correlation_compute
	use grad_op_mc
	implicit none
	 
	 
	 
	!!!!datas for stochastic reconfiguration
	integer,parameter :: step_sr = 100
	integer,parameter :: no_sample = n_ind
	!no_sample = number of samples in each thread
	double precision :: E_ave
	type(spinconfig) :: spin_sr(no_sample)
	double precision :: err_sr = 1e-5
	double precision :: step_length = 0.1
	integer :: numproc = 1
	double precision ::  delta_diag = 1e-3
	type(spinconfig),allocatable :: spin_sr_enum(:)
	 


contains
	 
	 
	subroutine SR()
		!parallel version
		implicit none
		integer :: i, j, k
		type(Tensor) :: trial_sol(n, n)
		type(Tensor) :: spin_th
		double precision :: r
		 
		integer :: numproc, rank, ierr
		 
		do k = 1, n
			do j = 1, n
				call trial_sol(j, k)%allocate([2, D, D, D, D], 'real(kind=8)')
				call trial_sol(j, k)%setName(1, 'T'+j+'_'+k+'.phy')
				call trial_sol(j, k)%setName(2, 'T'+j+'_'+k+'.l')
				call trial_sol(j, k)%setName(3, 'T'+j+'_'+k+'.r')
				call trial_sol(j, k)%setName(4, 'T'+j+'_'+k+'.u')
				call trial_sol(j, k)%setName(5, 'T'+j+'_'+k+'.d')
			enddo
		enddo

		call mpi_init(ierr) 
		
		call mpi_comm_size(MPI_comm_world,numproc,ierr)
		call mpi_comm_rank(mpi_comm_world,rank,ierr)
		 
		r = out_and_set_seed()
		r = randomnumber()
		call set_seed(int(rank * r * 10))
		!do i=1,rank!*nt*3
		!	r=randomnumber()
		!enddo
		call set_output_cpu_info(0, numproc, ierr)
		 
		 
        
		do k = 1, step_sr
			 
			if(k == 1) then 
				call get_mc_series()
			else 
				call get_mc_series(spin_th)
			endif
			
			call conjugate_grad_multithread(trial_sol, numproc, rank) 
			 
			 
			 
			!if(mod(k, 4) == 0) then
			!	step_length = step_length / 2.0d0
			!endif
			 
			if(rank == 0) then
				do i = 1, n
					do j = 1, n
						Tin(j, i) = Tin(j, i) - step_length * trial_sol(j, i)
					enddo
				enddo
				open(123, file = 'Tensor_SR' + k +'.dat')
				do i = 1, n
					do j = 1, n
						call Tin(j, i)%write(123)
					enddo
				enddo
				close(123)
			endif
			call mpi_barrier(MPI_comm_world, ierr)
			do i = 1, n
				do j = 1, n
					call mpi_bcast_tensor(Tin(j, i), 0, ierr, mpi_comm_world)
				enddo
			enddo
			 


			spin_th = spin_sr(no_sample)%s
			
			do i = 1, no_sample
				call spin_destory(spin_sr(i))
			enddo
		enddo
		call mpi_finalize(ierr)
	end subroutine
	 
	 
	 
	subroutine get_mc_series(spin_in)
		!generate a mc series of samples, and calculate there E and log_grad
		implicit none
		integer :: i, j
		type(spinconfig) :: spin, spin1
		type(Tensor), optional :: spin_in
		 
		 
		!thermalize
		if(present(spin_in)) then
			 
			spin%s=spin_in
			spin%spin_stat=1
			call spin_init_tensor(spin)
			call get_spin_weight(spin)
			call get_channel(spin)
			 
		else
			call thermalize_sz0(spin)
		endif
		 
		do i = 1, no_sample
			do j = 1, n ** 2
				if(j == n ** 2) then
					call mc_step_sz0(spin,spin_sr(i))
					spin=spin_sr(i)
				else
					call mc_step_sz0(spin,spin1)
					spin=spin1
					call spin_destory(spin1)
				endif
			enddo
				
			call Heis_energy(spin_sr(i))
			call get_gradient(spin_sr(i))
		enddo
		 
		
	end subroutine
	 
	
	 
	subroutine conjugate_grad_multithread(trial_sol, numproc, rank)
		!should be called in a multithread environment
		implicit none 
		integer :: i, k, j
		type(Tensor) :: trial_sol(n, n)
		type(Tensor) :: res(n, n, no_sample), res_ave(n, n)
		type(Tensor) :: res_conj(n, n, no_sample), res_conj_ave(n, n)
		type(Tensor) :: OO_res_conj(n, n)
		double precision :: alpha, norm_res, norm_res_new, beta
		integer :: rr, ll, uu, dd
		type(Tensor) :: r_temp1(n, n), r_temp2(n, n) 
		type(Tensor) :: r_temp1_all(n, n), r_temp2_all(n, n) 
		integer :: r1_state(n, n), r2_state(n, n)
		double precision :: ip_res_OO
		double precision :: E_sample(no_sample), variance
		double precision,allocatable :: E_sample_all(:)
		integer :: nd
		double precision :: r_num(D, D, D, D)
		integer :: numproc, rank, ierr
		
		do i = 1, no_sample
			E_sample(i) = spin_sr(i)%spin_energy
		enddo
		
		 
		nd = no_sample * numproc
		allocate(E_sample_all(nd))
		call MPI_gather(E_sample, no_sample, MPI_DOUBLE, E_sample_all, no_sample, MPI_DOUBLE, 0, mpi_comm_world, ierr)
		E_ave = sum(E_sample_all) / nd
		 
		
		 
		if(rank == 0) then
			variance = 0.0d0
			do k = 1, nd
				variance = variance + (E_sample_all(k) - E_ave) ** 2.0d0
			enddo
			variance = dsqrt(variance / (nd * (nd - 1)))
			 
			open(11, file = 'SR_E.dat', access = 'append')
			write(11, *) E_ave, variance
			call flush(11)
			close(11)
		endif
		call mpi_barrier(mpi_comm_world, ierr)
		
		 
		call mpi_bcast(E_ave, 1, MPI_DOUBLE, 0, mpi_comm_world, ierr)
		
		 
		 
		!initialize res_ave, res_conj_ave, norm_res
		r_num = 0.0d0
		do k = 1, n
			do j = 1, n 
				 
				call r_temp1(j, k)%allocate([D, D, D, D], 'real(kind=8)')
				r_temp1(j, k) = r_num
				call r_temp1(j, k)%setName(1, 'nabla.l')
				call r_temp1(j, k)%setName(2, 'nabla.r')
				call r_temp1(j, k)%setName(3, 'nabla.u')
				call r_temp1(j, k)%setName(4, 'nabla.d')
				 
				call r_temp2(j, k)%allocate([D, D, D, D], 'real(kind=8)')
				r_temp2(j, k) = r_num
				call r_temp2(j, k)%setName(1, 'nabla.l')
				call r_temp2(j, k)%setName(2, 'nabla.r')
				call r_temp2(j, k)%setName(3, 'nabla.u')
				call r_temp2(j, k)%setName(4, 'nabla.d')
			enddo
		enddo
		
		do i = 1, no_sample
			do k = 1, n
				do j = 1, n
					 
					if(spin_sr(i)%s%ii([j, k]) == 1) then
						 
						r_temp1(j, k) = r_temp1(j, k) + spin_sr(i)%weight_gradient%Tt(j, k)%A *&
						& (spin_sr(i)%spin_energy - E_ave) / spin_sr(i)%spin_weight
						 
					else 
						 
						r_temp2(j, k) = r_temp2(j, k) + spin_sr(i)%weight_gradient%Tt(j, k)%A *&
						& (spin_sr(i)%spin_energy - E_ave) / spin_sr(i)%spin_weight
						 
					endif
				enddo
			enddo
		enddo	
		
		do k = 1, n
			do j = 1, n

				call MPI_Sum_Tensor(r_temp1(j, k), r_temp1_all(j, k), ierr, mpi_comm_world)
				call MPI_Sum_Tensor(r_temp2(j, k), r_temp2_all(j, k), ierr, mpi_comm_world)
				
			enddo
		enddo
		
		 
		do k = 1, n
			do j = 1, n
				 
				  
				call res_ave(j, k)%allocate([2, D, D, D, D], 'real(kind=8)')
				 
				do dd = 1, D
					do uu = 1, D
						do rr = 1, D
							do ll = 1, D
								call res_ave(j, k)%setValue([1, ll, rr, uu, dd], r_temp1_all(j, k)%di([ll, rr, uu, dd]))
								call res_ave(j, k)%setValue([2, ll, rr, uu, dd], r_temp2_all(j, k)%di([ll, rr, uu, dd]))
								
								
		
							enddo
						enddo
					enddo
				enddo
				call res_ave(j, k)%setName(1, 'T'+j+'_'+k+'.phy')
				call res_ave(j, k)%setName(2, 'T'+j+'_'+k+'.l')
				call res_ave(j, k)%setName(3, 'T'+j+'_'+k+'.r')
				call res_ave(j, k)%setName(4, 'T'+j+'_'+k+'.u')
				call res_ave(j, k)%setName(5, 'T'+j+'_'+k+'.d')
				res_ave(j, k) = res_ave(j, k) / nd
			enddo
		enddo
		 
		
		norm_res = 0.0d0
		do k = 1, n
			do j = 1, n
				norm_res = norm_res + res_ave(j, k)%dnorm2()
			enddo
		enddo
		!norm_res = dsqrt(norm_res)
		res_conj_ave = res_ave
		 
		 
		 
		do k = 1, n
			do j = 1, n
				call OO_res_conj(j, k)%allocate([2, D, D, D, D], 'real(kind=8)')
				 
				call OO_res_conj(j, k)%setName(1, 'T'+j+'_'+k+'.phy')
				call OO_res_conj(j, k)%setName(2, 'T'+j+'_'+k+'.l')
				call OO_res_conj(j, k)%setName(3, 'T'+j+'_'+k+'.r')
				call OO_res_conj(j, k)%setName(4, 'T'+j+'_'+k+'.u')
				call OO_res_conj(j, k)%setName(5, 'T'+j+'_'+k+'.d') 
			enddo
		enddo
		 
		 
		 
		!1st iteration
		call multiple_OO_multithread(res_conj_ave, OO_res_conj, numproc)
		ip_res_OO = 0.0d0 !inner product res_conj_ave^T * (<OO>-<O><O>) * res_conj_ave
		do k = 1, n 
			do j = 1, n 
				ip_res_OO = ip_res_OO + contract(res_conj_ave(j, k), &
				&['T'+j+'_'+k+'.phy', 'T'+j+'_'+k+'.l', 'T'+j+'_'+k+'.r', 'T' + j + '_' + k + '.u', &
				&'T' + j + '_' + k + '.d'], OO_res_conj(j, k), ['T' + j + '_' + k + '.phy', 'T' + j + '_' + k + '.l', &
				&'T' + j + '_' + k + '.r', 'T' + j + '_' + k + '.u', 'T' + j + '_' + k + '.d']) .di. ([1, 1])
			enddo
		enddo
		
		alpha = norm_res / ip_res_OO
		do k = 1, n
			do j = 1, n
				trial_sol(j, k) = alpha * res_conj_ave(j, k)
				res_ave(j, k) = res_ave(j, k) - alpha * OO_res_conj(j, k)
			enddo
		enddo
		!end 1st iteration
		
		do while(.TRUE.)
			 
			norm_res_new = 0.0d0
			do k = 1, n
				do j = 1, n
					norm_res_new = norm_res_new + res_ave(j, k)%dnorm2()
				enddo
			enddo
			!norm_res_new = dsqrt(norm_res_new)
			if(dsqrt(norm_res_new) < err_sr) then
				!exit condition
				exit
			endif
			 
			 
			beta = norm_res_new / norm_res
			
			do k = 1, n
				do j = 1, n
					res_conj_ave(j, k) = res_ave(j, k)  + beta * res_conj_ave(j, k)
				enddo
			enddo
			 
			norm_res = norm_res_new
			 
			if(rank == 0) then 
				open(21, file = "res_err.txt", access = 'append')
				write(21, *) dsqrt(norm_res)
				call flush(21)
				close(21)
			endif 
			 
			
			 
			call mpi_barrier(mpi_comm_world, ierr)
			call multiple_OO_multithread(res_conj_ave, OO_res_conj, numproc)
			 
			ip_res_OO = 0.0d0 !inner product res_conj_ave^T * (<OO>-<O><O>) * res_conj_ave
			do k = 1, n 
				do j = 1, n 
					ip_res_OO = ip_res_OO + contract(res_conj_ave(j, k), &
					&['T'+j+'_'+k+'.phy', 'T'+j+'_'+k+'.l', 'T'+j+'_'+k+'.r', 'T' + j + '_' + k + '.u', &
					&'T' + j + '_' + k + '.d'], OO_res_conj(j, k), ['T' + j + '_' + k + '.phy', 'T' + j + '_' + k + '.l', &
					&'T' + j + '_' + k + '.r', 'T' + j + '_' + k + '.u', 'T' + j + '_' + k + '.d']) .di. ([1, 1])
				enddo
			enddo
			 
			alpha = norm_res / ip_res_OO
			do k = 1, n
				do j = 1, n
					trial_sol(j, k) = trial_sol(j, k) + alpha * res_conj_ave(j, k)
					res_ave(j, k) = res_ave(j, k) - alpha * OO_res_conj(j, k)
				enddo
			enddo
			 
		enddo
		
		deallocate(E_sample_all)
		call mpi_barrier(mpi_comm_world, ierr)
		
	end subroutine
	 
	subroutine multiple_OO_multithread(v_in, v_out, numproc) 
		!should be called in a multithread environment
		!calculate v_out = (<OO> - <O><O>) * v_in 
		implicit none 
		type(Tensor) :: v_out(n, n)
		!each v_out(i, j) should be allocated outside
		type(Tensor) :: v_in(n, n)
		integer :: i, k, j
		double precision :: ip_sample(no_sample)
		double precision,allocatable :: ip_sample_all(:)
		double precision :: ip_ave
		integer :: rr, uu, dd, ll
		type(Tensor) :: v_temp1(n, n), v_temp2(n, n)
		type(Tensor) :: v_temp1_all(n, n), v_temp2_all(n, n)
		double precision :: v_num(D, D, D, D)
		integer :: nd 
		integer :: ierr, numproc
		
		
		
		 
		do i = 1, no_sample
			ip_sample(i) = inner_prod_sample(spin_sr(i), v_in)
		enddo
		
		nd = no_sample * numproc
		allocate(ip_sample_all(nd))
		call MPI_gather(ip_sample, no_sample, MPI_DOUBLE, ip_sample_all, no_sample, MPI_DOUBLE, 0, mpi_comm_world, ierr)
		
		
		ip_ave = sum(ip_sample_all) / nd
		call mpi_barrier(mpi_comm_world, ierr)
		call mpi_bcast(ip_ave, 1, MPI_DOUBLE, 0, mpi_comm_world, ierr)
		
		 
		 
		v_num = 0.0d0
		do k = 1, n
			do j = 1, n
				v_temp1(j, k) = v_num
				v_temp2(j, k) = v_num
			enddo
		enddo
		 
		
		do i = 1, no_sample
			do k = 1, n
				do j = 1, n
					 
					if(spin_sr(i)%s%ii([j, k]) == 1) then
						v_temp1(j, k) = v_temp1(j, k) + spin_sr(i)%weight_gradient%Tt(j, k)%A *&
						& (ip_sample(i) - ip_ave) / spin_sr(i)%spin_weight
					else
						v_temp2(j, k) = v_temp2(j, k) + spin_sr(i)%weight_gradient%Tt(j, k)%A *&
						& (ip_sample(i) - ip_ave) / spin_sr(i)%spin_weight
					endif
					
				enddo
			enddo
		enddo
		
		do k = 1, n
			do j = 1, n

				call MPI_Sum_Tensor(v_temp1(j, k), v_temp1_all(j, k), ierr, mpi_comm_world)
				call MPI_Sum_Tensor(v_temp2(j, k), v_temp2_all(j, k), ierr, mpi_comm_world)
				
			enddo
		enddo
		

		do k = 1, n
			do j = 1, n
				 
				do dd = 1, D
					do uu = 1, D
						do rr = 1, D
							do ll = 1, D
								 
								call v_out(j, k)%setValue([1, ll, rr, uu, dd], v_temp1_all(j, k)%di([ll, rr, uu, dd]))
								call v_out(j, k)%setValue([2, ll, rr, uu, dd], v_temp2_all(j, k)%di([ll, rr, uu, dd]))
								
							enddo
						enddo
					enddo
				enddo

				v_out(j, k) = v_out(j, k) / nd
				v_out(j, k) = v_out(j, k) + delta_diag * v_in(j, k)
			enddo
		enddo
		
		

		
		deallocate(ip_sample_all)
		call mpi_barrier(mpi_comm_world, ierr)
		
	end subroutine 
         
	 
	double precision function inner_prod_sample(spin_in, v_in) result(ip)
		!calculate the inner product of the log_grad of the spin and a given PEPS. 
		implicit none 
		type(spinconfig) :: spin_in 
		type(Tensor) :: v_in(n, n)
		integer :: i, j
		 
		ip = 0.0d0
		 
		do j = 1, n
			do i = 1, n
				if(spin_in%s%ii([i, j]) == 1) then
					 
					ip = ip + contract(spin_in%weight_gradient%Tt(i, j)%A, ['nabla.l', 'nabla.r', 'nabla.u', 'nabla.d'], &
					&v_in(i, j)%subTensor(v_in(i, j)%getName('phy'), 1), [v_in(i, j)%getName('l'), v_in(i, j)%getName('r'), &
					&v_in(i, j)%getName('u'), v_in(i, j)%getName('d')]) .di. ([1, 1])
				else
					ip = ip + contract(spin_in%weight_gradient%Tt(i, j)%A, ['nabla.l', 'nabla.r', 'nabla.u', 'nabla.d'], &
					&v_in(i, j)%subTensor(v_in(i, j)%getName('phy'), 2), [v_in(i, j)%getName('l'), v_in(i, j)%getName('r'), &
					&v_in(i, j)%getName('u'), v_in(i, j)%getName('d')]) .di. ([1, 1])
				endif
			enddo
		enddo
		 
		ip = ip / spin_in%spin_weight
	end function
      
	 

	 
	 
end module
