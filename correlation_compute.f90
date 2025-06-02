module correlation_compute 
    use TData_module
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	use sampling
	use energy_compute
	implicit none
     
contains
 
	
	
	subroutine compute_cor_zz_read()
		implicit none
		character(len=30):: file_name
		integer :: file_id 
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		double precision :: variance_0r(n / 2), variance_rr(n / 2), variance_E
		integer :: dims(5)
		type(spinconfig) :: spin
		double precision, allocatable :: crr_1(:, :), c0r_1(:,:)
		double precision, allocatable :: crr_all_sample(:, :), c0r_all_sample(:,:)
		double precision :: crr(n / 2), c0r(n / 2)
		double precision, allocatable :: Ez_sample(:), ez1(:)
		double precision :: Ez0
		!double precision, allocatable :: drr(:, :), d0r(:,:)
		integer :: no_sample_read_en          ! No. samples in each file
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
		
		
		file_name='output_rank'+rank+'.txt' 
		
		
		
		file_id = 2 * rank * rank + 10
		open(file_id, file = file_name)
		!read(file_id,*) no_sample_read_en
		no_sample_read_en = 10
		
		!calculate all the energies from the files
		
		
		nd = no_sample_read_en * numproc
		
		allocate(c0r_1(no_sample_read_en, n / 2))
		allocate(crr_1(no_sample_read_en, n / 2))
		allocate(c0r_all_sample(nd, n / 2))
		allocate(crr_all_sample(nd, n / 2))
		 
		allocate(ez1(no_sample_read_en))
		allocate(Ez_sample(nd))
		 
		do i = 1, no_sample_read_en
			
			call s_temp%read(file_id)
			
			!if(i == 1) then
				spin%s = s_temp
				spin%spin_stat = 1
			!	call spin_init_tensor(spin)
			!else
			!	call spin_flip_to_target(spin,s_temp)
			!endif
				
			call eigen_quant(spin)
			
			c0r_1(i, :) = spin%Sz_r0
				
			crr_1(i, :) = spin%Sz_rr
			 
			ez1(i) = spin%Ez
			 
		enddo
		close(file_id)	
			

		do i = 1, n / 2	
			call MPI_GATHER(c0r_1(:, i), no_sample_read_en, MPI_DOUBLE, c0r_all_sample(:, i), no_sample_read_en, MPI_DOUBLE, 0, &
			&mpi_comm_world, ierr)
			call MPI_GATHER(crr_1(:, i), no_sample_read_en, MPI_DOUBLE, crr_all_sample(:, i), no_sample_read_en, MPI_DOUBLE, 0, &
			&mpi_comm_world, ierr)
		enddo
		
		
		if(rank==0) then
			!calculate the variance 
			variance_0r = 0.0d0
			variance_rr = 0.0d0
			do i = 1, n / 2
				c0r(i) = sum(c0r_all_sample(:, i)) / nd
				crr(i) = sum(crr_all_sample(:, i)) / nd
				do k = 1, nd
					variance_0r(i) = variance_0r(i) + (c0r_all_sample(k, i) - c0r(i)) ** 2.0d0
					variance_rr(i) = variance_rr(i) + (c0r_all_sample(k, i) - crr(i)) ** 2.0d0
				enddo
				variance_0r(i) = dsqrt(variance_0r(i) / (nd * (nd - 1)))
				variance_rr(i) = dsqrt(variance_rr(i) / (nd * (nd - 1)))
			enddo
			
			open(333, file = "cor.txt")
			do i = 1, n / 2
				write(333, *) c0r(i), variance_0r(i)
			enddo
			do i = 1, n / 2
				write(333, *) crr(i), variance_rr(i)
			enddo
			close(333)
		endif
		 
		 
		call MPI_GATHER(ez1,no_sample_read_en,MPI_DOUBLE,Ez_sample,no_sample_read_en,MPI_DOUBLE,0,mpi_comm_world,ierr)
		Ez0 = sum(Ez_sample) / nd
		!calculate the variance of energy
		variance_E=0.0d0
		do k=1,nd
			variance_E=variance_E+(Ez_sample(k)-Ez0)**2.0d0
		enddo
		variance_E=dsqrt(variance_E/(nd*(nd-1)))
		
			
		if(rank==0) then
			open(3,file='Energy_z.txt',access='append')
			write(3,*) Ez0, variance_E
			close(3)
			 
		endif
		 
		call mpi_barrier(mpi_comm_world,ierr)
		call mpi_finalize(ierr)
	end subroutine
	


	subroutine compute_correlation_read(dir_flag)
		implicit none
		character(len=30):: file_name
		integer :: file_id 
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		integer :: dims(5)
		type(spinconfig) :: spin
		double precision, allocatable :: crr_1(:, :), cr0_1(:,:)
		double precision, allocatable :: crr_all_sample(:, :), cr0_all_sample(:,:)
		double precision :: crr(n / 2 - 1), cr0(n / 2 - 1)
		double precision :: variance_r0(n / 2 - 1), variance_rr(n / 2 - 1)
		!double precision, allocatable :: drr(:, :), d0r(:,:)
		integer :: no_sample_read_en          ! No. samples in each file
		integer :: summ
		integer :: numproc,ierr,rank,err
		type(spinconfig) :: spin_st
		type(Tensor) :: s_temp
		character(len = *) :: dir_flag
		
		
		
		call mpi_init(ierr) 
		call mpi_comm_size(MPI_comm_world,numproc,ierr)
		call mpi_comm_rank(mpi_comm_world,rank,ierr)
		
		
		file_name='output_rank'+rank+'.txt' 
		
		
		
		file_id = 2 * rank * rank + 10
		open(file_id, file = file_name)
		!read(file_id,*) no_sample_read_en
		no_sample_read_en = 10
		
		!calculate all the energies from the files
		
		
		nd = no_sample_read_en * numproc
		if(dir_flag == 'r0') then
			allocate(cr0_1(no_sample_read_en, n / 2 - 1))
			allocate(cr0_all_sample(nd, n / 2 - 1))
		elseif(dir_flag == 'rr') then
			allocate(crr_1(no_sample_read_en, n / 2 - 1))
			allocate(crr_all_sample(nd, n / 2 - 1))
		elseif(dir_flag == 'all') then
			allocate(cr0_1(no_sample_read_en, n / 2 - 1))
			allocate(cr0_all_sample(nd, n / 2 - 1))
			allocate(crr_1(no_sample_read_en, n / 2 - 1))
			allocate(crr_all_sample(nd, n / 2 - 1))
		else
			stop 'err_at_corr_read'
		endif
		 
		 
		do i = 1, no_sample_read_en
			
			call s_temp%read(file_id)
			
			if(i == 1) then
				spin%s = s_temp
				spin%spin_stat = 1
				call spin_init_tensor(spin)
			else
				call spin_flip_to_target(spin,s_temp)
			endif
			 
			 
			open(8 * rank ** 3 + 1000000, file = 'out_cor' + rank + '.txt', access = 'append')
			 
			if(dir_flag == 'r0') then

				call correlation_r0(spin)
				cr0_1(i, :) = spin%S_r0(2 : (n / 2))
				write(8 * rank ** 3 + 1000000, *) spin%S_r0(2: (n / 2))

			elseif(dir_flag == 'rr') then

				call correlation_rr(spin)
				crr_1(i, :) = spin%S_rr(2 : (n / 2))
				write(8 * rank ** 3 + 1000000, *) spin%S_rr(2: (n / 2))

			elseif(dir_flag == 'all') then

				call correlation_r0(spin)
				cr0_1(i, :) = spin%S_r0(2 : (n / 2))
				call correlation_rr(spin)
				crr_1(i, :) = spin%S_rr(2 : (n / 2))
				write(8 * rank ** 3 + 1000000, *) spin%S_r0(2: (n / 2))
				write(8 * rank ** 3 + 1000000, *) spin%S_rr(2: (n / 2))

			endif
			
			call flush(8 * rank ** 3 + 1000000)
			close(8 * rank ** 3 + 1000000)
			 
			
		enddo
		close(file_id)	
			
			
		if(dir_flag == 'r0') then
			 
			do i = 1, n / 2	- 1
				call MPI_GATHER(cr0_1(:, i), no_sample_read_en, MPI_DOUBLE, cr0_all_sample(:, i), no_sample_read_en, &
				&MPI_DOUBLE, 0, mpi_comm_world, ierr)
			enddo
			 
		elseif(dir_flag == 'rr') then
			 
			do i = 1, n / 2	- 1
				call MPI_GATHER(crr_1(:, i), no_sample_read_en, MPI_DOUBLE, crr_all_sample(:, i), no_sample_read_en, &
				&MPI_DOUBLE, 0, mpi_comm_world, ierr)
			enddo
			 
		elseif(dir_flag == 'all') then
			
			do i = 1, n / 2	- 1
				call MPI_GATHER(cr0_1(:, i), no_sample_read_en, MPI_DOUBLE, cr0_all_sample(:, i), no_sample_read_en, &
				&MPI_DOUBLE, 0, mpi_comm_world, ierr)
				call MPI_GATHER(crr_1(:, i), no_sample_read_en, MPI_DOUBLE, crr_all_sample(:, i), no_sample_read_en, &
				&MPI_DOUBLE, 0, mpi_comm_world, ierr)
			enddo
			
		endif

		
		
		
		if(rank==0) then
			!calculate the variance 
			 
			open(333, file = "cor.txt")
			 
			if(dir_flag == 'r0') then
				 
				 
			 	variance_r0 = 0.0d0
				do i = 1, n / 2 - 1
					cr0(i) = sum(cr0_all_sample(:, i)) / nd
					do k = 1, nd
						variance_r0(i) = variance_r0(i) + (cr0_all_sample(k, i) - cr0(i)) ** 2.0d0
					enddo
					variance_r0(i) = dsqrt(variance_r0(i) / (nd * (nd - 1)))
				enddo
				
				do i = 1, n / 2 - 1
					write(333, *) cr0(i), variance_r0(i)
				enddo
				 
				 
			elseif(dir_flag == 'rr') then
			
				 
				variance_rr = 0.0d0
				do i = 1, n / 2 - 1
					crr(i) = sum(crr_all_sample(:, i)) / nd
					do k = 1, nd
						variance_rr(i) = variance_rr(i) + (crr_all_sample(k, i) - crr(i)) ** 2.0d0
					enddo
					variance_rr(i) = dsqrt(variance_rr(i) / (nd * (nd - 1)))
				enddo
				 
				do i = 1, n / 2 - 1
					write(333, *) crr(i), variance_rr(i)
				enddo
					
				 
			elseif(dir_flag == 'all') then
				 
				 
				variance_r0 = 0.0d0
				variance_rr = 0.0d0
				do i = 1, n / 2 - 1
					cr0(i) = sum(cr0_all_sample(:, i)) / nd
					crr(i) = sum(crr_all_sample(:, i)) / nd
					do k = 1, nd
						variance_r0(i) = variance_r0(i) + (cr0_all_sample(k, i) - cr0(i)) ** 2.0d0
						variance_rr(i) = variance_rr(i) + (crr_all_sample(k, i) - crr(i)) ** 2.0d0
					enddo
					variance_r0(i) = dsqrt(variance_r0(i) / (nd * (nd - 1)))
					variance_rr(i) = dsqrt(variance_rr(i) / (nd * (nd - 1)))
				enddo
				 
				do i = 1, n / 2 - 1
					write(333, *) cr0(i), variance_r0(i)
				enddo
				do i = 1, n / 2 - 1
					write(333, *) crr(i), variance_rr(i)
				enddo
				 
				 
			endif
			
			close(333)
		endif
		 
		call mpi_barrier(mpi_comm_world,ierr)
		call mpi_finalize(ierr)
	end subroutine
	 
	subroutine compute_correlation_read_init(dir_flag)
		!use the last sample as initial sample to get a new MC sequence.
		implicit none
		character(len=30):: file_name
		integer :: file_id 
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		integer :: dims(5)
		double precision, allocatable :: c1(:, :)
		double precision, allocatable :: c_all_sample(:, :)
		double precision :: cr0(n / 2 - 1), crr(n / 2 - 1)
		double precision :: var_r0(n / 2 - 1), var_rr(n / 2 - 1)

		integer :: no_sample_read_en          ! No. samples in each file
		integer :: summ
		integer :: numproc,ierr,rank,err
		type(spinconfig) :: spin_st, spin
		type(Tensor) :: s_temp
		character(len = *) :: dir_flag
		
		!if(Tin_stat==0) then 
		!    call Tin_init() 
		!endif
		
		
		call mpi_init(ierr) 
		call mpi_comm_size(MPI_comm_world,numproc,ierr)
		call mpi_comm_rank(mpi_comm_world,rank,ierr)
		
		
		file_name='output_rank'+rank+'.txt' 
		
		
		
		file_id = 2 * rank * rank + 10
		open(file_id,file=file_name)
		read(file_id,*) no_sample_read_en
		
	
		!use the samples read from the files as initial
		
		
		do i=1,no_sample_read_en
			call spin%s%read(file_id)
		enddo
		close(file_id)
		 
		r=out_and_set_seed()
		do i = 1, rank * n_ind * 3
			r=randomnumber()
		enddo
				
		call mpi_barrier(mpi_comm_world,ierr) 
		
		call set_output_cpu_info(0,numproc,ierr)
		 
		nd = n_ind * numproc
		 
		 
		 
		if((dir_flag == 'r0') .or. (dir_flag == 'rr')) then
			allocate(c1(n_ind, (n / 2 - 1)))
			allocate(c_all_sample(nd,  (n / 2 - 1)))
		elseif(dir_flag == 'all') then
			allocate(c1(n_ind, (n - 2)))
			allocate(c_all_sample(nd, (n - 2)))
		else
			stop 'err_at_corr_compute'
		endif

			 
		c1=0.0d0
		c_all_sample=0.0d0
		 
		 
		call sampling_correlation_sz0(rank, c1, spin, dir_flag)
		call mpi_barrier(mpi_comm_world,ierr)
		 
		 
		if((dir_flag == 'r0') .or. (dir_flag == 'rr')) then
			do i = 1, n / 2	- 1
				call MPI_GATHER(c1(:, i), n_ind, MPI_DOUBLE, c_all_sample(:, i), n_ind, MPI_DOUBLE, 0, mpi_comm_world, ierr)
			enddo
		elseif(dir_flag == 'all') then
			do i = 1, n - 2	
				call MPI_GATHER(c1(:, i), n_ind, MPI_DOUBLE, c_all_sample(:, i), n_ind, MPI_DOUBLE, 0, mpi_comm_world, ierr)
			enddo
		endif
		 
		if(rank == 0) then 
			!calculate the average and variance 
			 
			open(333, file = "cor.txt")
			 
			if(dir_flag == 'r0') then

				var_r0 = 0.0d0

				do i = 1, n / 2	- 1
					cr0(i) = sum(c_all_sample(:, i)) / nd
					
					do k = 1, nd
						var_r0(i) = var_r0(i) + (c_all_sample(k, i) - cr0(i)) ** 2.0d0
					enddo
					var_r0(i) = dsqrt(var_r0(i) / (nd * (nd - 1)))
				enddo
				
				do i = 1, n / 2 - 1
					write(333, *) cr0(i), var_r0(i)
				enddo
				 
			elseif(dir_flag == 'rr') then
				
				
				do i = 1, n / 2	- 1
					crr(i) = sum(c_all_sample(:, i)) / nd
					
					do k = 1, nd
						var_rr(i) = var_rr(i) + (c_all_sample(k, i) - cr0(i)) ** 2.0d0
					enddo
					var_rr(i) = dsqrt(var_rr(i) / (nd * (nd - 1)))
				enddo
				 
				do i = 1, n / 2 - 1
					write(333, *) crr(i), var_rr(i)
				enddo
				
				 
			elseif(dir_flag == 'all') then
				
				var_r0 = 0.0d0
				var_rr = 0.0d0
				
				do i = 1, n / 2	- 1
					cr0(i) = sum(c_all_sample(:, i)) / nd
					
					do k = 1, nd
						var_r0(i) = var_r0(i) + (c_all_sample(k, i) - cr0(i)) ** 2.0d0
					enddo
					var_r0(i) = dsqrt(var_r0(i) / (nd * (nd - 1)))
					
				enddo
				
				do i = 1, n / 2	- 1
					crr(i) = sum(c_all_sample(:, i - 1 + n / 2)) / nd
					
					do k = 1, nd
						var_rr(i) = var_rr(i) + (c_all_sample(k, i - 1 + n / 2) - cr0(i)) ** 2.0d0
					enddo
					var_rr(i) = dsqrt(var_rr(i) / (nd * (nd - 1)))
				enddo
				
				do i = 1, n / 2 - 1
					write(333, *) cr0(i), var_r0(i)
				enddo
				do i = 1, n / 2 - 1
					write(333, *) crr(i), var_rr(i)
				enddo
				 
				 
			endif
			 
			
			
			close(333)
		endif

		
		
		deallocate(c_all_sample)
		deallocate(c1)
		
		
		call mpi_barrier(mpi_comm_world,ierr)

		call mpi_finalize(ierr)
		
	end subroutine
	 
	 
	subroutine compute_correlation(dir_flag)
			 
        !compute correlation of S(0,0).S(0,r) by sampling
		implicit none
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
        integer :: dims(5)
		double precision, allocatable :: c1(:, :)
		double precision, allocatable :: c_all_sample(:, :)
		double precision :: cr0(n / 2 - 1), crr(n / 2 - 1)
		double precision :: var_r0(n / 2 - 1), var_rr(n / 2 - 1)
        integer :: summ
		integer :: numproc,ierr,rank
		type(spinconfig) ::spin
		character(len = *) :: dir_flag
		 
        !if(Tin_stat==0) then 
		!    call Tin_init() 
        !endif
        
		
        !r=out_and_set_seed()
		
		call mpi_init(ierr) 	
		call mpi_comm_size(MPI_comm_world,numproc,ierr)
		call mpi_comm_rank(mpi_comm_world,rank,ierr)
        
		do i=1,rank
			r=randomnumber()
		enddo
		!call set_seed(int(100*r))
		 
		
		 
		call mpi_barrier(mpi_comm_world,ierr)
		 
		call set_output_cpu_info(0,numproc,ierr)
		 
		 
		nd=n_ind*numproc
		
		 
		if((dir_flag == 'r0') .or. (dir_flag == 'rr')) then
			allocate(c1(n_ind, (n / 2 - 1)))
			allocate(c_all_sample(nd,  (n / 2 - 1)))
		elseif(dir_flag == 'all') then
			allocate(c1(n_ind, (n - 2)))
			allocate(c_all_sample(nd, (n - 2)))
		else
			stop 'err_at_corr_compute'
		endif
		
			
		c1=0.0d0
		c_all_sample=0.0d0
		 
		 
		call sampling_correlation_sz0(rank, c1, dir_flag = dir_flag)
		call mpi_barrier(mpi_comm_world,ierr)
		 
		 
		if((dir_flag == 'r0') .or. (dir_flag == 'rr')) then
			do i = 1, n / 2	- 1
				call MPI_GATHER(c1(:, i), n_ind, MPI_DOUBLE, c_all_sample(:, i), n_ind, MPI_DOUBLE, 0, mpi_comm_world, ierr)
			enddo
		elseif(dir_flag == 'all') then
			do i = 1, n - 2	
				call MPI_GATHER(c1(:, i), n_ind, MPI_DOUBLE, c_all_sample(:, i), n_ind, MPI_DOUBLE, 0, mpi_comm_world, ierr)
			enddo
		endif
		 
		if(rank == 0) then 
			!calculate the average and variance 
			 
			open(333, file = "cor.txt")
			 
			if(dir_flag == 'r0') then

				var_r0 = 0.0d0

				do i = 1, n / 2	- 1
					cr0(i) = sum(c_all_sample(:, i)) / nd
					
					do k = 1, nd
						var_r0(i) = var_r0(i) + (c_all_sample(k, i) - cr0(i)) ** 2.0d0
					enddo
					var_r0(i) = dsqrt(var_r0(i) / (nd * (nd - 1)))
				enddo
				
				do i = 1, n / 2 - 1
					write(333, *) cr0(i), var_r0(i)
				enddo
				 
			elseif(dir_flag == 'rr') then
				
				
				do i = 1, n / 2	- 1
					crr(i) = sum(c_all_sample(:, i)) / nd
					
					do k = 1, nd
						var_rr(i) = var_rr(i) + (c_all_sample(k, i) - cr0(i)) ** 2.0d0
					enddo
					var_rr(i) = dsqrt(var_rr(i) / (nd * (nd - 1)))
				enddo
				 
				do i = 1, n / 2 - 1
					write(333, *) crr(i), var_rr(i)
				enddo
				
				 
			elseif(dir_flag == 'all') then
				
				var_r0 = 0.0d0
				var_rr = 0.0d0
				
				do i = 1, n / 2	- 1
					cr0(i) = sum(c_all_sample(:, i)) / nd
					
					do k = 1, nd
						var_r0(i) = var_r0(i) + (c_all_sample(k, i) - cr0(i)) ** 2.0d0
					enddo
					var_r0(i) = dsqrt(var_r0(i) / (nd * (nd - 1)))
					
				enddo
				
				do i = 1, n / 2	- 1
					crr(i) = sum(c_all_sample(:, i - 1 + n / 2)) / nd
					
					do k = 1, nd
						var_rr(i) = var_rr(i) + (c_all_sample(k, i - 1 + n / 2) - cr0(i)) ** 2.0d0
					enddo
					var_rr(i) = dsqrt(var_rr(i) / (nd * (nd - 1)))
				enddo
				
				do i = 1, n / 2 - 1
					write(333, *) cr0(i), var_r0(i)
				enddo
				do i = 1, n / 2 - 1
					write(333, *) crr(i), var_rr(i)
				enddo
				 
				 
			endif
			 
			
			
			close(333)
		endif

		
		
		deallocate(c_all_sample)
		deallocate(c1)
		
		
		call mpi_barrier(mpi_comm_world,ierr)

		call mpi_finalize(ierr)

	end subroutine
	 
	subroutine sampling_correlation_sz0(rank, c0, spin_in, dir_flag)
        !MC sampling to get the correlation 
		!dir_flag=‘r0’: correlation in r0 direction saved in c0
		!dir_flag=‘rr’: correlation in rr direction saved in c0
		!dir_flag=‘all’: correlation in r0 direction then rr direction saved in c0
		implicit none
		type(spinconfig) :: spin, spin1
		type(spinconfig),optional :: spin_in
		integer :: file_id
		integer :: i,i0,rank,j,k,l
		double precision, allocatable :: c0(:,:)
		double precision :: r
		integer ::x
		character(len=*) :: dir_flag
		 
		 
		file_id=2*rank*rank
		open(file_id,file='cor_0r_output_rank'+rank+'.txt')
        write(file_id,*) n_ind
         
		 
		if(.not.(allocated(c0))) then
			if((dir_flag == 'r0') .or. (dir_flag == 'rr')) then
				allocate(c0(n_ind, (n / 2 - 1)))
			elseif(dir_flag == 'all') then
				allocate(c0(n_ind, (n - 2)))
			else
				stop 'err_at_sample_corr'
			endif
		endif
		 
		 
		c0 = 0.0d0
		 
		!thermalize
		if(present(spin_in)) then
			spin=spin_in
			spin%spin_stat = 1
		else
			call thermalize_sz0(spin)
		endif
		 
		 
		do i0=1,n_ind
			
			 
            do i=1,n**2
				call mc_step_sz0(spin,spin1)
				spin=spin1
				call spin_destory(spin1)
			enddo
			 
			 
			 
			open(8 * rank ** 3 + 1000000, file = 'out_cor' + rank + '.txt', access = 'append')
			 
			if(dir_flag == 'r0') then
				 
				call correlation_r0(spin)
				c0(i0, :) = spin%S_r0(2: (n / 2))
				write(8 * rank ** 3 + 1000000, *) spin%S_r0(2: (n / 2))
				  
			elseif(dir_flag == 'rr') then
				 
				call correlation_rr(spin)
				c0(i0, :) = spin%S_rr(2: (n / 2))
				write(8 * rank ** 3 + 1000000, *) spin%S_rr(2: (n / 2))
				  
			elseif(dir_flag == 'all') then
				 
				call correlation_r0(spin)
				call correlation_rr(spin)
				c0(i0, 1: (n / 2 - 1)) = spin%S_r0(2: (n / 2))
				c0(i0, (n / 2): (n - 2)) = spin%S_rr(2: (n / 2)) 
				write(8 * rank ** 3 + 1000000, *) spin%S_r0(2: (n / 2))
				write(8 * rank ** 3 + 1000000, *) spin%S_rr(2: (n / 2))
				 
			endif
			
			call flush(8 * rank ** 3 + 1000000)
			close(8 * rank ** 3 + 1000000)
			 
			
			call spin%s%write(file_id)
			 
			call flush(file_id)
			  
            
			
		enddo
        
		close(file_id)
         
    end subroutine

	subroutine correlation_rr(spin)
		!calculate spin and dimer correlations of spin 
		implicit none 
		type(spinconfig) :: spin
		integer :: i
		double precision :: ex
		integer :: x1,x2,x11,x22,x33
		 
		if(spin%spin_stat==0) then
			open(1111,file='err.dat')
			call spin%s%write(1111)
			close(1111)
			stop 'error at spin_cor'
		endif
		 

		spin%S_rr=0.0d0
		do i=2,n/2
				
			do x1=1,n
				do x2=1,n 

					spin%S_rr(i)=spin%S_rr(i)+spin_1pair_cor(spin,x1,x2,i,i)
				enddo
			enddo

			spin%S_rr(i)=spin%S_rr(i)/(n*n) 
		enddo
		
		
	end subroutine
	 
	 
	subroutine correlation_r0(spin)
		!calculate spin and dimer correlations of spin 
		implicit none 
		type(spinconfig) :: spin
		integer :: i
		double precision :: ex
		integer :: x1,x2,x11,x22,x33
		 
		if(spin%spin_stat==0) then
			open(1111,file='err.dat')
			call spin%s%write(1111)
			close(1111)
			stop 'error at spin_cor'
		endif
		 
			 
		spin%S_r0=0.0d0
		
		do i=2,n/2
				
			do x1=1,n
				do x2=1,n 
					spin%S_r0(i)=spin%S_r0(i)+spin_1pair_cor(spin,x1,x2,i,0)
					
				enddo
			enddo
			spin%S_r0(i)=spin%S_r0(i)/(n*n) 
			
		enddo
		
		
			
		
		!do x1=1,n
		!	do x2=1,n 
		!		call Heis_energy_bound(spin,x1,x2,'x',ex)
		!		spin%spin_eg(x1,x2)%egx=ex
		!	enddo
		!enddo 
	
			
		
		!spin%Dx_r0=0.0d0
		!spin%Dx_rr=0.0d0
		!spin%Dzx_r0=0.0d0
		!spin%Dzx_rr=0.0d0
			
		!do i=1,n/2
		!	do x1=1,n
		!		do x2=1,n 
							
		!			x11=x1+i
		!			if(x11>n) x11=x11-n
		!			x22=x2+i
		!			if(x22>n) x22=x22-n
							
		!			spin%Dx_r0(i)=spin%Dx_r0(i)+spin%spin_eg(x1,x2)%egx*spin%spin_eg(x1,x22)%egx
		!			spin%Dx_rr(i)=spin%Dx_rr(i)+spin%spin_eg(x1,x2)%egx*spin%spin_eg(x11,x22)%egx
							
							
		!			x33=x1+1
		!			if(x33>n) x33=1
		!			spin%Dzx_r0(i)=spin%Dzx_r0(i)+spin%s%ii([x1,x2])*spin%s%ii([x33,x2])*spin%spin_eg(x1,x22)%egx
		!			spin%Dzx_rr(i)=spin%Dzx_rr(i)+spin%s%ii([x1,x2])*spin%s%ii([x33,x2])*spin%spin_eg(x11,x22)%egx
							
		!		enddo
		!	enddo  
		!enddo
				
		
		 
		 
	end subroutine
	


	double precision function spin_1pair_cor(spin,ii,jj,ri,rj)
		 
		!correlation between S(ii,jj) & S(ii+ri,jj+rj)
		implicit none   
		integer :: ii,jj,ri,rj
		type(spinconfig) :: spin
		integer :: i1,j1,i2,j2
		type(spinconfig) :: spin1
		double precision :: CC,cor
		 

		if(spin%spin_stat==0) then
			open(1111,file='err.dat')
			call spin%s%write(1111)
			close(1111)
			stop 'error at spin_cor'
		endif


		i1=ii
		j1=jj
		i2=i1+ri
		if(i2 > n) i2 = i2 - n
		j2=j1+rj  
		if(j2 > n) j2 = j2 - n
 
		CC=0.0d0
		cor=2.0d0

		if(spin%s%ii([i1,j1])==spin%s%ii([i2,j2])) then
			CC=1.0d0
		else
			CC=-1.0d0
				
			if(spin%Tensor(2*l-1)%tn_stat==0) then
				call get_spin_weight(spin)
			endif
		 
		 
			call spin_flip_pair(spin,spin1,i1,j1,i22=i2,j22=j2)

			!call get_spin_weight(spin1)
			CC=CC+cor*spin1%spin_weight/spin%spin_weight
		 
			call spin_destory(spin1)
			 
		endif
		 
		spin_1pair_cor=CC
		 
		
	end function


end module
