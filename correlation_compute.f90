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
	


	subroutine compute_correlation_read()
		implicit none
		character(len=30):: file_name
		integer :: file_id 
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		double precision :: variance_0r(n / 2), variance_rr(n / 2)
		integer :: dims(5)
		type(spinconfig) :: spin
		double precision, allocatable :: crr_1(:, :), c0r_1(:,:)
		double precision, allocatable :: crr_all_sample(:, :), c0r_all_sample(:,:)
		double precision :: crr(n / 2), c0r(n / 2)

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
		do i = 1, no_sample_read_en
			
			call s_temp%read(file_id)
			
			if(i == 1) then
				spin%s = s_temp
				spin%spin_stat = 1
				call spin_init_tensor(spin)
			else
				call spin_flip_to_target(spin,s_temp)
			endif
				
			call correlations(spin)
			
			c0r_1(i, :) = spin%S_r0
				
			crr_1(i, :) = spin%S_rr
			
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
		 
		call mpi_barrier(mpi_comm_world,ierr)
		call mpi_finalize(ierr)
	end subroutine
	 
	 

	 
	 
	 
	subroutine correlations(spin)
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
		spin%S_rr=0.0d0
		do i=2,n/2
				
			do x1=1,n
				do x2=1,n 
					spin%S_r0(i)=spin%S_r0(i)+spin_1pair_cor(spin,x1,x2,i,0)
					spin%S_rr(i)=spin%S_rr(i)+spin_1pair_cor(spin,x1,x2,i,i)
				enddo
			enddo
			spin%S_r0(i)=spin%S_r0(i)/(n*n) 
			spin%S_rr(i)=spin%S_rr(i)/(n*n) 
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
