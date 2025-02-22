module grad_op_mc
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	use sampling
	use energy_compute
	implicit none
	 
	integer,parameter :: step=10
	type(Tensor) :: spin_end  !the last sample of each step of grad, as the	thermalize of next step
	double precision :: step_length_grad = 0.002d0
contains
	
	subroutine gradient_opti_read()
		implicit none
		character(len=30) :: file_name
		integer :: file_id 
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		double precision :: E,w1,e1t,w1t,variance
		integer :: dims(5)
		type(eg_site) :: en_t(n,n),en_t1(n,n)
		type(Tensor) :: gradient(n,n), delta(n,n), cor_delta_en(n,n)
		type(Tensor) :: delta_t(n,n),cor_t(n,n)
		double precision,allocatable :: E_sample(:)
		type(spinconfig),allocatable :: spin_sample(:)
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
			
			
		file_name = 'output_rank'+rank+'.txt'
		
		 	 
		file_id = 2 * rank * rank + 10
		open(file_id, file = file_name)
		!read(file_id, *) no_sample		 
		no_sample = 70
		



		do i=1,no_sample
			call spin_end%read(file_id)
		enddo
		close(file_id)
		r=out_and_set_seed()
		do i=1,rank*no_sample*3
			r=randomnumber()
		enddo
		
		call mpi_barrier(mpi_comm_world,ierr) 
			
		call set_output_cpu_info(0,numproc,ierr)
			
		nd = n_ind * numproc
			
		do i=1,step
			

		
			if(i<=15) then 
				d1 = step_length_grad 
			else 
				d1 = max(step_length_grad * (0.93**(i-15)), 0.0001)
			endif

			
				
			allocate(E_sample(nd))
			allocate(e1(n_ind))
			e1=0.0d0

			call sampling_grad_sz0(step=i,rank=rank,e1=e1,delta=delta,cor_delta_en=cor_delta_en,en_t=en_t, &
			&spin_in = spin_end)
			

				
			call mpi_barrier(mpi_comm_world,ierr)
			call MPI_gather(e1,n_ind,MPI_DOUBLE,E_sample,n_ind,MPI_DOUBLE,0,mpi_comm_world,ierr)
				

			
				
				
			do k=1,n
				do l=1,n
					
					call MPI_Sum_Tensor(cor_delta_en(l, k),cor_t(l, k),ierr,mpi_comm_world)
					call MPI_Sum_Tensor(delta(l, k),delta_t(l, k),ierr,mpi_comm_world)
						
						
					call MPI_sum_eg(en_t(l, k),en_t1(l, k),ierr)
					
					
					en_t1(l, k)%egx=en_t1(l, k)%egx/nd
					en_t1(l, k)%egy=en_t1(l, k)%egy/nd
					en_t1(l, k)%egz=en_t1(l, k)%egz/nd
					en_t1(l, k)%egw=en_t1(l, k)%egw/nd
						
				enddo
			enddo

			
			if(rank == 0) then
				!mission in rank 0: calculate the energy gradient, update and ou put the tensors
			
				E=sum(E_sample)/(nd)
				
				!calculate the variance of energy
				variance=0.0d0
				do k=1,n_ind*numproc
					variance=variance+(E_sample(k)-E)**2.0d0
				enddo
				variance=dsqrt(variance/(nd*(nd-1)))
				
				
				do k=1,n
					do l=1,n
						gradient(l, k)=(cor_t(l, k)/nd-(delta_t(l, k)/nd)*E)*2
						
					enddo
				enddo
					
					
					
				open(3,file='gradE.txt',access='append')
				write(3,*) i,E
				close(3)
					
				open(44,file='var.txt',access='append')
				write(44,*) i,variance
				close(44)
					
					
				!out bond energy 
				open(444,file='bond_energy.txt',access='append')
				do k=1,n
					do l=1,n
						write(444,*) 1,en_t1(k,l)%egx
						write(444,*) 2,en_t1(k,l)%egy
						write(444,*) 3,en_t1(k,l)%egz
						write(444,*) 4,en_t1(k,l)%egw
					enddo
				enddo
				close(444)
				!!!!!!
					
					
				open(1,file='tensor'+i+'.dat')
				open(2,file='gradient.dat')
				do k=1,n
					do j=1,n
						do i0=1,2
							do i1=1,D
								do i2=1,D
									do i3=1,D
										do i4=1,D
												
											r=randomnumber()
												
											if(gradient(j,k)%di([i0,i1,i2,i3,i4])>0.0d0) then
												sgn=1
											else if(gradient(j,k)%di([i0,i1,i2,i3,i4])<0.0d0) then
												sgn=-1
											else
												sgn=0
											endif
											
											t1=Tin(j,k)%di([i0,i1,i2,i3,i4])-d1*r*sgn
											
											call Tin(j,k)%setValue([i0,i1,i2,i3,i4],t1)
											
										enddo
									enddo
								enddo
							enddo
						enddo
						call Tin(j, k)%write(1)
						call gradient(j, k)%write(2)
						call gradient(j, k)%deallocate()
					enddo
				enddo
					
				close(1)
				close(2)
					
					
				!end of the update of the tensor in rank 0
			endif
				
				
			call mpi_barrier(mpi_comm_world,ierr)
				
				
				
			do k = 1, n
				do j = 1, n
					call mpi_bcast_tensor(Tin(j, k), 0, ierr, mpi_comm_world)
				enddo
			enddo
				
				
				
			do k = 1, n
				do j = 1, n
					call delta(j, k)%deallocate()
					call cor_delta_en(j, k)%deallocate()
				enddo
			enddo
				
				
			if(allocated(e1)) then
				deallocate(e1)
			endif
			deallocate(E_sample)
				
			call mpi_barrier(mpi_comm_world,ierr)
		enddo
		call mpi_finalize(ierr)

			

	end subroutine


	subroutine gradient_opti()
		implicit none
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		double precision :: E,w1,e1t,w1t,variance
        type(Tensor) :: gradient(n,n), delta(n,n), cor_delta_en(n,n)
		type(Tensor) :: delta_t(n,n),cor_t(n,n)
        integer :: dims(5)
		type(eg_site) :: en_t(n,n),en_t1(n,n)
		double precision,allocatable :: e1(:),E_sample(:)
		type(spinconfig) :: spin_out
		 
		 
        integer :: summ

		integer :: numproc,ierr,rank
		 
        !if(Tin_stat==0) then 
		!    call Tin_init() 
        !endif
        
		
		
		call mpi_init(ierr) 
		
		call mpi_comm_size(MPI_comm_world,numproc,ierr)
		call mpi_comm_rank(mpi_comm_world,rank,ierr)
        
		!for test	
		!call set_seed(12345)
		!!!!	
		 
		r=out_and_set_seed()

		do i=1,rank * (nc + n_ind * n * n) * step * 3
			r=randomnumber()
		enddo
		 

		 
		call mpi_barrier(mpi_comm_world,ierr)
		 
		call set_output_cpu_info(0,numproc,ierr)
		 
		 
		nd=n_ind*numproc

		do i=1,step
			 
			 
			if(i<=15) then 
				d1 = step_length_grad
			else 
				d1 = max(step_length_grad*(0.93**(i-15)),0.0001)
			endif
				
			 
			allocate(E_sample(nd))
			allocate(e1(n_ind))
			e1=0.0d0
			 
			 
			if(i == 1) then 
				call sampling_grad_sz0(step=i,rank=rank,e1=e1,delta=delta,cor_delta_en=cor_delta_en,en_t=en_t)
			else 
				call sampling_grad_sz0(step=i,rank=rank,e1=e1,delta=delta,cor_delta_en=cor_delta_en,en_t=en_t, &
				&spin_in = spin_end)
			endif
			 
			 
			call mpi_barrier(mpi_comm_world,ierr)
			call MPI_gather(e1,n_ind,MPI_DOUBLE,E_sample,n_ind,MPI_DOUBLE,0,mpi_comm_world,ierr)
			 
			 
			 
			
			 
			do k=1,n
				do l=1,n
					
					call MPI_Sum_Tensor(cor_delta_en(l, k),cor_t(l, k),ierr,mpi_comm_world)
					call MPI_Sum_Tensor(delta(l, k),delta_t(l, k),ierr,mpi_comm_world)
					 
					 
					call MPI_sum_eg(en_t(l, k),en_t1(l, k),ierr)
					
					
					en_t1(l, k)%egx=en_t1(l, k)%egx/nd
					en_t1(l, k)%egy=en_t1(l, k)%egy/nd
					en_t1(l, k)%egz=en_t1(l, k)%egz/nd
					en_t1(l, k)%egw=en_t1(l, k)%egw/nd
					 
				enddo
			enddo
		
			if(rank == 0) then
				!mission in rank 0: calculate the energy gradient, update and ou put the tensors
		 
				E=sum(E_sample)/(nd)
				
				!calculate the variance of energy
				variance=0.0d0
				do k=1,n_ind*numproc
					variance=variance+(E_sample(k)-E)**2.0d0
				enddo
				variance=dsqrt(variance/(nd*(nd-1)))
				
				
				do k=1,n
					do l=1,n
						gradient(l, k)=(cor_t(l, k)/nd-(delta_t(l, k)/nd)*E)*2
						
					enddo
				enddo
				  
				 
				!for test
				!do k = 1, n
				!	do l = 1, n
				!		call gradient(k, l)%write(12)
				!		call flush(12)
				!	enddo
				!enddo
				!!!!!end test
				 
				 
				open(3,file='gradE.txt',access='append')
				write(3,*) i,E
				close(3)
				 
				open(44,file='var.txt',access='append')
				write(44,*) i,variance
				close(44)
				 
				 
				!out bond energy 
				open(444,file='bond_energy.txt',access='append')
				do k=1,n
					do l=1,n
						write(444,*) 1,en_t1(k,l)%egx
						write(444,*) 2,en_t1(k,l)%egy
						write(444,*) 3,en_t1(k,l)%egz
						write(444,*) 4,en_t1(k,l)%egw
					enddo
				enddo
				close(444)
				!!!!!!
				 
				 
				open(1,file='tensor'+i+'.dat')
				open(2,file='gradient.dat')
				do k=1,n
					do j=1,n
						do i0=1,2
							do i1=1,D
								do i2=1,D
									do i3=1,D
										do i4=1,D
											 
											r=randomnumber()
											 
											if(gradient(j,k)%di([i0,i1,i2,i3,i4])>0.0d0) then
												sgn=1
											else if(gradient(j,k)%di([i0,i1,i2,i3,i4])<0.0d0) then
												sgn=-1
											else
												sgn=0
											endif
										 
											t1=Tin(j,k)%di([i0,i1,i2,i3,i4])-d1*r*sgn
										 
											call Tin(j,k)%setValue([i0,i1,i2,i3,i4],t1)
										 
										enddo
									enddo
								enddo
							enddo
						enddo
						call Tin(j, k)%write(1)
						call gradient(j, k)%write(2)
						call gradient(j, k)%deallocate()
					enddo
				enddo
				 
				close(1)
				close(2)
				 
				 
				!for test
				!do k = 1, n
				!	do l = 1, n
				!		call Tin(k, l)%write(12)
				!		call flush(12)
				!	enddo
				!enddo
				!stop
				!end test
				 
				!end of the update of the tensor in rank 0
			endif
			 
			 
			call mpi_barrier(mpi_comm_world,ierr)
			 
			 
			 
			do k = 1, n
				do j = 1, n
					call mpi_bcast_tensor(Tin(j, k), 0, ierr, mpi_comm_world)
				enddo
			enddo
			 
			 
			 
			do k = 1, n
				do j = 1, n
					call delta(j, k)%deallocate()
					call cor_delta_en(j, k)%deallocate()
				enddo
			enddo
			 
			 
			if(allocated(e1)) then
				deallocate(e1)
			endif
			deallocate(E_sample)
			 
			call mpi_barrier(mpi_comm_world,ierr)
		enddo
		call mpi_finalize(ierr)
    end subroutine
	
	subroutine sampling_grad_sz0(step,rank,e1,delta,cor_delta_en,en_t,spin_in)
        implicit none
        type(spinconfig) :: spin,spin1
		type(Tensor),optional :: spin_in
		!type(spinconfig) :: spin_out
		integer :: i,i0,j,i1,i2,i3,i4,i00,k,l
		integer :: step
		integer,intent(in) :: rank
		integer :: file_id
		type(Tensor) :: delta(n,n)
		type(Tensor) :: cor_delta_en(n,n)
		type(Tensor) :: gradient(n,n)
		double precision :: E
		double precision :: r
		double precision :: dt,dten
		integer :: dims(5)
		type(Tensor) :: w1,w2,w3
		type(eg_site) :: en_t(n,n)
		integer :: x
		double precision,allocatable :: e1(:)
		integer :: ierr
		 
		x=0
		 
		dims=D
		dims(1)=2
		
		do i=1,n
			do j=1,n
				call delta(i,j)%allocate(dims,'real(kind=8)')
				call cor_delta_en(i,j)%allocate(dims,'real(kind=8)')
				!call gradient(i,j)%allocate(dims,'real(kind=8)')
				 
				do i0=1,2
					do i1=1,D
						do i2=1,D
							do i3=1,D
								do i4=1,D
									 
									!call gradient(i,j)%setValue([i0,i1,i2,i3,i4],0.0d0)
									call delta(i,j)%setValue([i0,i1,i2,i3,i4],0.0d0)
									call cor_delta_en(i,j)%setValue([i0,i1,i2,i3,i4],0.0d0)
									 
								enddo
							enddo
						enddo
					enddo
				enddo
				
				en_t(i,j)%egx=0.0d0
				en_t(i,j)%egy=0.0d0
				en_t(i,j)%egz=0.0d0
				en_t(i,j)%egw=0.0d0
				 

			enddo
		enddo
		 
		
		 
		if(.not.(allocated(e1))) then
			allocate(e1(n_ind))
		endif
		e1=0.0d0 
		 
		
		 
		file_id=2*rank*rank
		open(file_id,file='step_'+step+'_output_rank'+rank+'.txt')
		 
		write(file_id, *) n_ind
		
		 

		!thermalize
		if(.not. present(spin_in)) then
			call thermalize_sz0(spin)
		else
			call thermalize_sz0(spin, spin_in)
		endif
		
		!test thermal
		!call spin_init_random(spin) 
			
			 
		!call get_spin_weight(spin)
		!call get_channel(spin)
		 
		!do i = 1, n
		!	do j = 1, n
		!		call Tin(i, j)%write(rank * 10 + 1)
		!		call flush(rank * 10 + 1)
		!	enddo
		!enddo
		 
		!do i=1,n_thermalize
				
		!	call mc_step_sz0(spin,spin1)
			!if(i == n_thermalize / 8) then
			!	call spin1%s%write(rank * 10 +1)
			!	
			!	call flush(rank * 10+1)
			!endif
		!	spin=spin1
		!	call spin_destory(spin1)
		!enddo
		
		 
		
		
		call mpi_barrier(MPI_comm_world, ierr)
		 !!!end test


		 
		do i0=1,n_ind
			 
			 
			 
			do i=1,n**2
				call mc_step_sz0(spin,spin1)
				 
				!for test
			!call Heis_energy(spin1)
			!call get_gradient(spin1) 
			!call spin1%s%write(1)
			!do k=1,n
			!	do l=1,n
			!		call spin1%weight_gradient%Tt(k,l)%A%write(1)
			!		call flush(1)
			!	enddo
			!enddo
			!stop
			!!!!
			 
				spin=spin1
				call spin_destory(spin1)
			enddo 
			  
				  
			call Heis_energy(spin)
			call get_gradient(spin) 
			 
			!for test
			!call spin%s%write(1)
			!do k=1,n
			!	do l=1,n
			!		call spin%weight_gradient%Tt(k,l)%A%write(1)
			!		call flush(1)
			!	enddo
			!enddo
			!stop
			!!!!
			 
			do k=1,n
				do l=1,n
					 
					if(spin%s%ii([k,l])==1) then
						i00=1
					else
						i00=2
					endif
					 
					do i1=1,D
						do i2=1,D
							do i3=1,D
								do i4=1,D
									 
									dt=delta(k,l)%di([i00,i1,i2,i3,i4])+&
									&spin%weight_gradient%Tt(k,l)%A%di([i1,i2,i3,i4])/spin%spin_weight
									 
									dten=cor_delta_en(k,l)%di([i00,i1,i2,i3,i4])+spin%spin_energy*&
									&spin%weight_gradient%Tt(k,l)%A%di([i1,i2,i3,i4])/spin%spin_weight
									 
									call delta(k,l)%setValue([i00,i1,i2,i3,i4],dt)
									call cor_delta_en(k,l)%setValue([i00,i1,i2,i3,i4],dten)
									 
								enddo
							enddo
						enddo
					enddo
					
					 
					!!!!!!!!
					en_t(k,l)%egx=en_t(k,l)%egx+spin%spin_eg(k,l)%egx 
					en_t(k,l)%egy=en_t(k,l)%egy+spin%spin_eg(k,l)%egy 
					en_t(k,l)%egz=en_t(k,l)%egz+spin%spin_eg(k,l)%egz 
					en_t(k,l)%egw=en_t(k,l)%egw+spin%spin_eg(k,l)%egw 
					!!!!!!!!
					 
				enddo
			enddo
				 
			e1(i0)=spin%spin_energy
				 

			!call spin_write(spin,file_id) 
			call spin%s%write(file_id)
			call flush(file_id)
				 
			 
		enddo
		 
		spin_end = spin%s
		!if(spin_thermal_stat==0) then
		!	spin_thermal_stat=1
		!endif
		
		 
		close(file_id)
		
		 
		 
    end subroutine
	 
	 
	 
	 
	!gradient of a TN to a tensor
	 
	subroutine get_gradient(spin1)
		implicit none
		type(spinconfig) :: spin1
		integer :: i,j
		 
		if(spin1%spin_stat==0 .or. spin1%Tensor(1)%tn_stat==0) then
			write(*,*) spin1%spin_stat, spin1%Tensor(1)%tn_stat
			stop 'error at gradient'
		endif
		 
		 
		if(spin1%weight_gradient%tn_stat==0) then 
			 
			if(.not. allocated(spin1%weight_gradient%Tt)) then
				allocate(spin1%weight_gradient%Tt(n,n))
			else
				deallocate(spin1%weight_gradient%Tt)
				allocate(spin1%weight_gradient%Tt(n,n))
			endif
			 
			do i=1,n
				do j=1,n
					!call spin1%Tensor(1)%Tt(i,j)%A%write(555)
					spin1%weight_gradient%Tt(i,j)=contract_with_defect(spin1%Tensor,i,j,l)
				enddo
			enddo
		
			spin1%weight_gradient%tn_stat=1
		else
		endif
	end subroutine
	
	 
	 
	recursive function contract_with_defect(tn1,i,j,l1) result(nabla)
		implicit none
		integer,intent(in) :: l1
		!type(tn),allocatable :: tn1(:),tn2(:)
		type(tn) :: tn1(2*l1-1)
		type(node) :: nabla
		type(node) :: nd1
		integer,intent(in) :: i,j
		type(tn) :: tn3,tn4
		type(Tensor) :: w1,w2,w3
		type(Tensor) :: BBRR,BBDD,BBUU,BBLL
		integer :: n1,n2,lth
		integer :: i1,j1,i2,j2,i3
		character(len=30) :: name1(5),name2(5)
		type(Tensor) :: USV(3)
		double precision :: temp
		integer :: d0,d1,d2
		integer :: next(2,2)
		type(Tensor) :: A11,A22,A33,A44
		integer :: a1i,a2i,a3i,a4i
        integer :: i0,j0,k,jj,n_imp,n_imp1
		 

		!if(.not. allocated(tn1)) then
		!	stop 'error at def_cont: tn1 not allocated'
		!else
			n1=size(tn1)
			if(.not.(n1==2*l1-1)) then
				stop 'error at def_cont: tn1 length error'
			endif
			 
		!endif
			 
			
		
		 
		if(any(tn1%tn_stat==0)) then
			stop 'error at defect_cont'
		endif
		
		n1=size(tn1(1)%Tt,1)
		n2=size(tn1(1)%Tt,2)
		if((.not.(n1==2**(l1-1)*base)).or.(.not.(n1==n2))) then
			stop 'error at defect_cont: tn size error' 
		endif
		
		
		if(n1==2) then
			nabla%A=contract_2x2(tn1(1),0,i,j)
		elseif(n1==3) then
			nabla%A=contract_3x3(tn1(1),0,i,j)
			 
		else
			  
			do i1=2,2*l1-1                               !Only 1st layer can have imp!!
			
				if(allocated(tn1(i1)%imp)) then
					stop 'error at def_cont: imp already allocated'
				endif
			enddo

			call inh_imp_pos(i,j,next,'o',n1)
			
			if(allocated(tn1(1)%imp)) then
				lth=size(tn1(1)%imp)
			else
				lth=0
			endif
			 
			allocate(tn1(2)%imp(n1*n1/2))           !impurity number of tn1(2) is no larger than lth+4 ???
			
			if(lth>0) then
				 
				do i1=1,lth                           !first SVD all the impurities, suppose all other tensors are SVDed.
				 
					if((tn1(1)%imp(i1)%imp_stat==1).and.(tn1(1)%imp(i1)%nd%node_stat==0)) then
						if(mod(tn1(1)%imp(i1)%pos(1)+tn1(1)%imp(i1)%pos(2),2)==0) then
							call svdA(tn1(1)%imp(i1)%nd)
						else
							call svdB(tn1(1)%imp(i1)%nd)
						endif
					 
					 
		            endif
                
				enddo
			 
			endif
			
			if((mod(i,2)==0) .and. (mod(j,2)==0)) then
				
				 
				i1=i-1
				if(i1<1) i1=n1
				j1=j-1
				if(j1<1) j1=n1
				
				 
							
				a1i=0
				a2i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j) then

						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j1) then
						
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(1)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif
							 
		
				if(a1i==0) then
					A11=tn1(1)%Tt(i1,j1)%A1
				endif
				if(a2i==0) then
					A22=tn1(1)%Tt(i1,j)%A2
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i,j1)%A4
					tn1(2)%imp(1)%nd%BD=tn1(1)%Tt(i,j1)%B24
				endif
								 
				call set_bond_name(tn1(2)%imp(1)%nd%BD,'BB','u')
							 
				w1=contract(A11,['A1.r'],A22,['A2.l'])
				tn1(2)%imp(1)%nd%A=contract(w1,['A1.d'],A44,['A4.u'])
				 
				tn1(2)%imp(1)%pos=next(1,:)
				tn1(2)%imp(1)%imp_stat=2
				
				i2=i+1
				if(i2>n1) i2=1
				j2=j+1
				if(j2>n1) j2=1
				 
				a2i=0
				a3i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j2) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(2)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and. tn1(1)%imp(k)%pos(2)==j) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(2)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif
							 
		
				if(a2i==0) then
					A22=tn1(1)%Tt(i,j2)%A2
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i2,j2)%A3
					tn1(2)%imp(2)%nd%BR=tn1(1)%Tt(i2,j2)%B13
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i2,j)%A4
					tn1(2)%imp(2)%nd%BD=tn1(1)%Tt(i2,j)%B24
				endif
								 
				call set_bond_name(tn1(2)%imp(2)%nd%BD,'BB','u')
				call set_bond_name(tn1(2)%imp(2)%nd%BR,'BB','l')
				 
				w1=contract(A44,['A4.r'],A33,['A3.l'])
				tn1(2)%imp(2)%nd%A=contract(w1,['A3.u'],A22,['A2.d'])

				tn1(2)%imp(2)%pos=next(2,:)
				tn1(2)%imp(2)%imp_stat=2
				
                n_imp=2
                 
				if(lth>0) then
					
					  
                    do i0=1,lth
						 
						if(tn1(1)%imp(i0)%imp_stat==1) then
				 
				 
							call inh_imp_pos(tn1(1)%imp(i0)%pos(1),tn1(1)%imp(i0)%pos(2),next,'o',n1)
				 
                            
							do j0=1,2
					 
								if(.not. any(tn1(2)%imp%pos(1)==next(j0,1).and.tn1(2)%imp%pos(2)==next(j0,2))) then
									n_imp=n_imp+1
						 
									!if(n_imp>lth+4) then
									!	stop 'error at inh_imp: seg fault'
									!endif
							 
									tn1(2)%imp(n_imp)%pos=next(j0,:) 
						 
							 
									i1=next(j0,1)
									if(mod(i1,2)==0) then
										j1=2*next(j0,2)
									else
										j1=2*next(j0,2)-1
									endif
									 
									i2=i1+1
									if(i2>n1) i2=1
									j2=j1+1
									if(j2>n1) j2=1
								
									a1i=0
									a2i=0
									a3i=0
									a4i=0
							
									do k=1,lth
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
											A11=tn1(1)%imp(k)%nd%A1
											
											a1i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i1.and. tn1(1)%imp(k)%pos(2)==j2) then
											A22=tn1(1)%imp(k)%nd%A2
											
											a2i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
											A33=tn1(1)%imp(k)%nd%A3
											tn1(2)%imp(n_imp)%nd%BR=tn1(1)%imp(k)%nd%B13
											a3i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j1) then
											A44=tn1(1)%imp(k)%nd%A4
											tn1(2)%imp(n_imp)%nd%BD=tn1(1)%imp(k)%nd%B24
											
											a4i=1
										endif
								 
								 
										if(k==lth) then
											if(a1i==0) then
												A11=tn1(1)%Tt(i1,j1)%A1
											endif
											if(a2i==0) then
												A22=tn1(1)%Tt(i1,j2)%A2
											endif
											if(a3i==0) then
												A33=tn1(1)%Tt(i2,j2)%A3
												tn1(2)%imp(n_imp)%nd%BR=tn1(1)%Tt(i2,j2)%B13
											endif
											if(a4i==0) then
												A44=tn1(1)%Tt(i2,j1)%A4
												tn1(2)%imp(n_imp)%nd%BD=tn1(1)%Tt(i2,j1)%B24
												
											endif
										endif
										 
									enddo
							 
									call contract4to1(A11,A22,A33,A44,tn1(2)%imp(n_imp)%nd)
								
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BD,'BB','u')
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BR,'BB','l')
						 
									tn1(2)%imp(n_imp)%imp_stat=1
									 
								endif
						  
							enddo
							  
                        endif
                    enddo
                endif
                 
                tn1(2)%num_imp=n_imp
                    
				    
				    
				name1=tn1(2)%imp(1)%nd%A%outName() 
				 
				call tn1(2)%imp(1)%nd%A%setName('A2.s','de1.r')
				call tn1(2)%imp(1)%nd%A%setName('A4.r','de1.l')
				call tn1(2)%imp(1)%nd%A%setName('A2.d','de1.u')
				call tn1(2)%imp(1)%nd%A%setName('A1.s','A2.l')
				call tn1(2)%imp(1)%nd%A%setName('A4.s','A2.d')
				 
				d1=tn1(2)%imp(1)%nd%A%dim('de1.r')*tn1(2)%imp(1)%nd%A%dim('de1.l')*tn1(2)%imp(1)%nd%A%dim('de1.u')
				d2=tn1(2)%imp(1)%nd%A%dim('A2.l')*tn1(2)%imp(1)%nd%A%dim('A2.d')
				d0=min(d1,d2,Dc)
				 
				USV=tn1(2)%imp(1)%nd%A%SVDTensor('A2','de1',d0)
				 
				call tn1(2)%imp(1)%nd%B24%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(1)%nd%B24%eye()
				 
				do i1=1,d0
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(1)%nd%B24%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
					 
				enddo
				USV(2)=eye(USV(2))
				tn1(2)%imp(1)%nd%A2=USV(1)*USV(2)
				tn1(2)%imp(1)%nd%A4=USV(2)*USV(3)
				call tn1(2)%imp(1)%nd%A2%setName(tn1(2)%imp(1)%nd%A2%getRank(),'A2.s')
				call tn1(2)%imp(1)%nd%A4%setName(1,'de1.s')
				do i1=1,5
					call tn1(2)%imp(1)%nd%A%setName(i1,name1(i1))
				enddo
				 
				!write(1,*) 'ok1'
				!call tn1(2)%imp(1)%nd%A2%write(1)
				!call flush(1)
				tn1(2)%imp(1)%nd%A2=absorb_bond_rank3(tn1(2)%imp(1)%nd%A2,tn1(2)%imp(1)%nd%BD,'d')
				call tn1(2)%imp(1)%nd%A2%setName('A2')
				 
				!write(1,*) 'ok2'
				!call tn1(2)%imp(1)%nd%A2%write(1)
				!call flush(1)
				    
				name2=tn1(2)%imp(2)%nd%A%outName() 
				 
				call tn1(2)%imp(2)%nd%A%setName('A2.s','de2.u')
				call tn1(2)%imp(2)%nd%A%setName('A4.u','de2.d')
				call tn1(2)%imp(2)%nd%A%setName('A2.l','de2.r')
				call tn1(2)%imp(2)%nd%A%setName('A3.s','A1.r')
				call tn1(2)%imp(2)%nd%A%setName('A4.s','A1.d')
				 
				d1=tn1(2)%imp(2)%nd%A%dim('de2.r')*tn1(2)%imp(2)%nd%A%dim('de2.u')*tn1(2)%imp(2)%nd%A%dim('de2.d')
				d2=tn1(2)%imp(2)%nd%A%dim('A1.r')*tn1(2)%imp(2)%nd%A%dim('A1.d')
				d0=min(d1,d2,Dc)
				 
				USV=tn1(2)%imp(2)%nd%A%SVDTensor('A1','de2',d0)
				 
				call tn1(2)%imp(2)%nd%B13%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(2)%nd%B13%eye()
					 
				do i1=1,d0
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(2)%nd%B13%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
					 
				enddo
				USV(2)=eye(USV(2))
				tn1(2)%imp(2)%nd%A1=USV(1)*USV(2)
				tn1(2)%imp(2)%nd%A3=USV(2)*USV(3)
				call tn1(2)%imp(2)%nd%A1%setName(tn1(2)%imp(2)%nd%A1%getRank(),'A1.s')
				call tn1(2)%imp(2)%nd%A3%setName(1,'de2.s')
				
				!write(1,*) 'ok3'
				!call tn1(2)%imp(2)%nd%A1%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A1=absorb_bond_rank3(tn1(2)%imp(2)%nd%A1,tn1(2)%imp(2)%nd%BR,'r')
				tn1(2)%imp(2)%nd%A1=absorb_bond_rank3(tn1(2)%imp(2)%nd%A1,tn1(2)%imp(2)%nd%BD,'d')
				call tn1(2)%imp(2)%nd%A1%setName('A1')
				!write(1,*) 'ok4'
				!call tn1(2)%imp(2)%nd%A1%write(1)
				!call flush(1)
				 
				do i1=1,5
					call tn1(2)%imp(2)%nd%A%setName(i1,name2(i1))
                enddo
				 
                if(n_imp>2) then
                     
                	do i0=3,n_imp
                    	if(mod(tn1(2)%imp(i0)%pos(1),2)==0) then
                        	call svdA(tn1(2)%imp(i0)%nd)
	                    else
    	                    call svdB(tn1(2)%imp(i0)%nd)
        	            endif
                    
            	    enddo
                 
                endif
                 
                
                
                allocate(tn1(3)%imp(n1*n1/4))                     !impurity number of tn1(3) is no larger than n_imp+2 ???
                
                n_imp1=0
                 
                do i0=1,n_imp
                 
                    call inh_imp_pos(tn1(2)%imp(i0)%pos(1),tn1(2)%imp(i0)%pos(2),next,'e',n1)
                  
                    do j0=1,2
                         
                        if((.not. any(tn1(3)%imp%pos(1)==next(j0,1).and.tn1(3)%imp%pos(2)==next(j0,2))).and.&
                        & (.not. (next(j0,1)==i/2.and. next(j0,2)==j/2))) then
                             
                            n_imp1=n_imp1+1
                        
                            tn1(3)%imp(n_imp1)%pos=next(j0,:) 
						 
                            i1=2*next(j0,1)-1
                            j1=next(j0,2)
									 
                            i2=i1-1  
                			if(i2==0) i2=n1
                             
						    j2=j1+1
                            if(j2>n1/2) j2=1
								
                			a1i=0
			    			a2i=0
                            a3i=0
            		    	a4i=0
							
						    do k=1,n_imp
                                if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                				    A11=tn1(2)%imp(k)%nd%A1
        							a1i=1
                                endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
    		    					A22=tn1(2)%imp(k)%nd%A2
									tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%imp(k)%nd%B24
                                    a2i=1
            					endif
    							if(tn1(2)%imp(k)%pos(1)==i1+1.and. tn1(2)%imp(k)%pos(2)==j1) then
                                    A33=tn1(2)%imp(k)%nd%A3
									tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%imp(k)%nd%B13
                                    a3i=1
                            	endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
            						A44=tn1(2)%imp(k)%nd%A4
    								a4i=1
                                endif
								 
								 
                        		if(k==n_imp) then
                					if(a1i==0) then
        								A11=tn1(2)%Tt(i2,j1)%A1
                                    endif
                                    if(a2i==0) then
                            			A22=tn1(2)%Tt(i1,j2)%A2
										tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%Tt(i1,j2)%B24
                    				endif
            						if(a3i==0) then
    									A33=tn1(2)%Tt(i1+1,j1)%A3
										tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%Tt(i1+1,j1)%B13
                                    endif
                            		if(a4i==0) then
                    					A44=tn1(2)%Tt(i1,j1)%A4
            						endif
                                endif
										 
                            enddo
							
							 
                			call contract4to1(A11,A22,A33,A44,tn1(3)%imp(n_imp1)%nd)
								 
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.u','T'+next(j0,1)+'_'+next(j0,2)+'.r')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.l','T'+next(j0,1)+'_'+next(j0,2)+'.u')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.d','T'+next(j0,1)+'_'+next(j0,2)+'.l')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.r','T'+next(j0,1)+'_'+next(j0,2)+'.d')
						 
								
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BD,'T'+next(j0,1)+'_'+next(j0,2),'u')
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BR,'T'+next(j0,1)+'_'+next(j0,2),'l')
							 
        					tn1(3)%imp(n_imp1)%imp_stat=1
							 
                        endif
						  
                    enddo

                enddo
                
                tn1(3)%num_imp=n_imp1
                
                nd1=contract_with_defect(tn1(3:2*l1-1),i/2,j/2,l1-1)
                
                
                i1=i-1
                j1=j/2
									 
                i2=i1-1  
    			if(i2==0) i2=n1
                             
                j2=j1+1
                if(j2>n1/2) j2=1
								
                a1i=0
    			a2i=0
							
                do k=1,n_imp
                    if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
        			    A11=tn1(2)%imp(k)%nd%A1
                        a1i=1
                    endif
        			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
                        A22=tn1(2)%imp(k)%nd%A2
						BBRR=tn1(2)%imp(k)%nd%B24
                        a2i=1
					endif		 
								 
                    if(k==n_imp) then
        				if(a1i==0) then
                            A11=tn1(2)%Tt(i2,j1)%A1
                        endif
                        if(a2i==0) then
                            A22=tn1(2)%Tt(i1,j2)%A2
							BBRR=tn1(2)%Tt(i1,j2)%B24
                		endif

                    endif
            					 
                enddo
				 
				call set_bond_name(BBRR,'nabla','l')
				BBDD=tn1(2)%imp(2)%nd%B13
				call set_bond_name(BBDD,'nabla','u')
                
				w1=contract(nd1%A,['nabla.r'],BBRR,['nabla.l'])
				w1=contract(w1,['nabla.d'],BBDD,['nabla.u'])
				 
				w1=contract(w1,['nabla.r'],A22,['A2.s'])
				 
				call w1%setName('A2.l','w1.l1')
				call w1%setName('nabla.u','w1.u2')
				
				w2=contract(w1,['w1.l1','w1.u2'],A11,['A1.r','A1.s'])
				 
				call w2%setName('A1.d','w2.d1')
				call w2%setName('nabla.l','w2.l2')
				w3=contract(w2,['w2.d1','w2.l2'],tn1(2)%imp(1)%nd%A4,['de1.r','de1.s'])
				 
				call w3%setName('A2.d','w3.d1')
				call w3%setName('nabla.d','w3.d2')
				nabla%A=contract(w3,['w3.d1','w3.d2'],tn1(2)%imp(2)%nd%A3,['de2.u','de2.s'])
				
				call nabla%A%setName('de2.r','nabla.r') 
				call nabla%A%setName('de1.l','nabla.l') 
				call nabla%A%setName('de2.d','nabla.d') 
				call nabla%A%setName('de1.u','nabla.u') 
                
                
                
                
                !end of part (mod(i,2)==0) .and. (mod(j,2)==0)
				!!!!!!!
            else if((mod(i,2)==1) .and. (mod(j,2)==1)) then
                
                
                				
				i1=i-1
				if(i1<1) i1=n1
				j1=j-1
                if(j1<1) j1=n1
				
				
				 
							
				a1i=0
				a2i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j1) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(1)%nd%BD=tn1(1)%imp(k)%nd%B24
						
						a4i=1
					endif
								  
				enddo
				 
				endif
							 
		
				if(a1i==0) then
					A11=tn1(1)%Tt(i1,j1)%A1
				endif
				if(a2i==0) then
					A22=tn1(1)%Tt(i1,j)%A2
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i,j1)%A4
					tn1(2)%imp(1)%nd%BD=tn1(1)%Tt(i,j1)%B24
					
				endif
						
				
				call set_bond_name(tn1(2)%imp(1)%nd%BD,'BB','u')
							 
				w1=contract(A11,['A1.r'],A22,['A2.l'])
				tn1(2)%imp(1)%nd%A=contract(w1,['A1.d'],A44,['A4.u'])
				 
				tn1(2)%imp(1)%pos=next(1,:)
				
				tn1(2)%imp(1)%imp_stat=2
				
				i2=i+1
				if(i2>n1) i2=1
				j2=j+1
				if(j2>n1) j2=1
				 
				a2i=0
				a3i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j2) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(2)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(2)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif

				if(a2i==0) then
					A22=tn1(1)%Tt(i,j2)%A2
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i2,j2)%A3
					tn1(2)%imp(2)%nd%BR=tn1(1)%Tt(i2,j2)%B13
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i2,j)%A4
					tn1(2)%imp(2)%nd%BD=tn1(1)%Tt(i2,j)%B24
				endif

				call set_bond_name(tn1(2)%imp(2)%nd%BD,'BB','u')
				call set_bond_name(tn1(2)%imp(2)%nd%BR,'BB','l')
								 
				 
				w1=contract(A44,['A4.r'],A33,['A3.l'])
				tn1(2)%imp(2)%nd%A=contract(w1,['A3.u'],A22,['A2.d'])
				 
				tn1(2)%imp(2)%pos=next(2,:)
				
				tn1(2)%imp(2)%imp_stat=2
			
				 
				 
				 
                n_imp=2
                 
				if(lth>0) then
					
					  
                    do i0=1,lth
						 
						if(tn1(1)%imp(i0)%imp_stat==1) then
				 
				 
							call inh_imp_pos(tn1(1)%imp(i0)%pos(1),tn1(1)%imp(i0)%pos(2),next,'o',n1)
				 
                            
							do j0=1,2
					 
								if(.not. any(tn1(2)%imp%pos(1)==next(j0,1).and.tn1(2)%imp%pos(2)==next(j0,2))) then
									n_imp=n_imp+1
						 
									!if(n_imp>lth+4) then
									!	stop 'error at inh_imp: seg fault'
									!endif
							 
									tn1(2)%imp(n_imp)%pos=next(j0,:) 
						 
							 
									i1=next(j0,1)
									if(mod(i1,2)==0) then
										j1=2*next(j0,2)
									else
										j1=2*next(j0,2)-1
									endif
									 
									i2=i1+1
									if(i2>n1) i2=1
									j2=j1+1
									if(j2>n1) j2=1
								
									a1i=0
									a2i=0
									a3i=0
									a4i=0
							
									do k=1,lth
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
											A11=tn1(1)%imp(k)%nd%A1
											a1i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j2) then
											A22=tn1(1)%imp(k)%nd%A2
											a2i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
											A33=tn1(1)%imp(k)%nd%A3
											tn1(2)%imp(n_imp)%nd%BR=tn1(1)%imp(k)%nd%B13
											a3i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j1) then
											A44=tn1(1)%imp(k)%nd%A4
											tn1(2)%imp(n_imp)%nd%BD=tn1(1)%imp(k)%nd%B24
											a4i=1
										endif
								 
								 
										if(k==lth) then
											if(a1i==0) then
												A11=tn1(1)%Tt(i1,j1)%A1
											endif
											if(a2i==0) then
												A22=tn1(1)%Tt(i1,j2)%A2
											endif
											if(a3i==0) then
												A33=tn1(1)%Tt(i2,j2)%A3
												tn1(2)%imp(n_imp)%nd%BR=tn1(1)%Tt(i2,j2)%B13
											endif
											if(a4i==0) then
												A44=tn1(1)%Tt(i2,j1)%A4
												tn1(2)%imp(n_imp)%nd%BD=tn1(1)%Tt(i2,j1)%B24
											endif
										endif

										 
									enddo
							 
									call contract4to1(A11,A22,A33,A44,tn1(2)%imp(n_imp)%nd)
									 
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BD,'BB','u')
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BR,'BB','l')
								 
						 
									tn1(2)%imp(n_imp)%imp_stat=1
									 
								endif
						  
							enddo
							  
                        endif
                    enddo
                endif
                 
                tn1(2)%num_imp=n_imp
                    
				    
				name1=tn1(2)%imp(1)%nd%A%outName()
				 
				call tn1(2)%imp(1)%nd%A%setName('A2.s','A3.u')
				call tn1(2)%imp(1)%nd%A%setName('A4.r','de1.l')
				call tn1(2)%imp(1)%nd%A%setName('A2.d','de1.u')
				call tn1(2)%imp(1)%nd%A%setName('A1.s','A3.l')
				call tn1(2)%imp(1)%nd%A%setName('A4.s','de1.d')
			 
				 
				 
				d1=tn1(2)%imp(1)%nd%A%dim('de1.d')*tn1(2)%imp(1)%nd%A%dim('de1.l')*tn1(2)%imp(1)%nd%A%dim('de1.u')
				d2=tn1(2)%imp(1)%nd%A%dim('A3.l')*tn1(2)%imp(1)%nd%A%dim('A3.u')
				d0=min(d1,d2,Dc)
				 
				 
				USV=tn1(2)%imp(1)%nd%A%SVDTensor('de1','A3',d0)
				  
				call tn1(2)%imp(1)%nd%B13%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(1)%nd%B13%eye()
				 
				do i1=1,d0
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(1)%nd%B13%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				USV(2)=eye(USV(2))
				tn1(2)%imp(1)%nd%A1=USV(1)*USV(2)
				tn1(2)%imp(1)%nd%A3=USV(2)*USV(3)
				call tn1(2)%imp(1)%nd%A1%setName(tn1(2)%imp(1)%nd%A1%getRank(),'de1.s')
				call tn1(2)%imp(1)%nd%A3%setName(1,'A3.s')
				
				
				!write(1,*) 'ok13'
				!call tn1(2)%imp(1)%nd%A1%write(1)
				!call flush(1)
				tn1(2)%imp(1)%nd%A1=contract(tn1(2)%imp(1)%nd%A1,'de1.d',tn1(2)%imp(1)%nd%BD,tn1(2)%imp(1)%nd%BD%getName('u'))
				call tn1(2)%imp(1)%nd%A1%setName('de1')
				!write(1,*) 'ok14'
				!call tn1(2)%imp(1)%nd%A1%write(1)
				!call flush(1)
				 
				do i1=1,5
					call tn1(2)%imp(1)%nd%A%setName(i1,name1(i1))
				enddo
				 
				 
				    
				name2=tn1(2)%imp(2)%nd%A%outName()
				 
				call tn1(2)%imp(2)%nd%A%setName('A4.s','de2.l')
				call tn1(2)%imp(2)%nd%A%setName('A2.l','de2.r')
				call tn1(2)%imp(2)%nd%A%setName('A4.u','de2.d')
				call tn1(2)%imp(2)%nd%A%setName('A2.s','A4.u')
				call tn1(2)%imp(2)%nd%A%setName('A3.s','A4.r')
				
				 
				d1=tn1(2)%imp(2)%nd%A%dim('de2.r')*tn1(2)%imp(2)%nd%A%dim('de2.l')*tn1(2)%imp(2)%nd%A%dim('de2.d')
				d2=tn1(2)%imp(2)%nd%A%dim('A4.r')*tn1(2)%imp(2)%nd%A%dim('A4.u')
				d0=min(d1,d2,Dc)
				 
				USV=tn1(2)%imp(2)%nd%A%SVDTensor('de2','A4',d0)
				 
				call tn1(2)%imp(2)%nd%B24%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(2)%nd%B24%eye()
				 
				do i1=1,d0
					
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(2)%nd%B24%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				USV(2)=eye(USV(2))
				tn1(2)%imp(2)%nd%A2=USV(1)*USV(2)
				tn1(2)%imp(2)%nd%A4=USV(2)*USV(3)
				call tn1(2)%imp(2)%nd%A2%setName(tn1(2)%imp(2)%nd%A2%getRank(),'de2.s')
				call tn1(2)%imp(2)%nd%A4%setName(1,'A4.s')
				
				!write(1,*) 'ok15'
				!call tn1(2)%imp(2)%nd%A2%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A2=contract(tn1(2)%imp(2)%nd%A2,'de2.l',tn1(2)%imp(2)%nd%BD,tn1(2)%imp(2)%nd%BD%getName('d'))
				call tn1(2)%imp(2)%nd%A2%setName(tn1(2)%imp(2)%nd%A2%getName('u'),'de2.l')
				!write(1,*) 'ok16'
				!call tn1(2)%imp(2)%nd%A2%write(1)
				!call flush(1)
				 
				!write(1,*) 'ok5'
				!call tn1(2)%imp(2)%nd%A4%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A4=absorb_bond_rank3(tn1(2)%imp(2)%nd%A4,tn1(2)%imp(2)%nd%BR,'r')
				call tn1(2)%imp(2)%nd%A4%setName('A4')
				!write(1,*) 'ok6'
				!call tn1(2)%imp(2)%nd%A4%write(1)
				!call flush(1)
				 
				do i1=1,5
					call tn1(2)%imp(2)%nd%A%setName(i1,name2(i1))
                enddo
				 
				 
                if(n_imp>2) then
                     
                	do i0=3,n_imp
                	    if(mod(tn1(2)%imp(i0)%pos(1),2)==0) then
                    	    call svdA(tn1(2)%imp(i0)%nd)
	                    else
    	                    call svdB(tn1(2)%imp(i0)%nd)
        	            endif
                    
            	    enddo
                 
                endif
                 
                
                
                allocate(tn1(3)%imp(n1*n1/4))                     !impurity number of tn1(3) is no larger than n_imp+2 ???
                
                n_imp1=0
                 
                
                jj=j-1
                if(j==1) jj=n1
            
                do i0=1,n_imp
                 
                    call inh_imp_pos(tn1(2)%imp(i0)%pos(1),tn1(2)%imp(i0)%pos(2),next,'e',n1)
                  
                    do j0=1,2
                         
                        if((.not. any(tn1(3)%imp%pos(1)==next(j0,1).and.tn1(3)%imp%pos(2)==next(j0,2))).and.&
                        & (.not. (next(j0,1)==(i+1)/2.and. next(j0,2)==jj/2))) then
                             
                            n_imp1=n_imp1+1
                        
                            tn1(3)%imp(n_imp1)%pos=next(j0,:) 
						 
                            i1=2*next(j0,1)-1
                            j1=next(j0,2)
									 
                            i2=i1-1  
                			if(i2==0) i2=n1
                             
						    j2=j1+1
                            if(j2>n1/2) j2=1
								
                			a1i=0
			    			a2i=0
                            a3i=0
            		    	a4i=0
							
						    do k=1,n_imp
                                if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                				    A11=tn1(2)%imp(k)%nd%A1
        							a1i=1
                                endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
    		    					A22=tn1(2)%imp(k)%nd%A2
									tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%imp(k)%nd%B24
                                    a2i=1
            					endif
    							if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                                    A33=tn1(2)%imp(k)%nd%A3
									tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%imp(k)%nd%B13
                                    a3i=1
                            	endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
            						A44=tn1(2)%imp(k)%nd%A4
    								a4i=1
                                endif
								 
								 
                        		if(k==n_imp) then
                					if(a1i==0) then
        								A11=tn1(2)%Tt(i2,j1)%A1
                                    endif
                                    if(a2i==0) then
                            			A22=tn1(2)%Tt(i1,j2)%A2
										tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%Tt(i1,j2)%B24
                    				endif
            						if(a3i==0) then
    									A33=tn1(2)%Tt(i1+1,j1)%A3
										tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%Tt(i1+1,j1)%B13
                                    endif
                            		if(a4i==0) then
                    					A44=tn1(2)%Tt(i1,j1)%A4
            						endif
                                endif
										 
                            enddo
                         
                			call contract4to1(A11,A22,A33,A44,tn1(3)%imp(n_imp1)%nd)
								
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.u','T'+next(j0,1)+'_'+next(j0,2)+'.r')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.l','T'+next(j0,1)+'_'+next(j0,2)+'.u')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.d','T'+next(j0,1)+'_'+next(j0,2)+'.l')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.r','T'+next(j0,1)+'_'+next(j0,2)+'.d')
						 
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BD,'T'+next(j0,1)+'_'+next(j0,2),'u')
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BR,'T'+next(j0,1)+'_'+next(j0,2),'l')
						 
        					tn1(3)%imp(n_imp1)%imp_stat=1
									 
                        endif
						  
                    enddo

                enddo
                
                tn1(3)%num_imp=n_imp1
                
                
                
                nd1=contract_with_defect(tn1(3:2*l1-1),(i+1)/2,jj/2,l1-1)
                
                i1=i
                j1=jj/2
									 
                i2=i1-1  
    			if(i2==0) i2=n1
                         
                j2=j1+1
                if(j2>n1/2) j2=1
								

                a3i=0
    	    	a4i=0
                        
                do k=1,n_imp

                    if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                        A33=tn1(2)%imp(k)%nd%A3
						BBDD=tn1(2)%imp(k)%nd%B13
                        a3i=1
                	endif
        			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
                        A44=tn1(2)%imp(k)%nd%A4
            			a4i=1
                    endif
								 
								 
                    if(k==n_imp) then

        				if(a3i==0) then
                            A33=tn1(2)%Tt(i1+1,j1)%A3
							BBDD=tn1(2)%Tt(i1+1,j1)%B13
                        endif
                		if(a4i==0) then

                            A44=tn1(2)%Tt(i1,j1)%A4
                		endif
                    endif
										 
                enddo
				 
				call set_bond_name(BBDD,'nabla','u')
				BBRR=tn1(2)%imp(2)%nd%B24
				call set_bond_name(BBRR,'nabla','l')
				 
                
                w1=contract(nd1%A,['nabla.r'],BBRR,['nabla.l'])
				w1=contract(w1,['nabla.d'],BBDD,['nabla.u'])
				
				w1=contract(w1,['nabla.l'],A44,['A4.s'])
				 
				call w1%setName('A4.r','w1.r1')
				call w1%setName('nabla.d','w1.d2')

				w2=contract(w1,['w1.r1','w1.d2'],A33,['A3.l','A3.s'])
				 
				call w2%setName('A4.u','w2.u1')
				call w2%setName('nabla.u','w2.u2')
				w3=contract(w2,['w2.u1','w2.u2'],tn1(2)%imp(1)%nd%A1,['de1.d','de1.s'])
				 
				call w3%setName('A3.u','w3.u1')
				call w3%setName('nabla.r','w3.r2')
				nabla%A=contract(w3,['w3.u1','w3.r2'],tn1(2)%imp(2)%nd%A2,['de2.l','de2.s'])
				
				call nabla%A%setName('de2.r','nabla.r') 
				call nabla%A%setName('de1.l','nabla.l') 
				call nabla%A%setName('de2.d','nabla.d') 
				call nabla%A%setName('de1.u','nabla.u') 
			
				 
				 
                 
				!end of (mod(i,2)==1).and. (mod(j,2)==1)
				!!!!!!!
            elseif((mod(i,2)==0).and. (mod(j,2)==1)) then
                !write(1,*)'ok22'
				!call flush(1)
                
                				
				i1=i-1
				
				j1=j+1

				
				 
							
				a1i=0
				a2i=0
				a3i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j1) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(1)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
								 
				enddo
				 
				endif
							 

				if(a1i==0) then
					A11=tn1(1)%Tt(i1,j)%A1
				endif
				if(a2i==0) then
					A22=tn1(1)%Tt(i1,j1)%A2
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i,j1)%A3
					tn1(2)%imp(1)%nd%BR=tn1(1)%Tt(i,j1)%B13

				endif
								
				
				call set_bond_name(tn1(2)%imp(1)%nd%BR,'BB','l')
							 
				w1=contract(A11,['A1.r'],A22,['A2.l'])
				tn1(2)%imp(1)%nd%A=contract(w1,['A2.d'],A33,['A3.u']) 
				 
				tn1(2)%imp(1)%pos=next(1,:)
				tn1(2)%imp(1)%imp_stat=2
				
				 
				i2=i+1
				if(i2>n1) i2=1
				j2=j-1
				if(j2<1) j2=n1
				 
				a1i=0
				a3i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j2) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(2)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(2)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif
							 
		
				if(a1i==0) then
					A11=tn1(1)%Tt(i,j2)%A1
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i2,j)%A3
					tn1(2)%imp(2)%nd%BR=tn1(1)%Tt(i2,j)%B13
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i2,j2)%A4
					tn1(2)%imp(2)%nd%BD=tn1(1)%Tt(i2,j2)%B24
				endif


				call set_bond_name(tn1(2)%imp(2)%nd%BR,'BB','l')
				call set_bond_name(tn1(2)%imp(2)%nd%BD,'BB','u')
								 
				 
				w1=contract(A44,['A4.r'],A33,['A3.l'])
				tn1(2)%imp(2)%pos=next(2,:)
				tn1(2)%imp(2)%nd%A=contract(w1,['A4.u'],A11,['A1.d'])
				tn1(2)%imp(2)%imp_stat=2
				
                n_imp=2
                 
				if(lth>0) then
					
					  
                    do i0=1,lth
						 
						if(tn1(1)%imp(i0)%imp_stat==1) then
				 
				 
							call inh_imp_pos(tn1(1)%imp(i0)%pos(1),tn1(1)%imp(i0)%pos(2),next,'o',n1)
				 
                            
							do j0=1,2
					 
								if(.not. any(tn1(2)%imp%pos(1)==next(j0,1).and.tn1(2)%imp%pos(2)==next(j0,2))) then
									n_imp=n_imp+1
						 
									!if(n_imp>lth+4) then
									!	stop 'error at inh_imp: seg fault'
									!endif
							 
									tn1(2)%imp(n_imp)%pos=next(j0,:) 
						 
							 
									i1=next(j0,1)
									if(mod(i1,2)==0) then
										j1=2*next(j0,2)
									else
										j1=2*next(j0,2)-1
									endif
									 
									i2=i1+1
									if(i2>n1) i2=1
									j2=j1+1
									if(j2>n1) j2=1
								
									a1i=0
									a2i=0
									a3i=0
									a4i=0
							
									do k=1,lth
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
											A11=tn1(1)%imp(k)%nd%A1
											a1i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j2) then
											A22=tn1(1)%imp(k)%nd%A2
											a2i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
											A33=tn1(1)%imp(k)%nd%A3
											tn1(2)%imp(n_imp)%nd%BR=tn1(1)%imp(k)%nd%B13
											a3i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j1) then
											A44=tn1(1)%imp(k)%nd%A4
											tn1(2)%imp(n_imp)%nd%BD=tn1(1)%imp(k)%nd%B24
											a4i=1
										endif
								 
								 
										if(k==lth) then
											if(a1i==0) then
												A11=tn1(1)%Tt(i1,j1)%A1
											endif
											if(a2i==0) then
												A22=tn1(1)%Tt(i1,j2)%A2
											endif
											if(a3i==0) then
												A33=tn1(1)%Tt(i2,j2)%A3
												tn1(2)%imp(n_imp)%nd%BR=tn1(1)%Tt(i2,j2)%B13
											endif
											if(a4i==0) then
												A44=tn1(1)%Tt(i2,j1)%A4
												tn1(2)%imp(n_imp)%nd%BD=tn1(1)%Tt(i2,j1)%B24
											endif
										endif
										
										 
									enddo
							 
									call contract4to1(A11,A22,A33,A44,tn1(2)%imp(n_imp)%nd)
									 
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BD,'BB','d')
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BR,'BB','r')
								
						 
									tn1(2)%imp(n_imp)%imp_stat=1
									 
								endif
						  
							enddo
							  
                        endif
                    enddo
                endif
                 
                tn1(2)%num_imp=n_imp
                    
				    
				    
				name1=tn1(2)%imp(1)%nd%A%outName() 
				 
				call tn1(2)%imp(1)%nd%A%setName('A1.s','de1.l')
				call tn1(2)%imp(1)%nd%A%setName('A3.l','de1.r')
				call tn1(2)%imp(1)%nd%A%setName('A1.d','de1.u')
				call tn1(2)%imp(1)%nd%A%setName('A2.s','A4.u')
				call tn1(2)%imp(1)%nd%A%setName('A3.s','A4.r')
				 
				d1=tn1(2)%imp(1)%nd%A%dim('de1.r')*tn1(2)%imp(1)%nd%A%dim('de1.l')*tn1(2)%imp(1)%nd%A%dim('de1.u')
				d2=tn1(2)%imp(1)%nd%A%dim('A4.u')*tn1(2)%imp(1)%nd%A%dim('A4.r')
				d0=min(d1,d2,Dc)
				 
				USV=tn1(2)%imp(1)%nd%A%SVDTensor('de1','A4',d0)
				 
				call tn1(2)%imp(1)%nd%B24%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(1)%nd%B24%eye()
				 
				do i1=1,d0
					
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(1)%nd%B24%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				USV(2)=eye(USV(2))
				tn1(2)%imp(1)%nd%A2=USV(1)*USV(2)
				tn1(2)%imp(1)%nd%A4=USV(2)*USV(3)
				call tn1(2)%imp(1)%nd%A2%setName(tn1(2)%imp(1)%nd%A2%getRank(),'de1.s')
				call tn1(2)%imp(1)%nd%A4%setName(1,'A4.s')
				do i1=1,5
					call tn1(2)%imp(1)%nd%A%setName(i1,name1(i1))
				enddo
				 
				!write(1,*) 'ok7'
				!call tn1(2)%imp(1)%nd%A4%write(1)
				!call flush(1)
				tn1(2)%imp(1)%nd%A4=absorb_bond_rank3(tn1(2)%imp(1)%nd%A4,tn1(2)%imp(1)%nd%BR,'r')
				call tn1(2)%imp(1)%nd%A4%setName('A4')
				!write(1,*) 'ok8'
				!call tn1(2)%imp(1)%nd%A4%write(1)
				!call flush(1)
				 
				do i1=1,5
					call tn1(2)%imp(1)%nd%A%setName(i1,name1(i1))
				enddo

				    
				name2=tn1(2)%imp(2)%nd%A%outName() 
				 
                call tn1(2)%imp(2)%nd%A%setName('A1.r','de2.l')
				call tn1(2)%imp(2)%nd%A%setName('A3.u','de2.d')
				call tn1(2)%imp(2)%nd%A%setName('A1.s','de2.u')
				call tn1(2)%imp(2)%nd%A%setName('A4.s','A1.d')
                call tn1(2)%imp(2)%nd%A%setName('A3.s','A1.r')

				 
				d1=tn1(2)%imp(2)%nd%A%dim('de2.u')*tn1(2)%imp(2)%nd%A%dim('de2.l')*tn1(2)%imp(2)%nd%A%dim('de2.d')
				d2=tn1(2)%imp(2)%nd%A%dim('A1.r')*tn1(2)%imp(2)%nd%A%dim('A1.d')
				d0=min(d1,d2,Dc)
				 
				USV=tn1(2)%imp(2)%nd%A%SVDTensor('A1','de2',d0)
				 
				call tn1(2)%imp(2)%nd%B13%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(2)%nd%B13%eye()
				 
				do i1=1,d0
					
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(2)%nd%B13%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				USV(2)=eye(USV(2))
				tn1(2)%imp(2)%nd%A1=USV(1)*USV(2)
				tn1(2)%imp(2)%nd%A3=USV(2)*USV(3)
				call tn1(2)%imp(2)%nd%A1%setName(tn1(2)%imp(2)%nd%A1%getRank(),'A1.s')
				call tn1(2)%imp(2)%nd%A3%setName(1,'de2.s')
				
				!write(1,*) 'ok9'
				!call tn1(2)%imp(2)%nd%A1%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A1=absorb_bond_rank3(tn1(2)%imp(2)%nd%A1,tn1(2)%imp(2)%nd%BR,'r')
				call tn1(2)%imp(2)%nd%A1%setName('A1') 
				!write(1,*) 'ok10'
				!call tn1(2)%imp(2)%nd%A1%write(1)
				!call flush(1)
				 
				do i1=1,5
					call tn1(2)%imp(2)%nd%A%setName(i1,name2(i1))
                enddo
                 
				 
                if(n_imp>2) then
                     
 	                do i0=3,n_imp
    	                if(mod(tn1(2)%imp(i0)%pos(1),2)==0) then
        	                call svdA(tn1(2)%imp(i0)%nd)
            	        else
                	        call svdB(tn1(2)%imp(i0)%nd)
                    	endif
                    
                	enddo
                 
                endif
                 
                
                
                allocate(tn1(3)%imp(n1*n1/4))                     !impurity number of tn1(3) is no larger than n_imp+2 ???
                
                n_imp1=0
                 
                
                jj=j-1
                if(j==1) jj=n1
                 
                do i0=1,n_imp
                 
                    call inh_imp_pos(tn1(2)%imp(i0)%pos(1),tn1(2)%imp(i0)%pos(2),next,'e',n1)
                  
                    do j0=1,2
                         
                        if((.not. any(tn1(3)%imp%pos(1)==next(j0,1).and.tn1(3)%imp%pos(2)==next(j0,2))).and.&
                        & (.not. (next(j0,1)==i/2.and. next(j0,2)==jj/2))) then
                             
                            n_imp1=n_imp1+1
                        
                            tn1(3)%imp(n_imp1)%pos=next(j0,:) 
						 
                            i1=2*next(j0,1)-1
                            j1=next(j0,2)
									 
                            i2=i1-1  
                			if(i2==0) i2=n1
                             
						    j2=j1+1
                            if(j2>n1/2) j2=1
								
                			a1i=0
			    			a2i=0
                            a3i=0
            		    	a4i=0
							
						    do k=1,n_imp
                                if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                				    A11=tn1(2)%imp(k)%nd%A1
        							a1i=1
                                endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
    		    					A22=tn1(2)%imp(k)%nd%A2
									tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%imp(k)%nd%B24
                                    a2i=1
            					endif
    							if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                                    A33=tn1(2)%imp(k)%nd%A3
									tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%imp(k)%nd%B13
                                    a3i=1
                            	endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
            						A44=tn1(2)%imp(k)%nd%A4
    								a4i=1
                                endif
								 
								 
                        		if(k==n_imp) then
                					if(a1i==0) then
        								A11=tn1(2)%Tt(i2,j1)%A1
                                    endif
                                    if(a2i==0) then
                            			A22=tn1(2)%Tt(i1,j2)%A2
										tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%Tt(i1,j2)%B24
                    				endif
            						if(a3i==0) then
    									A33=tn1(2)%Tt(i1+1,j1)%A3
										tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%Tt(i1+1,j1)%B13
                                    endif
                            		if(a4i==0) then
                    					A44=tn1(2)%Tt(i1,j1)%A4
            						endif
                                endif
										 
                            enddo
                         
                			call contract4to1(A11,A22,A33,A44,tn1(3)%imp(n_imp1)%nd)
								
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.u','T'+next(j0,1)+'_'+next(j0,2)+'.r')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.l','T'+next(j0,1)+'_'+next(j0,2)+'.u')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.d','T'+next(j0,1)+'_'+next(j0,2)+'.l')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.r','T'+next(j0,1)+'_'+next(j0,2)+'.d')
						 
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BD,'T'+next(j0,1)+'_'+next(j0,2),'u')
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BR,'T'+next(j0,1)+'_'+next(j0,2),'l')
						 
        					tn1(3)%imp(n_imp1)%imp_stat=1
									 
                        endif
						  
                    enddo

                enddo
                
                tn1(3)%num_imp=n_imp1
                 

                nd1=contract_with_defect(tn1(3:2*l1-1),i/2,jj/2,l1-1)
                
                
                i1=i-1
                j1=jj/2
									 
                i2=i1-1  
    			if(i2==0) i2=n1
                             
                j2=j1+1
                if(j2>n1/2) j2=1
								
                a1i=0
    	    	a4i=0
							
                do k=1,n_imp
                    if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                        A11=tn1(2)%imp(k)%nd%A1
            			a1i=1
                    endif

                    if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
        				A44=tn1(2)%imp(k)%nd%A4
                        a4i=1
                    endif
        					 
								 
                    if(k==n_imp) then
        				if(a1i==0) then
                            A11=tn1(2)%Tt(i2,j1)%A1
                        endif

                		if(a4i==0) then
                            A44=tn1(2)%Tt(i1,j1)%A4
                		endif
                    endif
										 
                enddo
                         
				BBRR=tn1(2)%imp(1)%nd%B24
				call set_bond_name(BBRR,'nabla','r')
				BBDD=tn1(2)%imp(2)%nd%B13
				call set_bond_name(BBDD,'nabla','d')
				 

                w1=contract(nd1%A,['nabla.r'],BBRR,['nabla.l'])
				w1=contract(w1,['nabla.d'],BBDD,['nabla.u'])
				 
                w1=contract(w1,['nabla.l'],A44,['A4.s'])
				 
				call w1%setName('A4.u','w1.u1')
				call w1%setName('nabla.u','w1.u2')

				w2=contract(w1,['w1.u1','w1.u2'],A11,['A1.d','A1.s'])
				 
				call w2%setName('A4.r','w2.r1')
				call w2%setName('nabla.d','w2.d2')

				w3=contract(w2,['w2.r1','w2.d2'],tn1(2)%imp(2)%nd%A3,['de2.u','de2.s'])
				 
				call w3%setName('A1.r','w3.r1')
				call w3%setName('nabla.r','w3.r2')

				nabla%A=contract(w3,['w3.r1','w3.r2'],tn1(2)%imp(1)%nd%A2,['de1.l','de1.s'])
				
				call nabla%A%setName('de1.r','nabla.r') 
				call nabla%A%setName('de2.l','nabla.l') 
				call nabla%A%setName('de2.d','nabla.d') 
				call nabla%A%setName('de1.u','nabla.u') 
                
                
				 
                !end of (mod(i,2)==0) .and. (mod(j,2)==1)
				 
            else                                               
				!The case (mod(i,2)==1) .and. mod(j,2)==0) 
				!write(1,*) 'ok23'
				!call flush(1)
    			i1=i-1
				if(i1==0) i1=n1
				j1=j+1
                if(j1>n1) j1=1

				
				 
							
				a1i=0
				a2i=0
				a3i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j1) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(1)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
								 
				enddo
				 
				endif
							 

				if(a1i==0) then
					A11=tn1(1)%Tt(i1,j)%A1
				endif
				if(a2i==0) then
					A22=tn1(1)%Tt(i1,j1)%A2
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i,j1)%A3
					tn1(2)%imp(1)%nd%BR=tn1(1)%Tt(i,j1)%B13
				endif
				 
				call set_bond_name(tn1(2)%imp(1)%nd%BR,'BB','l')
								 
							 
				w1=contract(A11,['A1.r'],A22,['A2.l'])
				tn1(2)%imp(1)%pos=next(1,:)
				tn1(2)%imp(1)%nd%A=contract(w1,['A2.d'],A33,['A3.u'])
				tn1(2)%imp(1)%imp_stat=2
				
				i2=i+1
				if(i2>n1) i2=1
				j2=j-1
				if(j2<1) j2=n1
				 
				a1i=0
				a3i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j2) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(2)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(2)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif
							 
		
				if(a1i==0) then
					A11=tn1(1)%Tt(i,j2)%A1
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i2,j)%A3
					tn1(2)%imp(2)%nd%BR=tn1(1)%Tt(i2,j)%B13
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i2,j2)%A4
					tn1(2)%imp(2)%nd%BD=tn1(1)%Tt(i2,j2)%B24
				endif

				call set_bond_name(tn1(2)%imp(2)%nd%BD,'BB','u')
				call set_bond_name(tn1(2)%imp(2)%nd%BR,'BB','l')
								 
				 
				w1=contract(A44,['A4.r'],A33,['A3.l'])
				tn1(2)%imp(2)%pos=next(2,:)
				tn1(2)%imp(2)%nd%A=contract(w1,['A4.u'],A11,['A1.d'])
				tn1(2)%imp(2)%imp_stat=2
				
                n_imp=2
                 
				if(lth>0) then
					
					  
                    do i0=1,lth
						 
						if(tn1(1)%imp(i0)%imp_stat==1) then
				 
							call inh_imp_pos(tn1(1)%imp(i0)%pos(1),tn1(1)%imp(i0)%pos(2),next,'o',n1)
				 
                            
							do j0=1,2
					 
								if(.not. any(tn1(2)%imp%pos(1)==next(j0,1).and.tn1(2)%imp%pos(2)==next(j0,2))) then
									n_imp=n_imp+1
						 
									!if(n_imp>lth+4) then
									!	stop 'error at inh_imp: seg fault'
									!endif
							 
									tn1(2)%imp(n_imp)%pos=next(j0,:) 
						 
							 
									i1=next(j0,1)
									if(mod(i1,2)==0) then
										j1=2*next(j0,2)
									else
										j1=2*next(j0,2)-1
									endif
									 
									i2=i1+1
									if(i2>n1) i2=1
									j2=j1+1
									if(j2>n1) j2=1
								
									a1i=0
									a2i=0
									a3i=0
									a4i=0
							
									do k=1,lth
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
											A11=tn1(1)%imp(k)%nd%A1
											a1i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j2) then
											A22=tn1(1)%imp(k)%nd%A2
											a2i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
											A33=tn1(1)%imp(k)%nd%A3
											tn1(2)%imp(n_imp)%nd%BR=tn1(1)%imp(k)%nd%B13
											a3i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j1) then
											A44=tn1(1)%imp(k)%nd%A4
											tn1(2)%imp(n_imp)%nd%BD=tn1(1)%imp(k)%nd%B24
											a4i=1
										endif
								 
								 
										if(k==lth) then
											if(a1i==0) then
												A11=tn1(1)%Tt(i1,j1)%A1
											endif
											if(a2i==0) then
												A22=tn1(1)%Tt(i1,j2)%A2
											endif
											if(a3i==0) then
												A33=tn1(1)%Tt(i2,j2)%A3
												tn1(2)%imp(n_imp)%nd%BR=tn1(1)%Tt(i2,j2)%B13
											endif
											if(a4i==0) then
												A44=tn1(1)%Tt(i2,j1)%A4
												tn1(2)%imp(n_imp)%nd%BD=tn1(1)%Tt(i2,j1)%B24
											endif
										endif
										 
										 
									enddo
							 
									call contract4to1(A11,A22,A33,A44,tn1(2)%imp(n_imp)%nd)
									 
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BD,'BB','u')
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BR,'BB','l')
								 
						 
									tn1(2)%imp(n_imp)%imp_stat=1
									 
								endif
						  
							enddo
							  
                        endif
                    enddo
                endif
                 
                tn1(2)%num_imp=n_imp
                    
				    
				    
				name1=tn1(2)%imp(1)%nd%A%outName() 
				 
				call tn1(2)%imp(1)%nd%A%setName('A3.l','de1.r')
				call tn1(2)%imp(1)%nd%A%setName('A1.d','de1.u')
				call tn1(2)%imp(1)%nd%A%setName('A3.s','de1.d')
				call tn1(2)%imp(1)%nd%A%setName('A1.s','A3.l')
				call tn1(2)%imp(1)%nd%A%setName('A2.s','A3.u')
				 
				d1=tn1(2)%imp(1)%nd%A%dim('de1.r')*tn1(2)%imp(1)%nd%A%dim('de1.d')*tn1(2)%imp(1)%nd%A%dim('de1.u')
				d2=tn1(2)%imp(1)%nd%A%dim('A3.u')*tn1(2)%imp(1)%nd%A%dim('A3.l')
				d0=min(d1,d2,Dc)
				 
				USV=tn1(2)%imp(1)%nd%A%SVDTensor('de1','A3',d0)
				 
				call tn1(2)%imp(1)%nd%B13%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(1)%nd%B13%eye()
				do i1=1,d0
					 
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(1)%nd%B13%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				USV(2)=eye(USV(2))
				tn1(2)%imp(1)%nd%A1=USV(1)*USV(2)
				tn1(2)%imp(1)%nd%A3=USV(2)*USV(3)
				call tn1(2)%imp(1)%nd%A1%setName(tn1(2)%imp(1)%nd%A1%getRank(),'de1.s')
				call tn1(2)%imp(1)%nd%A3%setName(1,'A3.s')
				
				!write(1,*) 'ok17'
				!call tn1(2)%imp(1)%nd%A1%write(1)
				!call flush(1)
				tn1(2)%imp(1)%nd%A1=contract(tn1(2)%imp(1)%nd%A1,'de1.d',tn1(2)%imp(1)%nd%BR,tn1(2)%imp(1)%nd%BR%getName('r'))
				call tn1(2)%imp(1)%nd%A1%setName(tn1(2)%imp(1)%nd%BR%getName('l'),'de1.d')
				!write(1,*) 'ok18'
				!call tn1(2)%imp(1)%nd%A1%write(1)
				!call flush(1)
				 
				do i1=1,5
					call tn1(2)%imp(1)%nd%A%setName(i1,name1(i1))
				enddo
				    
				 
				 
				name2=tn1(2)%imp(2)%nd%A%outName() 
				 
                call tn1(2)%imp(2)%nd%A%setName('A3.s','de2.r')
                call tn1(2)%imp(2)%nd%A%setName('A1.r','de2.l')
				call tn1(2)%imp(2)%nd%A%setName('A3.u','de2.d')
				call tn1(2)%imp(2)%nd%A%setName('A1.s','A2.l')
				call tn1(2)%imp(2)%nd%A%setName('A4.s','A2.d')

				 
				d1=tn1(2)%imp(2)%nd%A%dim('de2.l')*tn1(2)%imp(2)%nd%A%dim('de2.r')*tn1(2)%imp(2)%nd%A%dim('de2.d')
				d2=tn1(2)%imp(2)%nd%A%dim('A2.l')*tn1(2)%imp(2)%nd%A%dim('A2.d')
				d0=min(d1,d2,Dc)
				 
				USV=tn1(2)%imp(2)%nd%A%SVDTensor('A2','de2',d0)
				 
				call tn1(2)%imp(2)%nd%B24%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(2)%nd%B24%eye()
				 
				do i1=1,d0
					
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(2)%nd%B24%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				USV(2)=eye(USV(2))
				tn1(2)%imp(2)%nd%A2=USV(1)*USV(2)
				tn1(2)%imp(2)%nd%A4=USV(2)*USV(3)
				call tn1(2)%imp(2)%nd%A2%setName(tn1(2)%imp(2)%nd%A2%getRank(),'A2.s')
				call tn1(2)%imp(2)%nd%A4%setName(1,'de2.s')
				
                
				tn1(2)%imp(2)%nd%A4=contract(tn1(2)%imp(2)%nd%A4,'de2.r',tn1(2)%imp(2)%nd%BR,tn1(2)%imp(2)%nd%BR%getName('l'))
				call tn1(2)%imp(2)%nd%A4%setName('de2')
				 
				!write(1,*) 'ok11'
				!call tn1(2)%imp(2)%nd%A2%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A2=absorb_bond_rank3(tn1(2)%imp(2)%nd%A2,tn1(2)%imp(2)%nd%BD,'d')
				call tn1(2)%imp(2)%nd%A2%setName('A2')

				!write(1,*) 'ok12'
				!call tn1(2)%imp(2)%nd%A2%write(1)
				!call flush(1)
				 
				do i1=1,5 
					call tn1(2)%imp(2)%nd%A%setName(i1,name2(i1))
                enddo
				 
				 
				 
                if(n_imp>2) then
                     
                	do i0=3,n_imp
	                    if(mod(tn1(2)%imp(i0)%pos(1),2)==0) then
	                        call svdA(tn1(2)%imp(i0)%nd)
    	                else
        	                call svdB(tn1(2)%imp(i0)%nd)
            	        endif
                    
                	enddo
                 
                endif
                 
                
                
                allocate(tn1(3)%imp(n1*n1/4))                     !impurity number of tn1(3) is no larger than n_imp+2 ???
                
                n_imp1=0
                 
                
                do i0=1,n_imp
                 
                    call inh_imp_pos(tn1(2)%imp(i0)%pos(1),tn1(2)%imp(i0)%pos(2),next,'e',n1)
                  
                    do j0=1,2
                         
                        if((.not. any(tn1(3)%imp%pos(1)==next(j0,1).and.tn1(3)%imp%pos(2)==next(j0,2))).and.&
                        & (.not. (next(j0,1)==(i+1)/2.and. next(j0,2)==j/2))) then
                             
                            n_imp1=n_imp1+1
                        
                            tn1(3)%imp(n_imp1)%pos=next(j0,:) 
						 
                            i1=2*next(j0,1)-1
                            j1=next(j0,2)
									 
                            i2=i1-1  
							if(i2==0) i2=n1
                             
						    j2=j1+1
                            if(j2>n1/2) j2=1
								
                			a1i=0
			    			a2i=0
                            a3i=0
            		    	a4i=0
							
						    do k=1,n_imp
                                if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                				    A11=tn1(2)%imp(k)%nd%A1
        							a1i=1
                                endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
    		    					A22=tn1(2)%imp(k)%nd%A2
									tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%imp(k)%nd%B24
                                    a2i=1
            					endif
    							if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                                    A33=tn1(2)%imp(k)%nd%A3
									tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%imp(k)%nd%B13
                                    a3i=1
                            	endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
            						A44=tn1(2)%imp(k)%nd%A4
    								a4i=1
                                endif
								 
								 
                        		if(k==n_imp) then
                					if(a1i==0) then
        								A11=tn1(2)%Tt(i2,j1)%A1
                                    endif
                                    if(a2i==0) then
                            			A22=tn1(2)%Tt(i1,j2)%A2
										tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%Tt(i1,j2)%B24
                    				endif
            						if(a3i==0) then
    									A33=tn1(2)%Tt(i1+1,j1)%A3
										tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%Tt(i1+1,j1)%B13
                                    endif
                            		if(a4i==0) then
                    					A44=tn1(2)%Tt(i1,j1)%A4
            						endif
                                endif
										 
                            enddo
                         
                			call contract4to1(A11,A22,A33,A44,tn1(3)%imp(n_imp1)%nd)
								
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.u','T'+next(j0,1)+'_'+next(j0,2)+'.r')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.l','T'+next(j0,1)+'_'+next(j0,2)+'.u')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.d','T'+next(j0,1)+'_'+next(j0,2)+'.l')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.r','T'+next(j0,1)+'_'+next(j0,2)+'.d') 
							 
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BD,'T'+next(j0,1)+'_'+next(j0,2),'u')
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BR,'T'+next(j0,1)+'_'+next(j0,2),'l')
							 
						 
						 
        					tn1(3)%imp(n_imp1)%imp_stat=1
									 
                        endif
						  
                    enddo

                enddo
                
                tn1(3)%num_imp=n_imp1
                 
                
                nd1=contract_with_defect(tn1(3:2*l1-1),(i+1)/2,j/2,l1-1)
                
                i1=i
                j1=j/2
									 
                i2=i1-1  
    			if(i2==0) i2=n1
                             
                j2=j1+1
                if(j2>n1/2) j2=1
								
                a2i=0
                a3i=0

							
                do k=1,n_imp

                    if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
        				A22=tn1(2)%imp(k)%nd%A2
						BBRR=tn1(2)%imp(k)%nd%B24
                        a2i=1
            		endif
					if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                        A33=tn1(2)%imp(k)%nd%A3
						BBDD=tn1(2)%imp(k)%nd%B13
                        a3i=1
                	endif

								 
                    if(k==n_imp) then

                        if(a2i==0) then
                			A22=tn1(2)%Tt(i1,j2)%A2
							BBRR=tn1(2)%Tt(i1,j2)%B24
                        endif
                        if(a3i==0) then
            				A33=tn1(2)%Tt(i1+1,j1)%A3
							BBDD=tn1(2)%Tt(i1+1,j1)%B13
                        endif

                    endif
										 
                enddo
				 
				call set_bond_name(BBRR,'nabla','r')
				call set_bond_name(BBDD,'nabla','d')


                w1=contract(nd1%A,['nabla.r'],BBRR,['nabla.l'])
				w1=contract(w1,['nabla.d'],BBDD,['nabla.u'])
				 
				w1=contract(w1,['nabla.r'],A22,['A2.s'])
				 
				call w1%setName('A2.d','w1.d1')
				call w1%setName('nabla.d','w1.d2')

				w2=contract(w1,['w1.d1','w1.d2'],A33,['A3.u','A3.s'])
				 
				call w2%setName('A3.l','w2.l1')
				call w2%setName('nabla.l','w2.l2')

				w3=contract(w2,['w2.l1','w2.l2'],tn1(2)%imp(2)%nd%A4,['de2.r','de2.s'])
				 
				call w3%setName('A2.l','w3.l1')
				call w3%setName('nabla.u','w3.u2')

				nabla%A=contract(w3,['w3.l1','w3.u2'],tn1(2)%imp(1)%nd%A1,['de1.d','de1.s'])
				
				call nabla%A%setName('de1.r','nabla.r') 
				call nabla%A%setName('de2.l','nabla.l') 
				call nabla%A%setName('de2.d','nabla.d') 
				call nabla%A%setName('de1.u','nabla.u') 
                
                

            endif
            
			call nabla%A%permute(['nabla.l','nabla.r','nabla.u','nabla.d']) 
			 
            do i1=2,2*l1-1
                if(allocated(tn1(i1)%imp)) then
                    deallocate(tn1(i1)%imp)
                endif
                
            enddo
            

		endif
		 

	end function
	  

	 
	subroutine move_tn(tn1,tn2,i,j)
	!move a tensor or a defect at given position to (2,2) and do the same to others
		type(tn) :: tn1,tn2
		integer :: n1,n2
		integer,intent(in) :: i,j
		integer :: i1,j1,i2,j2,i3,j3
		 
		if(tn1%tn_stat==0) then
			stop 'error at move!'
		endif
		 
		n1=size(tn1%Tt,1)
		n2=size(tn1%Tt,2)
		if(.not. (n1==n2)) then
			stop 'error in size(tn1%Tt) at move'
		endif
		 
		if(allocated(tn2%Tt)) then
			deallocate(tn2%Tt)
		endif
		 
		allocate(tn2%Tt(n1,n1))
		
		do i1=1,n1
			do j1=1,n1
				 
				i3=i+i1-2 
				if(i3>n1) i3=mod(i3,n1)
				if(i3==0) i3=n1
				 
				j3=j+j1-2 
				if(j3>n1) j3=mod(j3,n1)
				if(j3==0) j3=n1
				
				
				if(.not.((i1==2).and.(j1==2))) then
					tn2%Tt(i1,j1)=tn1%Tt(i3,j3)
					 
					call tn2%Tt(i1,j1)%A%setName(tn1%Tt(i3,j3)%A%getName('r'),'T'+i1+'_'+j1+'.r')
					call tn2%Tt(i1,j1)%A%setName(tn1%Tt(i3,j3)%A%getName('u'),'T'+i1+'_'+j1+'.u')
					call tn2%Tt(i1,j1)%A%setName(tn1%Tt(i3,j3)%A%getName('l'),'T'+i1+'_'+j1+'.l')
					call tn2%Tt(i1,j1)%A%setName(tn1%Tt(i3,j3)%A%getName('d'),'T'+i1+'_'+j1+'.d')
				endif
			enddo
		enddo
		tn2%tn_stat=1
	end subroutine
	 
	!end gradient part
	 
	 
	 
	 




end module
