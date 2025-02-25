module str_fac
    use TData_module
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	use sampling
	use grad_op_mc
	implicit none
	 
	type(Tensor) :: T_gen(n,n)
	integer :: T_gen_stat=0
	 
	double precision,parameter :: momentum1=4.0d0*datan(1.0d0)/2          !datan(1.0d0)=\pi/4
	double precision,parameter :: momentum2=4.0d0*datan(1.0d0)
	 
contains
	 
	 subroutine generating_func()
		 implicit none
		 integer :: i,j,k,i0,i1,i2,i3,i4,l
		 double precision :: d1,r,t1
		 integer :: sgn
		 integer :: nd	
		 double precision :: E,w1,e1t,w1t,variance,wo,wot
		 integer :: dims(5)
		 double precision,allocatable :: wo_sample(:)
		 type(spinconfig),allocatable :: spin_sample(:)
		 double precision,allocatable :: wo0(:)
		 integer :: summ
		 integer :: numproc,ierr,rank
		  
		 !if(Tin_stat==0) then 
		!	 call Tin_init() 
		 !endif
		
		 if(T_gen_stat==0) then
			 call set_generating_tensors()
		 endif
		 
		 r=out_and_set_seed()
		 
		 call mpi_init(ierr) 
		 
		 call mpi_comm_size(MPI_comm_world,numproc,ierr)
		 call mpi_comm_rank(mpi_comm_world,rank,ierr)
		 
		 do i=1,rank*nt*3
			 r=randomnumber()
		 enddo
		  
		 allocate(wo_sample(n_ind*numproc))
		  
		 call mpi_barrier(mpi_comm_world,ierr)
		  
		 call set_output_cpu_info(0,numproc,ierr)
		  
		  
		 nd=n_ind*numproc
		 
		 allocate(wo0(n_ind))
		 
			  
				  
		 
			 
		 call sampling_gen_func_sz0(rank,wo0)
		 call mpi_barrier(mpi_comm_world,ierr)
		 call MPI_GATHER(wo0,n_ind,MPI_DOUBLE,wo_sample,n_ind,MPI_DOUBLE,0,mpi_comm_world,ierr)
		 !call MPI_ALLREDUCE(e1,e1t,1,MPI_DOUBLE,MPI_SUM,mpi_comm_world,ierr)
		  
		 
		  
		 
		 wot=sum(wo_sample)/nd
		  
		 !calculate the variance of energy
		 variance=0.0d0
		 do k=1,n_ind*numproc
			 variance=variance+(wo_sample(k)-wot)**2.0d0
		 enddo
		 variance=dsqrt(variance/(nd*(nd-1)))
			  
		 
		 
		 if(rank==0) then
			 open(3,file='str_fac_out.txt',access='append')
			 write(3,*) wot
			 close(3)
			  
			  
			 open(44,file='var.txt',access='append')
			 write(44,*) variance
			 close(44)
			  
			  
			 close(444)
			 !!!!!!
			  
			  

		 endif
		 
		 deallocate(wo_sample)
		 if(allocated(wo0)) then
			 deallocate(wo0)
		 endif
		 
		 
		 call mpi_barrier(mpi_comm_world,ierr)

		 call mpi_finalize(ierr)
	 end subroutine
	 
	
	subroutine sampling_gen_func_sz0(rank,wo0,spin_in)
		!wo=(wave function with operator acted)/(wave function)
		implicit none
		type(spinconfig) :: spin,spin1
		type(spinconfig),optional :: spin_in
		integer :: file_id
		integer :: i,i0,rank,j,k,i00
		double precision,allocatable :: wo0(:)
		double precision :: r
		integer ::x
		integer :: i1,j1,i2,j2 
		type(spinconfig) :: spin_gen
		integer :: n1,n2
		 
		 
         
		!file_id=2*rank*rank
		!open(file_id,file='output_rank'+rank+'.txt')

         
		if(.not.(allocated(wo0))) then
			allocate(wo0(n_ind))
		endif
		 
		wo0=0.0d0 
		 
		!thermalize
		if(present(spin_in)) then
			spin=spin_in
		else
			call thermalize_sz0(spin)
		endif
		 
		do i0=1,n_ind
			
			if(i0>1) then
				do i=1,n**2/2
					call mc_step_sz0(spin,spin1)
					spin=spin1
					call spin_destory(spin1)
				enddo
			endif
			
			if(i0==1) then
				spin_gen%s=spin%s
				spin_gen%spin_stat=1
				do i=1,2*l-1
					
					if(mod(i,2)==0) then
						n1=n/(2**(i/2-1))
						n2=n1/2
						allocate(spin_gen%Tensor(i)%Tt(n1,n2))
					else 
						n1=n/(2**((i-1)/2))
						n2=n1
                 
						allocate(spin_gen%Tensor(i)%Tt(n1,n2))
					endif
				end do
				
				do i1=1,n
					do j1=1,n
						if(spin_gen%s%ii([i1,j1])==1) then
							spin_gen%Tensor(1)%Tt(i1,j1)%A=T_gen(i1,j1)%subTensor('T'+i1+'_'+j1+'.phy',1)
						else
							spin_gen%Tensor(1)%Tt(i1,j1)%A=T_gen(i1,j1)%subTensor('T'+i1+'_'+j1+'.phy',2)
						endif
						call init_bond(spin_gen%Tensor(1)%Tt(i1,j1)%BR,'T'+i1+'_'+j1,'l',D)
						call init_bond(spin_gen%Tensor(1)%Tt(i1,j1)%BD,'T'+i1+'_'+j1,'u',D)
					enddo
				enddo
				 
				spin_gen%Tensor(1)%tn_stat=1
				 
				call get_spin_weight(spin_gen)
			else  
				if(.not.(allocated(spin_gen%Tensor(1)%imp))) then 
					 
					allocate(spin_gen%Tensor(1)%imp(n*n))
				endif
				 
				call spin_flip_to_target(spin_gen,spin%s,T_gen)
				
				call spin_wf_with_imp(spin_gen)
				 
				
				do i1=1,2*l-1
					call ist_imp(spin_gen%Tensor(i1))
				enddo
				
				
			endif
			 
			wo0(i0)=(spin_gen%spin_weight)/(spin%spin_weight) 
            
			open(rank*100,file='output'+rank+'.txt',access='append')
			write(rank*100,*) wo0(i0)
			close(rank*100)
                
                
			!call spin_write(spin,file_id)
			!call flush(file_id)
			  
            
		enddo
        
		!close(file_id)
	end subroutine
         
	 
	 
	  
	subroutine set_generating_tensors()
		implicit none
		type(Tensor) ::SL(n,n)
		type(Tensor) :: SL_ABCD
		double precision :: Id(2,2),O(2,2)
		integer :: i,j
		double precision :: lam
		integer :: x1,y1
		 
		x1=1
		y1=1
		 
		lam=0.01d0
		 
		Id=0.0d0
		Id(1,1)=1.0d0
		Id(2,2)=1.0d0
		 
		O=0.0d0      !O=Sx,Sy,Sz,etc.
		O(1,2)=1.0d0
		O(2,1)=1.0d0
		 
		 
		!SL_ABCD=dcos(momentum1*x1+momentum2*y1)*O
		SL_ABCD=dsin(momentum1*x1+momentum2*y1)*O
		do i=1,n
			do j=1,n
				!SL(i,j)=Id+lam*dcos(momentum1*i+momentum2*j)*O
				SL(i,j)=Id+lam*dsin(momentum1*i+momentum2*j)*O
				if((i==x1).and.(j==y1)) then
					SL(x1,y1)=contract(SL(x1,y1),1,SL_ABCD,2)
				endif
				 
				call SL(i,j)%setName(1,'T'+i+'_'+j+'.phy')
				call SL(i,j)%setName(2,'T'+i+'_'+j+'.phy1')
				T_gen(i,j)=contract(SL(i,j),SL(i,j)%getName('phy1'),Tin(i,j),Tin(i,j)%getName('phy'))
			enddo
		enddo 
		 
		T_gen_stat=1
		 

	end subroutine
	 
end module
