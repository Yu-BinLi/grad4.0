module enumrate
    use TData_module
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	use stochastic_reconf
	implicit none
	 
	integer :: no_sample_enum
	!total No. samples
	integer :: no_sample_rank
	!No. samples of in specific processor
	integer :: lbd, ubd
	!lower and upper bound of spin series in each processor
	integer,allocatable :: recvcount(:)
	integer,allocatable :: displace(:)
	integer :: mpi_parameter_state = 0
	 
	 
	double precision,allocatable :: weight_sample(:)
	double precision,allocatable :: weight_sample_all(:)
	
	 
contains
	
	subroutine SR_enumrate()
		implicit none
		integer :: i, j, k
		type(Tensor) :: trial_sol(n, n)
		type(spinconfig) :: spin_th
		double precision :: r
		double precision,allocatable :: ip_sample(:)
		double precision,allocatable :: ip_sample_all(:)
		type(Tensor) :: v_out(n, n)
		type(Tensor) :: v_in(n, n)
		double precision :: ip_ave
		integer :: rr, uu, dd, ll
		type(Tensor) :: v_temp1(n, n), v_temp2(n, n)
		type(Tensor) :: v_temp1_all(n, n), v_temp2_all(n, n)
		double precision :: v_num(D, D, D, D)
		type(Tensor) :: res(n, n, no_sample), res_ave(n, n)
		type(Tensor) :: res_conj(n, n, no_sample), res_conj_ave(n, n)
		type(Tensor) :: OO_res_conj(n, n)
		double precision :: alpha, norm_res, norm_res_new, beta
		type(Tensor) :: r_temp1(n, n), r_temp2(n, n) 
		type(Tensor) :: r_temp1_all(n, n), r_temp2_all(n, n) 
		integer :: r1_state(n, n), r2_state(n, n)
		double precision :: ip_res_OO
		double precision :: variance
		double precision,allocatable :: E_sample(:)
		double precision,allocatable :: E_sample_all(:)
		integer :: nd
		double precision :: r_num(D, D, D, D)
		integer :: numproc, rank, ierr
		double precision :: weight_sum
		integer :: sr_step
		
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
		
		call set_output_cpu_info(0, numproc, ierr)
		call get_mc_series_enumrate(numproc, rank, ierr)
		
		!call Tin_init()
		
		 
		allocate(E_sample(no_sample_rank))
		allocate(ip_sample(no_sample_rank))
		allocate(weight_sample(no_sample_rank))
		 
		allocate(E_sample_all(no_sample_enum))
		allocate(ip_sample_all(no_sample_enum))
		allocate(weight_sample_all(no_sample_renum))
		 
		
		do sr_step = 1, step_sr
			 
			 
			 
			do i = 1, no_sample_rank
				 
				call spin_init_tensor(spin_sr_enum(i))
				call get_spin_weight(spin_sr_enum(i))
				call Heis_energy(spin_sr_enum(i)) 
				call get_gradient(spin_sr_enum(i))
				 
				E_sample(i) = spin_sr_enum(i)%spin_energy	
				weight_sample(i) = spin_sr_enum(i)%spin_weight ** 2
			enddo
			
			call mpi_barrier(mpi_comm_world, ierr)
			
			 
			!perform conjugate gradient by MC 
			 
			call mpi_gatherv(E_sample, no_sample_rank, MPI_DOUBLE, E_sample_all, recvcount, displace, MPI_DOUBLE,&
			& 0, mpi_comm_world, ierr)
			 
			call mpi_gatherv(weight_sample, no_sample_rank, MPI_DOUBLE, weight_sample_all, recvcount, displace, &
			&MPI_DOUBLE, 0, mpi_comm_world, ierr) 
			 
			
			 
			 
			if(rank == 0) then
				 
				weight_sum = sum(weight_sample_all)
				E_ave = dot_product(E_sample_all, weight_sample_all) / weight_sum
				 
				open(11, file = 'SR_E.dat', access = 'append')
				write(11, *) E_ave
				call flush(11)
				close(11)
			endif
			 
			call mpi_barrier(mpi_comm_world, ierr)
			call mpi_bcast(E_ave, 1, MPI_DOUBLE, 0, mpi_comm_world, ierr)
			call mpi_bcast(weight_sum, 1, MPI_DOUBLE, 0, mpi_comm_world, ierr)
			 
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
			
			do i = 1, no_sample_rank
				do k = 1, n
					do j = 1, n
						 
						if(spin_sr(i)%s%ii([j, k]) == 1) then
							 
							r_temp1(j, k) = r_temp1(j, k) + spin_sr_enum(i)%weight_gradient%Tt(j, k)%A *&
							& (spin_sr(i)%spin_energy - E_ave) * spin_sr_enum(i)%spin_weight
							!indeed to be ... / spin_sr(i)%spin_weight * spin_sr(i)%spin_weight ** 2
						else 
							 
							r_temp2(j, k) = r_temp2(j, k) + spin_sr_enum(i)%weight_gradient%Tt(j, k)%A *&
							& (spin_sr(i)%spin_energy - E_ave) * spin_sr_enum(i)%spin_weight
							 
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
					 
					 
					res_ave(j, k) = res_ave(j, k) / weight_sum
					 
				enddo
			enddo
			 
			 
			norm_res = 0.0d0
			do k = 1, n
				do j = 1, n
					norm_res = norm_res + res_ave(j, k)%dnorm2()
				enddo
			enddo
			norm_res = dsqrt(norm_res)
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
			 
			 
			do while(norm_res > err_sr)
				 
				do i = 1, no_sample_rank
					ip_sample(i) = inner_prod_sample(spin_sr_enum_enum(i), res_conj_ave)
				enddo
				call mpi_barrier(mpi_comm_world, ierr)
				
				call MPI_gatherv(ip_sample, no_sample_rank, MPI_DOUBLE, ip_sample_all, recvcount, displace, &
				&MPI_DOUBLE, 0, mpi_comm_world, ierr)
				
				
				ip_ave = dot_product(ip_sample_all, weight_sample_all) / weight_sum
				call mpi_barrier(mpi_comm_world, ierr)
				call mpi_bcast(ip_ave, 1, MPI_DOUBLE, 0, mpi_comm_world, ierr)
				
				
				v_num = 0.0d0
				do k = 1, n
					do j = 1, n
						v_temp1(j, k) = v_num
						v_temp2(j, k) = v_num
					enddo
				enddo
				
				
				do i = 1, no_sample_rank
					do k = 1, n
						do j = 1, n
							
							if(spin_sr(i)%s%ii([j, k]) == 1) then
								v_temp1(j, k) = v_temp1(j, k) + spin_sr_enum(i)%weight_gradient%Tt(j, k)%A *&
								& (ip_sample(i) - ip_ave) * spin_sr_enum(i)%spin_weight
							else
								v_temp2(j, k) = v_temp2(j, k) + spin_sr_enum(i)%weight_gradient%Tt(j, k)%A *&
								& (ip_sample(i) - ip_ave) * spin_sr_enum(i)%spin_weight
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
										
										call OO_res_conj(j, k)%setValue([1, ll, rr, uu, dd], &
										&v_temp1_all(j, k)%di([ll, rr, uu, dd]))
										call OO_res_conj(j, k)%setValue([2, ll, rr, uu, dd], &
										&v_temp2_all(j, k)%di([ll, rr, uu, dd]))
										
									enddo
								enddo
							enddo
						enddo
						 
						OO_res_conj(j, k) = OO_res_conj(j, k) / weight_sum
						OO_res_conj(j, k) = OO_res_conj(j, k) - delta_diag * res_conj_ave(j, k)
					enddo
				enddo
				
				 
				call mpi_barrier(mpi_comm_world, ierr)
		
				 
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
				norm_res_new = 0.0d0
				do k = 1, n
					do j = 1, n
						 
						norm_res_new = norm_res_new + res_ave(j, k)%dnorm2()
					enddo
				enddo
				 
				beta = norm_res_new / norm_res
				do k = 1, n
					do j = 1, n
						res_conj_ave(j, k) = res_ave(j, k)  + beta * res_conj_ave(j, k)
					enddo
				enddo
				 
				norm_res = norm_res_new
				
				 
				call mpi_barrier(mpi_comm_world, ierr)
				
			enddo
			 
			 
			do i = 1, n
				do j = 1, n
					Tin(j, i) = Tin(j, i) - step_length * trial_sol(j, i)
				enddo
			enddo

			
		enddo
		deallocate(E_sample)
		deallocate(ip_sample)
		deallocate(weight_sample)
		 
		deallocate(E_sample_all)
		deallocate(ip_sample_all)
		deallocate(weight_sample_all)
		call mpi_finalize(ierr)
	end subroutine
	
	 
	 
	 
	subroutine gradient_opti_enum()
		implicit none
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		
		double precision :: E,e1,w1,e1t,w1t
		type(Tensor) :: gradient(n,n), delta(n,n), cor_delta_en(n,n)
		type(Tensor) :: delta_t(n,n),cor_t(n,n)
		integer :: dims(5)
		
		integer :: summ

		integer :: numproc,ierr,rank
		
		!if(Tin_stat==0) then 
		!	call Tin_init() 
		!endif
		
		
		!r=out_and_set_seed()
		
		call mpi_init(ierr) 
		!write(333,*) 'ok1'
		
		call mpi_comm_size(MPI_comm_world,numproc,ierr)
		call mpi_comm_rank(mpi_comm_world,rank,ierr)
		
		call set_output_cpu_info(0,numproc,ierr)
		
		do i=1,step
			
			e1=0.0d0
			w1=0.0d0
			e1t=0.0d0
			w1t=0.0d0
			
			if(i<=30) then 
				d1=0.004
			else 
				d1=max(0.004*(0.93**(i-30)),0.0005)
			endif
			
				
			
			call ergo_grad(numproc,rank,e1,w1,delta,cor_delta_en)
			call mpi_barrier(mpi_comm_world,ierr)
			
			
			
			call MPI_ALLREDUCE(w1,w1t,1,MPI_DOUBLE,MPI_SUM,mpi_comm_world,ierr)
			call MPI_ALLREDUCE(e1,e1t,1,MPI_DOUBLE,MPI_SUM,mpi_comm_world,ierr)
			
			if(rank==0) then
				write(111,*) 'ok1'
			endif
			
			do k=1,n
				do l=1,n
				
					call MPI_Sum_Tensor(cor_delta_en(k,l),cor_t(k,l),ierr,mpi_comm_world)
					call MPI_Sum_Tensor(delta(k,l),delta_t(k,l),ierr,mpi_comm_world)
				
				enddo
			enddo
		
			E=e1t/w1t
			
			
			do k=1,n
				do l=1,n
					gradient(k,l)=(cor_t(k,l)/w1t-(delta_t(k,l)/w1t)*E)*2
				enddo
			enddo
		
		
			if(rank==0) then
				open(3,file='grad4x4m.txt',access='append')
				write(3,*) E
				close(3)
				
				
				!open(1,file='tensor.dat')
				!open(2,file='gradient.dat')
				!do k=1,n
				!	do l=1,n
				!		call Tin(k,l)%write(1)
				!		call gradient(k,l)%write(2)
				!	enddo
				!enddo
				
				!close(1)
				!close(2)
			endif
			
			do j=1,n
			do k=1,n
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
					call gradient(j,k)%deallocate()
				call delta(j,k)%deallocate()
				call cor_delta_en(j,k)%deallocate()
			enddo
			enddo
		
			call mpi_barrier(mpi_comm_world,ierr)
		enddo
		call mpi_finalize(ierr)
	end subroutine
		
	subroutine ergo_energy(numproc,rank,e1,w1)
		implicit none
		integer :: i,i1,j,j1,j2,k,l
		type(spinconfig) :: spin1
		double precision :: e1,w1
        !double precision :: ti,tf
        integer :: summ
		integer :: numproc,rank,ierr,n0
         
		e1=0.0d0
		w1=0.0d0
		 
		n0=2**(n*n)/numproc
		if(rank==numproc-1) then
			n0=n0+mod(2**(n*n),numproc)
		endif
		 
		do i=1,n0
			 
			 
			 
			 
			i1=i+rank*(2**(n*n))/numproc
			 
			 
			call spin1%s%allocate([n,n],'integer')
			if(mod(i1,2)==0) then
				call spin1%s%setValue([1,1],-1)
			else
				call spin1%s%setValue([1,1],1)
			endif
			 
			do j=2,n**2
				 
				j1=(j-1)/n+1
				j2=mod(j,n)
				if(j2==0) j2=n
				 
				i1=i1/2
				 
				if(mod(i1,2)==0) then
					call spin1%s%setValue([j1,j2],-1)
				else
					call spin1%s%setValue([j1,j2],1)
				endif
			
			 
            enddo
			
			spin1%spin_stat=1
			 
            summ=0
            do k=1,n
                do l=1,n
                    summ=summ+spin1%s%ii([k,l])
                enddo
            enddo
            
            if(summ==0) then
                !call cpu_time(ti)
			    call spin_init_tensor(spin1)
			 
    			call get_spin_weight(spin1) 
				 
				 
	    		call Heis_energy(spin1) 
			 
		    	e1=e1+spin1%spin_energy*(spin1%spin_weight)**2
			    w1=w1+spin1%spin_weight**2
				!call cpu_time(tf)
				!write(*,*) tf-ti
            endif
			 
			call spin_destory(spin1) 
             
		enddo
		 
		!E=e1/w1
	end subroutine
	
	subroutine ergo_grad(numproc,rank,e1,w1,delta,cor_delta_en)
		implicit none
		integer :: i,i1,j,j1,j2,k,l
        integer :: i00,i2,i3,i4
        double precision :: dt, dten
		type(spinconfig) :: spin1
		double precision :: E,e1,w1,e1t,w1t
        type(Tensor) :: delta(n,n), cor_delta_en(n,n)
		!type(Tensor) :: delta_t(n,n),cor_t(n,n)
        integer :: dims(5)
        
        integer :: summ

		integer :: numproc,ierr,rank,n0
         
		!call MPI_init(ierr)
		!call mpi_comm_size(MPI_comm_world,numproc,ierr)
		!call mpi_comm_rank(mpi_comm_world,rank,ierr)
		 
		!call set_output_cpu_info(0,numproc,ierr)
		
		n0=(2**(n*n))/numproc
		
		if(rank==numproc-1) then
			n0=n0+mod(2**(n*n),numproc)
		endif
		 
		e1=0.0d0
		w1=0.0d0
        
        dims=D
		dims(1)=2
		 
		do i=1,n
				 
			do j=1,n
				call delta(i,j)%allocate(dims,'real(kind=8)')
				call cor_delta_en(i,j)%allocate(dims,'real(kind=8)')
				!call gradient(i,j)%allocate(dims,'real(kind=8)')
				 
				do i00=1,2
					do i1=1,D
						do i2=1,D
							do i3=1,D
								do i4=1,D
									 
									!call gradient(i,j)%setValue([i00,i1,i2,i3,i4],0)
									call delta(i,j)%setValue([i00,i1,i2,i3,i4],0)
									call cor_delta_en(i,j)%setValue([i00,i1,i2,i3,i4],0)
									 
								enddo
							enddo
						enddo
					enddo
				enddo
				 
			enddo
		enddo
        
        
		do i=1,n0
			 
			if(rank==0) then
				open(1,file='messy.dat',access='append')
				write(1,*) i,n0
				call flush(1)
				close(1)
			endif 
			 
			 
			call spin1%s%allocate([n,n],'integer')
			 
			i1=i+rank*(2**(n*n))/(numproc)
		 
			if(mod(i1,2)==0) then
				call spin1%s%setValue([1,1],-1)
			else
				call spin1%s%setValue([1,1],1)
			endif
			 
			do j=2,n**2
				 
				j1=(j-1)/n+1
				j2=mod(j,n)
				if(j2==0) j2=n
				 
				i1=i1/2
				 
				if(mod(i1,2)==0) then
					call spin1%s%setValue([j1,j2],-1)
				else
					call spin1%s%setValue([j1,j2],1)
				endif
			
			 
            enddo
			 
			spin1%spin_stat=1
			 
            summ=0
			do k=1,n
			    do l=1,n
                    summ=summ+spin1%s%ii([k,l])
                enddo
            enddo
            
            if(summ==0) then
			    call spin_init_tensor(spin1)
			 
    			call get_spin_weight(spin1) 
	    		call Heis_energy(spin1) 
		    	call get_gradient(spin1)
			 
			    e1=e1+spin1%spin_energy*(spin1%spin_weight)**2
			    w1=w1+spin1%spin_weight**2
                
				!open(1,file='mess.dat')
				 
                do k=1,n
        	    do l=1,n
					
				!	call spin1%weight_gradient%Tt(k,l)%A%write(1)
				!	call flush(1)
					 
    				if(spin1%s%ii([k,l])==1) then
                        i00=1
                    else
                		i00=2
        		    endif
					 
    			    do i1=1,D
					    do i2=1,D
                            do i3=1,D
                    		    do i4=1,D
                				 
                                    dt=delta(k,l)%di([i00,i1,i2,i3,i4])+&
                            	    &spin1%weight_gradient%Tt(k,l)%A%di([i1,i2,i3,i4])*spin1%spin_weight
									 
                            		dten=cor_delta_en(k,l)%di([i00,i1,i2,i3,i4])+spin1%spin_energy*&
                        			&spin1%weight_gradient%Tt(k,l)%A%di([i1,i2,i3,i4])*spin1%spin_weight
									 
                    				call delta(k,l)%setValue([i00,i1,i2,i3,i4],dt)
                					call cor_delta_en(k,l)%setValue([i00,i1,i2,i3,i4],dten)
									 
        		    			enddo
    				    	enddo
                        enddo
                    enddo
					 
                enddo
                enddo
             
				!close(1) 
				 
            endif
			 
			call spin_destory(spin1) 
        enddo
       
		!call mpi_barrier(mpi_comm_world,ierr) 
		
		!call mpi_reduce(w1,w1t,1,MPI_REAL,MPI_sum,0,mpi_comm_world,ierr)
		!call mpi_reduce(e1,e1t,1,MPI_REAL,MPI_sum,0,mpi_comm_world,ierr)
		
		!do k=1,n
		!	do l=1,n
				 
		!		call MPI_Sum_Tensor(cor_delta_en(k,l),cor_t(k,l),ierr,mpi_comm_world)
		!		call MPI_Sum_Tensor(delta(k,l),delta_t(k,l),ierr,mpi_comm_world)
				 
		!	enddo
		!enddo
		
		!if(rank==0) then
		!	E=e1t/w1t
		!	do k=1,n
		!		do l=1,n
		!			gradient(k,l)=(cor_t(k,l)/w1t-(delta_t(k,l)/w1t)*E)*2
		!		enddo
	    !   enddo
        
             
		!	open(3,file='grad4x4m.txt',access='append')
		!	write(3,*) E
		!	close(3)
		!endif

		!call mpi_finalize(ierr)
	end subroutine
	 
	subroutine get_spin_series_enumrate(numproc, rank, ierr)
		!should be called in a parallel environment
		implicit none
		integer :: i, n0, i1, j, ix, iy
		integer,allocatable :: spin_binary(:, :) 
		!binary integers with equal number of 0 and 1
		integer :: no_0, counter
		integer :: numproc,ierr,rank
		integer :: spin_num(n * n)
		 
		n0 = 2 ** (n * n)
		 
		
		no_sample_enum = factorial(n * n) / (factorial(n * n / 2) * factorial(n * n / 2))
		allocate(spin_binary(no_sample_enum, n * n))
		 
		 
		counter = 0
		do i = 1, n0
			spin_num = -1
			i1 = i
			do j = 1, n * n
				if(mod(i1, 2) == 0) then
					spin_num(j) = 1
				endif
				i1 = i1 / 2
				if(i1 == 0) then
					exit
				endif
			enddo
			 
			 
			if(sum(spin_num) == 0) then
				 
				counter = counter + 1
				spin_binary(counter, :) = spin_num

				if(counter == no_sample_enum) then
					exit
				endif
			endif
			 
		enddo
		 
		!call mpi_init(ierr)
		!call mpi_comm_size(mpi_comm_world,numproc,ierr)
		!call mpi_comm_rank(mpi_comm_world,rank,ierr)
		 
		 
		if(mpi_parameter_state == 0) then
			call mpi_init_parameters(numproc, rank, ierr)
		endif
		 
		
		allocate(spin_sr_enum(no_sample_rank))
		do i = lbd, ubd
			 
			call spin_sr_enum(i - lbd + 1)%s%allocate([n, n], 'integer') 
			spin_sr_enum(i - lbd + 1)%s = reshape(spin_binary(i, :), [n, n])
			
		enddo
		 
		 
		 
		!call mpi_finalize(ierr)
		 
		 
	end subroutine

	subroutine mpi_init_parameters(numproc, rank, ierr)
		!init the lbd, ubd, no_sample_rank, recvcount
		implicit none
		integer :: numproc, rank, ierr
		 
		if(rank < mod(no_sample_enum, numproc)) then
			no_sample_rank = no_sample_enum / numproc + 1
			lbd = rank * no_sample_rank + 1
			
		else
			no_sample_rank = no_sample_enum / numproc 
			lbd = mod(no_sample_enum, numproc) * (no_sample_enum / numproc + 1) + &
			&(rank - mod(no_sample_enum, numproc)) * no_sample_rank + 1
		endif
		ubd = lbd + no_sample_rank - 1
		 
		allocate(recvcount(numproc))
		call mpi_gather(no_sample_rank, 1, MPI_INT, recvcount, 1, MPI_INI, 0, mpi_comm_world, ierr)
		 
		
		allocate(displace(numproc))
		call mpi_gather(lbd, 1, MPI_INT, displace, 1, MPI_INI, 0, mpi_comm_world, ierr)
		 
		mpi_parameter_state = 1
	end subroutine
	 
	recursive integer function factorial(k) result(fac)
		implicit none
		integer :: k
		if((k == 1) .or. (k == 0)) then
			fac = 1
		else
			fac = k * factorial(k - 1)
		endif
	end function
end module
