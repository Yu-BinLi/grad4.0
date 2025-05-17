module energy_compute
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
	
	subroutine compute_energy_read_init()
		!use the last sample as initial sample to get a new MC sequence.
		implicit none
		character(len=30):: file_name
		integer :: file_id 
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		double precision :: E,w1,e1t,w1t,variance
		integer :: dims(5)
		type(eg_site) :: en_t(n,n),en_t1(n,n)
		double precision,allocatable :: E_sample(:)
		type(spinconfig):: spin
		double precision,allocatable :: e1(:), E0(:) 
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
		
		nd = n_ind * numproc
		allocate(e1(n_ind))
		allocate(E_sample(nd))
		
		
		call mpi_barrier(mpi_comm_world,ierr) 
		
		call sampling_energy_sz0(rank,e1,en_t,spin)
		
		call mpi_barrier(mpi_comm_world,ierr)
		call MPI_GATHER(e1,n_ind,MPI_DOUBLE,E_sample,n_ind,MPI_DOUBLE,0,mpi_comm_world,ierr)		 
		
		 
		do k=1,n
			do l=1,n
				 
				 
				call MPI_sum_eg(en_t(k,l),en_t1(k,l),ierr)
				
				
				en_t1(k,l)%egx=en_t1(k,l)%egx/nd
				en_t1(k,l)%egy=en_t1(k,l)%egy/nd
				en_t1(k,l)%egz=en_t1(k,l)%egz/nd
				en_t1(k,l)%egw=en_t1(k,l)%egw/nd
				 
			enddo
		enddo
		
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
			!!!!!!
			 
			 

		endif
		
		deallocate(E_sample)
		if(allocated(e1)) then
			deallocate(e1)
		endif
		
		
		call mpi_barrier(mpi_comm_world,ierr)

		call mpi_finalize(ierr)
		
	end subroutine

    subroutine compute_energy_read()
		implicit none
		character(len=30):: file_name
		integer :: file_id 
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		double precision :: E,w1,e1t,w1t,variance
        integer :: dims(5)
		type(eg_site) :: en_t(n,n),en_t1(n,n)
		double precision,allocatable :: E_sample(:), e1(:)
		type(spinconfig) :: spin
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
		read(file_id,*) no_sample_read_en
		 
		
		!calculate all the energies from the files
		allocate(e1(no_sample_read_en))
		
		nd = no_sample_read_en * numproc
		allocate(E_sample(nd))


		
		do i = 1, no_sample_read_en
			
			call s_temp%read(file_id)
			 
			if(i == 1) then
				spin%s = s_temp
				spin%spin_stat = 1
				call spin_init_tensor(spin)
			else
				call spin_flip_to_target(spin,s_temp)
			endif
				
			call Heis_energy(spin)
			
			e1(i)=spin%spin_energy
			
			
			do k=1,n
				do l=1,n
					
					en_t(k,l)%egx=en_t(k,l)%egx+spin%spin_eg(k,l)%egx 
					en_t(k,l)%egy=en_t(k,l)%egy+spin%spin_eg(k,l)%egy 
					en_t(k,l)%egz=en_t(k,l)%egz+spin%spin_eg(k,l)%egz 
					en_t(k,l)%egw=en_t(k,l)%egw+spin%spin_eg(k,l)%egw 
					
				enddo
			enddo
				
			!call spin_destory(spin)
			
		enddo
		close(file_id)
			
		 
		do k=1,n
			do l=1,n
					
				call MPI_sum_eg(en_t(k,l),en_t1(k,l),ierr)
				
				en_t1(k,l)%egx=en_t1(k,l)%egx/nd
				en_t1(k,l)%egy=en_t1(k,l)%egy/nd
				en_t1(k,l)%egz=en_t1(k,l)%egz/nd
				en_t1(k,l)%egw=en_t1(k,l)%egw/nd
					
			enddo
		enddo
			
		call MPI_GATHER(e1,no_sample_read_en,MPI_DOUBLE,E_sample,no_sample_read_en,MPI_DOUBLE,0,mpi_comm_world,ierr)
		 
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
		call mpi_barrier(mpi_comm_world,ierr)
		call mpi_finalize(ierr)
		
	end subroutine
     
	 
    subroutine compute_energy()
        !compute energy by sampling
		implicit none
		integer :: i,j,k,i0,i1,i2,i3,i4,l
		double precision :: d1,r,t1
		integer :: sgn
		integer :: nd	
		double precision :: E,w1,e1t,w1t,variance
        integer :: dims(5)
		type(eg_site) :: en_t(n,n),en_t1(n,n)
		double precision,allocatable :: E_sample(:)
		double precision,allocatable :: e1(:)
        integer :: summ
		integer :: numproc,ierr,rank
		type(spinconfig) ::spin
		 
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
		allocate(E_sample(nd))
		allocate(e1(n_ind))
		
			 
		e1=0.0d0
		E_sample=0.0d0
		
		 
			
		call sampling_energy_sz0(rank,e1,en_t)
		call mpi_barrier(mpi_comm_world,ierr)
		call MPI_GATHER(e1,n_ind,MPI_DOUBLE,E_sample,n_ind,MPI_DOUBLE,0,mpi_comm_world,ierr)		 
		
		 
		do k=1,n
			do l=1,n
				 
				 
				call MPI_sum_eg(en_t(k,l),en_t1(k,l),ierr)
				
				
				en_t1(k,l)%egx=en_t1(k,l)%egx/nd
				en_t1(k,l)%egy=en_t1(k,l)%egy/nd
				en_t1(k,l)%egz=en_t1(k,l)%egz/nd
				en_t1(k,l)%egw=en_t1(k,l)%egw/nd
				 
			enddo
		enddo
		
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
			!!!!!!
			 
			 

		endif
		
		deallocate(E_sample)
		if(allocated(e1)) then
			deallocate(e1)
		endif
		
		
		call mpi_barrier(mpi_comm_world,ierr)

		call mpi_finalize(ierr)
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
		type(spinconfig) :: spin,spin1
		type(spinconfig),optional :: spin_in
		integer :: file_id
		integer :: i,i0,rank,j,k,l
		double precision :: Ex(n_ind),Ey(n_ind),Ez(n_ind),Ew(n_ind)
		double precision,allocatable :: E0(:)
		double precision :: r
        type(eg_site) :: en_t(n,n)
		integer ::x
		 
		 
		 
        do i=1,n
			do j=1,n
				
				en_t(i,j)%egx=0.0d0
				en_t(i,j)%egy=0.0d0
				en_t(i,j)%egz=0.0d0
				en_t(i,j)%egw=0.0d0
				 
			enddo
		enddo 
         
		file_id=2*rank*rank
		open(file_id,file='en_output_rank'+rank+'.txt')
        write(file_id,*) n_ind
         
		if(.not.(allocated(E0))) then
			allocate(E0(n_ind))
		endif
		 
		E0=0.0d0 
		 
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
			open(1,file='out_en.txt',access='append')
			write(1,*) spin%spin_energy!spin%spin_energy_stat
			call flush(1)
			close(1)
			call spin%s%write(file_id)
			 
			call flush(file_id)
			  
            
			
		enddo
        
		close(file_id)
         
    end subroutine
	 
	  
    !energy of a single sample
	subroutine Heis_energy(spin)
		!calculate the energy of the heisenberg hamiltonian, also calculate the values of eigen quantities
		implicit none
		type(spinconfig) :: spin
		double precision :: ex,ey,ez,ew,ea,eb,ec,ed
		double precision :: Ex1,Ey1,Ez1,Ew1,Ea1,Eb1,Ec1,Ed1
		integer :: x1,x2,x3,x4
		integer :: x11,x22,x33,x44
		  
		 
		!if(spin%spin_energy_stat==0) then
			 
			Ex1=0.0d0
			Ey1=0.0d0
			Ez1=0.0d0
			Ew1=0.0d0
		 
			Ea1=0.0d0
			Eb1=0.0d0
			Ec1=0.0d0
			Ed1=0.0d0

		 
			do x1=1,n
				do x2=1,n
				
					if(mod(x1+x2,2)==0) then
						x11=x1+1
						if(x11>n) x11=1
						x22=x2+1
						if(x22>n) x22=1
						call Heis_energy_bound(spin,x1,x2,'x',ex)
						call Heis_energy_bound(spin,x1,x22,'y',ey)
						call Heis_energy_bound(spin,x11,x2,'x',ez)
						call Heis_energy_bound(spin,x1,x2,'y',ew)
						Ex1=Ex1+ex
						Ey1=Ey1+ey
						Ez1=Ez1+ez
						Ew1=Ew1+ew
						
						if(J222>1e-7) then
							call Heis_energy_bound(spin,x1,x2,'w',ea)
							call Heis_energy_bound(spin,x1,x22,'z',eb)
							call Heis_energy_bound(spin,x1,x22,'w',ec)
						 
							x33=x22+1
							if(x33>n) x33=1
							call Heis_energy_bound(spin,x1,x33,'z',ed)
						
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
			spin%spin_energy_y=Ey1/(n**2/2)
			spin%spin_energy_z=Ez1/(n**2/2)
			spin%spin_energy_w=Ew1/(n**2/2)
			spin%spin_energy=(spin%spin_energy_x+spin%spin_energy_y+spin%spin_energy_z&
			&+spin%spin_energy_w)/2+(J222*(Ea1+Eb1+Ec1+Ed1)/(n**2/2))/2
		 
			!spin%spin_energy_stat=1
		!endif 
		  
		call eigen_quant(spin)
		
	end subroutine
	 
     
     
	subroutine Heis_energy_bound(spin,i1,j1,ch,E)
		implicit none
		type(spinconfig) :: spin
		integer,intent(in) :: i1,j1
		integer :: i2,j2
		character(len=1),intent(in) :: ch
		type(spinconfig) :: spin1
		double precision :: E,e1
    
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
			 
			call spin_flip_pair(spin,spin1,i1,j1,ch)
			  
			E=E+e1*spin1%spin_weight/spin%spin_weight
			 
			call spin_destory(spin1)
		endif
		 	 
		E=E/4.0d0
	end subroutine
	 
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
				spin%Sz_r0(i) = ((spin%Sz_r0(i) * 3.0d0) / 4.0d0) / (n * n)
				spin%Sz_rr(i) = ((spin%Sz_rr(i) * 3.0d0) / 4.0d0) / (n * n)
			enddo
			 
			 
			spin%Ez=0.0d0
			do x1=1,n
				do x2=1,n
					x11=x1+1
					if(x11>n) x11=1
					x22=x2+1
					if(x22>n) x22=1
					 
					spin%Ez=spin%Ez+dble(spin%s%ii([x1,x2])*spin%s%ii([x1,x22]))
					spin%Ez=spin%Ez+dble(spin%s%ii([x1,x2])*spin%s%ii([x11,x2]))
					spin%Ez=spin%Ez+dble(spin%s%ii([x1,x2])*spin%s%ii([x11,x22]))*j222
					spin%Ez=spin%Ez+dble(spin%s%ii([x11,x2])*spin%s%ii([x1,x22]))*j222
				enddo
			enddo
			spin%Ez = ((spin%Ez * 3.0d0) / 4.0d0) / (n * n) 
		
			
		!endif
		 
	 
	end subroutine
	 
	!end eigen quantities  
endmodule
