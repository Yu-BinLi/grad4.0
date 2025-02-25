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
		 
		 
		 
		!if(spin%spin_cor_stat==0) then
			 
			 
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
			
			
			 
			!if(spin%spin_energy_stat==0) then
				do x1=1,n
					do x2=1,n 
						call Heis_energy_bound(spin,x1,x2,'x',ex)
						spin%spin_eg(x1,x2)%egx=ex
					enddo
				enddo 
			!endif
			 
			
			spin%Dx_r0=0.0d0
			spin%Dx_rr=0.0d0
			spin%Dzx_r0=0.0d0
			spin%Dzx_rr=0.0d0
			 
			do i=1,n/2
				do x1=1,n
					do x2=1,n 
							 
						x11=x1+i
						if(x11>n) x11=x11-n
						x22=x2+i
						if(x22>n) x22=x22-n
							 
						spin%Dx_r0(i)=spin%Dx_r0(i)+spin%spin_eg(x1,x2)%egx*spin%spin_eg(x1,x22)%egx
						spin%Dx_rr(i)=spin%Dx_rr(i)+spin%spin_eg(x1,x2)%egx*spin%spin_eg(x11,x22)%egx
							 
							 
						x33=x1+1
						if(x33>n) x33=1
						spin%Dzx_r0(i)=spin%Dzx_r0(i)+spin%s%ii([x1,x2])*spin%s%ii([x33,x2])*spin%spin_eg(x1,x22)%egx
						spin%Dzx_rr(i)=spin%Dzx_rr(i)+spin%s%ii([x1,x2])*spin%s%ii([x33,x2])*spin%spin_eg(x11,x22)%egx
							 
					enddo
				enddo  
			enddo
				
		!end if
		 
		 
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
		j2=j1+rj  
 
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
