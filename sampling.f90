module sampling
	!core of sampling
    use TData_module
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	implicit none
	 
    
    integer,parameter :: nc=n*n*20
	integer,parameter :: n_thermalize=nc
	!thermalization steps of the 1st step of grad
	integer, parameter :: n_thermalize2 = n * n * 5
	!thermalization steps after the 1st step of grad
	integer,parameter :: n_ind = 300
    
	integer,parameter :: nt_grad=n_ind*n*n
    integer,parameter :: nt=n_ind*n*n
     
	!type(Tensor) :: spin_thermal
	!integer :: spin_thermal_stat=0  !label if spin_thermal has an effective value

	
contains
	
	 
	subroutine thermalize_sz0(spin, spin_thermal)
		!thermalize to get a equilibrium markov chain
		implicit none
		type(spinconfig) :: spin1,spin
		type(Tensor), optional :: spin_thermal
		integer :: i
		
		if(.not. (present(spin_thermal))) then
			 
			call spin_init_random(spin) 
			
			 
			call get_spin_weight(spin)
			call get_channel(spin)
			do i=1,n_thermalize
					
				call mc_step_sz0(spin,spin1)
				
				spin=spin1
				call spin_destory(spin1)
			enddo
			 
		else
			 
			spin%s = spin_thermal
			spin%spin_stat=1
			call spin_init_tensor(spin)
			call get_spin_weight(spin)
			call get_channel(spin)
			do i = 1, n_thermalize2
				call mc_step_sz0(spin, spin1)
				spin = spin1
				call spin_destory(spin1)
			enddo
		endif
		 
		 
	end subroutine
    
    subroutine mc_step_sz0(spin,spin1)
        !used at the sampling part, determine the next 'spin1' from 'spin' by flip a spin pair 
         
        implicit none
        type(spinconfig) :: spin
        type(spinconfig) :: spin1
        integer :: i1,j1,i2,j2,i1p,j1p,j1t
        double precision :: r,r1
		double precision :: p
        character(len=1) :: ch
        integer :: s1
		integer :: i0
		 
        if(spin%spin_stat==0) then
            stop 'error_at_mc_step!'
        endif
		 
		if(spin%Tensor(1)%tn_stat==0) then
			call spin_init_tensor(spin)
			call get_spin_weight(spin)
		endif
         
        do while(.not.(spin1%spin_stat==1))
            r=randomnumber()
            i1=int(r*n)+1
            j1=mod(int(r*n**2)+1,n)
            if(j1==0) j1=n
            r1=randomnumber()
            if(r1>=0.5d0) then
                ch='x'
                                
                i2=i1
                j2=j1+1
                if(j2>n) j2=1
                 
            else
                ch='y'
                
                j2=j1
                i2=i1+1
                if(i2>n) i2=1
                 
            endif
            if(spin%s%ii([i1,j1])+spin%s%ii([i2,j2])==0) then
                call spin_flip_pair(spin,spin1,i1,j1,ch)
            endif
                
        enddo 
		 
        call get_channel(spin1)
		 
		i0=0
		 
        p=((spin1%spin_weight)**2*spin%spin_channel)/((spin%spin_weight)**2*spin1%spin_channel)
		 
        if(p<1) then
            r=randomnumber()
            if(r>=p) then
                spin1=spin
				i0=1
            endif
        endif
		
		if(i0==0) then
			!if accept the new spin configuration
			do i1=1,2*l-1
				call ist_imp(spin1%Tensor(i1))
			enddo
		endif
            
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
