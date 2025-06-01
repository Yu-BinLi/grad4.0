module init
    use datas
    use core
	use impurity_op
    use Tensor_type
    use Dimension_typede
    implicit none
     
contains
    


	subroutine Tin_init_read_uni()
		implicit none
		integer :: i,j
		type(Tensor):: T11,T12,T21,T22
		character(len=50) :: filename
		 
		filename='tps8x8.dat'
		 
		open(1,file=filename)
		call T11%read(1)
		call T12%read(1)
		call T21%read(1)
		call T22%read(1)
		close(1)
		 
		do i=1,n
			do j=1,n
				 
				if(mod(i,2)==1.and. mod(j,2)==1) then
					Tin(i,j)=T11
					 
				else if(mod(i,2)==1.and. mod(j,2)==0) then
					Tin(i,j)=T12
					 
				else if(mod(i,2)==0 .and. mod(j,2)==1) then
					Tin(i,j)=T21
					 
				else
					Tin(i,j)=T22
				endif
				 
				call Tin(i,j)%setName('T'+i+'_'+j)
				call Tin(i,j)%permute([Tin(i,j)%getName('phy'),Tin(i,j)%getName('l'),Tin(i,j)%getName('r'),Tin(i,j)%getName('u'),&
				&Tin(i,j)%getName('d')])
			enddo
		enddo
		
		Tin_stat=1
	end subroutine

	subroutine Tin_init()
		implicit none
		integer :: i,j
		character(len=50):: filename
		filename='tps8x8.dat'
		 
		open(1,file=filename) 
		 
		do j=1,n
			do i=1,n
				 
				!open(222,file='mess.dat',access='append')
				!write(222,*) i,j
				!call flush(222)
				!close(222)
				 
				call Tin(i,j)%read(1)
				call Tin(i,j)%permute([Tin(i,j)%getName('phy'),Tin(i,j)%getName('l'),Tin(i,j)%getName('r'),Tin(i,j)%getName('u'),&
				&Tin(i,j)%getName('d')])
				 
				!call Tin(i,j)%write(777)
			enddo
		enddo
		 
		
		close(1)
		 
		Tin_stat=1
	end subroutine
	
     
    
	subroutine Tin_init_extend_bond()
		implicit none
		integer :: p, i, j, k, l, m, n
		character(len=50):: filename
        type(Tensor) :: T_temp
        integer :: dims(5), dims_in(5)
        character(len = 15) :: name(5)
        double precision :: elem
		filename='tps8x8.dat'
		 
        dims = D 
        dims(1) = 2
         
		open(1,file=filename) 
		 
		do j=1,n
			do i=1,n
				 

				 
				call T_temp%read(1)
                dims_in = T_temp%dim()
                name = T_temp%outName()
                 
                call Tin(i,j)%allocate(dims,'real(kind=8)')
                
                do k = 1, D
                    do l = 1, D 
                        do m = 1, D 
                            do n = 1, D 
                                do p = 1, 2 
                                     
                                    if((n <= dims_in(2)) .and. (m <= dims_in(3)) .and. (l <= dims_in(4)) .and. &
                                    &(k <= dims_in(5))) then
                                        elem = T_temp%di([p, n, m, l, k])
                                    else
                                        elem = 0.0d0
                                    endif
                                     
                                    call Tin(i, j)%setValue([p, n, m, l, k], elem)
                                     
                                enddo
                            enddo
                        enddo
                    enddo
                enddo     
                     
                do k = 1, 5
                    call Tin(i, j)%setName(k, name(k))
                enddo
				call Tin(i,j)%permute([Tin(i,j)%getName('phy'),Tin(i,j)%getName('l'),Tin(i,j)%getName('r'),Tin(i,j)%getName('u'),&
				&Tin(i,j)%getName('d')])
				 
				
			enddo
		enddo
		 
		
		close(1)
		 
		Tin_stat=1
	end subroutine
     
     
    subroutine Tin_init_extend()
        implicit none
		integer :: i,j
		character(len=50):: filename
        integer, parameter :: n_in = n / 2
        integer :: n_block
        type(Tensor) :: Tin_read(n_in, n_in)
		filename='tps8x8.dat'
		 
		open(1,file=filename) 
		 
		do j=1,n_in
			do i=1,n_in
				 
				 
				call Tin_read(i,j)%read(1)
				call Tin_read(i,j)%permute([Tin_read(i,j)%getName('phy'),Tin_read(i,j)%getName('l'),Tin_read(i,j)%getName('r'),&
                &Tin_read(i,j)%getName('u'), Tin_read(i,j)%getName('d')])
				 
			
			enddo   
		enddo
		 
		
		close(1)
         
        n_block = n / n_in
         
        do j=1,n_block
            do i=1,n_block
                Tin(((i - 1) * n_in + 1) : (i * n_in), ((j - 1) * n_in + 1) : (j * n_in)) = Tin_read
            enddo
        enddo
        do j=1,n
            do i=1,n
                call Tin(i,j)%setName('T'+i+'_'+j)
            enddo
        enddo
		Tin_stat=1
    end subroutine
	 
    subroutine Tin_init_uni()
        implicit none
        integer :: yd,yl,yu,yr,i,j,k
        double precision :: TA(2,D,D,D,D),TB(2,D,D,D,D)
        integer :: dims(5)
        dims=D
        dims(1)=2
        open(1,file="tps.dat")
        
        do i=1,2
            do yd=1,D
                do yl=1,D
                    do yu=1,D
                        do yr=1,D
                            read(1,*) TA(i,yl,yr,yu,yd)
                        end do
                    end do
                end do
            end do
        end do


        do i=1,2
            do yd=1,D
                do yl=1,D
                    do yu=1,D
                        do yr=1,D
                            read(1,*) TB(i,yl,yr,yu,yd)
                        end do
                    end do
                end do
            end do
        end do
    
        close(1)

        do i=1,n
        do j=1,n
        
            call Tin(i,j)%allocate(dims,'real(kind=8)')
             
            do k=1,2
                do yd=1,D
                    do yl=1,D
                        do yu=1,D
                            do yr=1,D
                                !if(((yd>D) .or.(yl>D)).or.((yu>D).or.(yr>D))) then
                                !    call Tin(i,j)%setValue([k,yl,yr,yu,yd],0)
                                !else


									if(mod(i+j,2)==0) then
										call Tin(i,j)%setValue([k,yl,yr,yu,yd],TA(k,yl,yr,yu,yd))
									else
										call Tin(i,j)%setValue([k,yl,yr,yu,yd],TB(k,yl,yr,yu,yd)) 
									endif

                                !endif
                            end do
                        end do
                    end do
                end do
            end do

            call Tin(i,j)%setName(1,'T'+i+'_'+j+'.phy')
            call Tin(i,j)%setName(2,'T'+i+'_'+j+'.l')
            call Tin(i,j)%setName(3,'T'+i+'_'+j+'.r')
            call Tin(i,j)%setName(4,'T'+i+'_'+j+'.u')
            call Tin(i,j)%setName(5,'T'+i+'_'+j+'.d')

        end do
        end do
         
        Tin_stat=1
    end subroutine
     
	subroutine spin_init_tensor(spin)
		implicit none
		type(spinconfig) :: spin
		integer ::i,n1,n2,j
		
		if(spin%spin_stat==0) then
			stop 'error_at_init_tensor'
		endif 
		
        do i=1,2*l-1
            if(mod(i,2)==0) then
                n1=n/(2**(i/2-1))
                n2=n1/2
                 
                if(allocated(spin%Tensor(i)%Tt)) then
                    deallocate(spin%Tensor(i)%Tt)
                    spin%Tensor(i)%tn_stat = 0
                endif
                allocate(spin%Tensor(i)%Tt(n1,n2))
            else 
                n1=n/(2**((i-1)/2))
                n2=n1
                 
                if(allocated(spin%Tensor(i)%Tt)) then
                    deallocate(spin%Tensor(i)%Tt)
                    spin%Tensor(i)%tn_stat = 0
                endif
                allocate(spin%Tensor(i)%Tt(n1,n2))
            endif
        end do
        
        
         
        do i=1,n
            do j=1,n
				 
                if(spin%s%ii([i,j])==1) then
                    spin%Tensor(1)%Tt(i,j)%A=Tin(i,j)%subTensor('T'+i+'_'+j+'.phy',1)
                else 
                    spin%Tensor(1)%Tt(i,j)%A=Tin(i,j)%subTensor('T'+i+'_'+j+'.phy',2)
                endif
				 
				call init_bond(spin%Tensor(1)%Tt(i,j)%BR,'T'+i+'_'+j,'l',D)
				call init_bond(spin%Tensor(1)%Tt(i,j)%BD,'T'+i+'_'+j,'u',D)
            enddo
        end do
        spin%Tensor(1)%tn_stat=1
		 
		 
    end subroutine
     
	 
    subroutine spin_init_random(spin)
        implicit none
        type(spinconfig) :: spin
        integer :: i,n1,n2,j
		 
        call random_spin_sz0(spin%s)
        spin%spin_stat=1
        
		call spin_init_tensor(spin)
		 
         
    end subroutine
     
    subroutine spin_flip_pair(spin,spin1,i1,j1,ch,i22,j22)
	    !flip a pair, using operations on the impurities to contract the new tn
        implicit none
        type(spinconfig) :: spin,spin1
        integer,intent(in):: i1,j1
		integer,optional :: i22,j22
        character(len=1),optional :: ch
        integer :: i2,j2
		integer :: s1,s2
        integer :: i,n1,n2,j,i11
		integer :: i1p,i2p,j1p,j2p,j1a,j1b,j1c
		integer :: k1,k2
		type(Tensor) :: w(base,base),w1,w2,w3,w22,w33,ww,w4,USV(3)
		integer :: iw
		type(node) :: last_layer(base,base)
		type(node):: wi(3,2),w11,w12,w21
		double precision :: temp
        double precision :: weight
        
		 
        if(spin%spin_stat==0) then
            stop 'error_at_pair_flip!'
        endif
         
             
        spin1%s=spin%s
		 
        do i=1,2*l-1
            if(mod(i,2)==0) then
                n1=n/(2**(i/2-1))
                n2=n1/2
            else 
                n1=n/(2**((i-1)/2))
                n2=n1
            endif
			
            if(.not. allocated(spin1%Tensor(i)%Tt)) then
	            allocate(spin1%Tensor(i)%Tt(n1,n2))
			endif
			 
			if(spin%Tensor(i)%tn_stat==1) then
				spin1%Tensor(i)%Tt=spin%Tensor(i)%Tt
				spin1%Tensor(i)%tn_stat=1
			else
				stop 'error at flip pair: tensor not allocated'
			endif
			 
        end do
       
		if(allocated(spin1%Tensor(1)%imp)) then
			deallocate(spin1%Tensor(1)%imp)
		endif
		 
		allocate(spin1%Tensor(1)%imp(2))
		spin1%Tensor(1)%num_imp=2 
		 
		if(present(ch)) then 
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
				if(j2==0) j2=n
			else	 
				stop 'error at flip pair: character err'
			endif
		elseif((present(i22)).and.(present(j22)))then
			i2=i22
			j2=j22
		else
			stop 'error at flip pair: i2 j2 not input'
		endif
		 
        s1=spin1%s%ii([i1,j1])
		s2=spin1%s%ii([i2,j2])
        call spin1%s%setValue([i1,j1],(-1)*s1)
        call spin1%s%setValue([i2,j2],(-1)*s2)
                     
        spin1%spin_stat=1
                      
		spin1%Tensor(1)%imp(1)%pos=[i1,j1]
        if(spin1%s%ii([i1,j1])==1) then
			spin1%Tensor(1)%imp(1)%nd%A=Tin(i1,j1)%subTensor('T'+i1+'_'+j1+'.phy',1)
        else
			spin1%Tensor(1)%imp(1)%nd%A=Tin(i1,j1)%subTensor('T'+i1+'_'+j1+'.phy',2)
        endif
		spin1%Tensor(1)%imp(1)%imp_stat=1
		call init_bond(spin1%Tensor(1)%imp(1)%nd%BR,'T'+i1+'_'+j1,'l',D)
		call init_bond(spin1%Tensor(1)%imp(1)%nd%BD,'T'+i1+'_'+j1,'u',D)
		 
		 
		spin1%Tensor(1)%imp(2)%pos=[i2,j2]
        if(spin1%s%ii([i2,j2])==1) then
			spin1%Tensor(1)%imp(2)%nd%A=Tin(i2,j2)%subTensor('T'+i2+'_'+j2+'.phy',1)
        else
			spin1%Tensor(1)%imp(2)%nd%A=Tin(i2,j2)%subTensor('T'+i2+'_'+j2+'.phy',2)
        endif
		spin1%Tensor(1)%imp(2)%imp_stat=1
		 
		call init_bond(spin1%Tensor(1)%imp(2)%nd%BR,'T'+i2+'_'+j2,'l',D)
		call init_bond(spin1%Tensor(1)%imp(2)%nd%BD,'T'+i2+'_'+j2,'u',D)
		 
        call spin_wf_with_imp(spin1)
		
    end subroutine

     
    subroutine spin_flip_one(spin,spin1,i1,j1)
	    !flip a pair, using operations on the impurities to contract the new tn
        implicit none
        type(spinconfig) :: spin,spin1
        integer,intent(in):: i1,j1
		integer :: s1,s2
        integer :: i,n1,n2,j,i11
		integer :: i1p,i2p,j1p,j2p,j1a,j1b,j1c
		integer :: k1,k2
		type(Tensor) :: w(2,2),w1,w2,w3
		integer :: iw
		 
        if(spin%spin_stat==0) then
            stop 'error_at_pair_flip!'
        endif
         
             
        spin1%s=spin%s
		 
        do i=1,2*l-1
            if(mod(i,2)==0) then
                n1=n/(2**(i/2-1))
                n2=n1/2
            else 
                n1=n/(2**((i-1)/2))
                n2=n1
            endif
			 
            if(.not. allocated(spin1%Tensor(i)%Tt)) then
	            allocate(spin1%Tensor(i)%Tt(n1,n2))
			endif
			
			if(spin%Tensor(i)%tn_stat==1) then
				spin1%Tensor(i)%Tt=spin%Tensor(i)%Tt
				spin1%Tensor(i)%tn_stat=1
			else
				stop 'error at flip pair: tensor not allocated'
			endif
			 
        end do
       
		if(allocated(spin1%Tensor(1)%imp)) then
			deallocate(spin1%Tensor(1)%imp)
		endif
		 
		allocate(spin1%Tensor(1)%imp(1))
		spin1%Tensor(1)%num_imp=1
		 
		 
		 
        s1=spin1%s%ii([i1,j1])
		
        call spin1%s%setValue([i1,j1],(-1)*s1)
        
                     
        spin1%spin_stat=1
                      
		spin1%Tensor(1)%imp(1)%pos=[i1,j1]
        if(spin1%s%ii([i1,j1])==1) then
			spin1%Tensor(1)%imp(1)%nd%A=Tin(i1,j1)%subTensor('T'+i1+'_'+j1+'.phy',1)
        else
			spin1%Tensor(1)%imp(1)%nd%A=Tin(i1,j1)%subTensor('T'+i1+'_'+j1+'.phy',2)
        endif
		spin1%Tensor(1)%imp(1)%imp_stat=1
		 
		call init_bond(spin1%Tensor(1)%imp(1)%nd%BR,'T'+i1+'_'+j1,'l',D)
		call init_bond(spin1%Tensor(1)%imp(1)%nd%BD,'T'+i1+'_'+j1,'u',D)
		 
        call spin_wf_with_imp(spin1)
				 
    end subroutine
     
    subroutine spin_flip_to_target(spin,s1,TPSin)
        !flip some spin in spin%s s.t. spin%s=s1, and calculate the new weight
        implicit none
        type(spinconfig) :: spin
        type(Tensor),intent(in) :: s1   !s1 should be a spin configuration
        type(Tensor),optional :: TPSin(n,n)
        type(Tensor) :: TPS(n,n)        !TPS is Tin, or T_gen when calculating the generating function
        integer :: i1,j1,i0
         
         
        if((spin%spin_stat==0).or.(spin%Tensor(1)%tn_stat==0)) then
            stop 'err spin_flip_to_target: spin not init'
        endif
        
        if(present(TPSin)) then
            TPS=TPSin
        else
            TPS=Tin
        endif
       
        if(.not.(allocated(spin%Tensor(1)%imp))) then
            allocate(spin%Tensor(1)%imp(n*n))
        endif
         
        i0=0 
	    do i1=1,n
			do j1=1,n
				if(.not.(spin%s%ii([i1,j1])==s1%ii([i1,j1]))) then
					i0=i0+1
					if(s1%ii([i1,j1])==1) then
						spin%Tensor(1)%imp(i0)%nd%A=TPS(i1,j1)%subTensor('T'+i1+'_'+j1+'.phy',1)
					else
						spin%Tensor(1)%imp(i0)%nd%A=TPS(i1,j1)%subTensor('T'+i1+'_'+j1+'.phy',2)
					endif
							  
					call init_bond(spin%Tensor(1)%imp(i0)%nd%BR,'T'+i1+'_'+j1,'l',D)
					call init_bond(spin%Tensor(1)%imp(i0)%nd%BD,'T'+i1+'_'+j1,'u',D)
							 
					spin%Tensor(1)%imp(i0)%pos=[i1,j1]
            		spin%Tensor(1)%imp(i0)%imp_stat=1
							
				endif
						 
						 
			enddo
		enddo
		spin%Tensor(1)%num_imp=i0
		spin%s=s1 
         
        call spin_wf_with_imp(spin)
				 
				
		do i1=1,2*l-1
			call ist_imp(spin%Tensor(i1))
		enddo
		 
		 
		spin%spin_energy=0.0d0
		spin%spin_energy_x=0.0d0	
		spin%spin_energy_y=0.0d0
		spin%spin_energy_x=0.0d0
		spin%spin_energy_w=0.0d0
		spin%spin_channel=1
		if(allocated(spin%weight_gradient%Tt)) then
			deallocate(spin%weight_gradient%Tt)
			spin%weight_gradient%tn_stat=0
		endif
		 
    end subroutine
     
    subroutine spin_wf_with_imp(spin)
        !given a spin, its TN and some impurities, calculate the weight and insert the impurities.
        implicit none
        type(spinconfig) :: spin
        integer :: i,j 
        if((spin%spin_stat==0).or.(any(spin%Tensor%tn_stat==0))) then
            stop 'err at spin WF contract with impurity: spin or tensor not init' 
        endif
         
        if(spin%Tensor(1)%num_imp==0) then
            !if there is no impurity in 1st layer
            call get_spin_weight(spin)
             
        else 
            !if there are impurities
            do i=1,2*l-2	
                call inh_imp(spin%Tensor(i),spin%Tensor(i+1)%imp,i)
     
                do j=1,size(spin%Tensor(i+1)%imp)
         
                    if(spin%Tensor(i+1)%imp(j)%imp_stat==0) then
                        spin%Tensor(i+1)%num_imp=j-1
                        exit
                    endif
        
                    if(j==size(spin%Tensor(i+1)%imp)) then
                        spin%Tensor(i+1)%num_imp=j
                    endif
         
                enddo
            enddo
         
         
            if(base==2) then
                spin%spin_weight=contract_2x2(spin%Tensor(2*l-1),1).di.([1,1])
            else if(base==3) then
                spin%spin_weight=contract_3x3(spin%Tensor(2*l-1),1).di.([1,1])
            endif
         
            !do i1=1,2*l-1
            !    call ist_imp(spin%Tensor(i1))
            !enddo
        endif
         
    endsubroutine
     
     
    subroutine random_spin(s)
        implicit none
        type(Tensor) :: s
        double precision :: r
        integer :: i,j
        do i=1,n
            do j=1,n
                r=randomnumber()
                if(r>=0.5) then
                    call s%setValue([i,j],1)
                else
                    call s%setValue([i,j],-1)
                endif
            end do
        end do
    end subroutine
     
    subroutine random_spin_sz0(s)
        implicit none
        type(Tensor):: s
        double precision :: r
        integer :: s1(n,n)
        integer :: i
        integer :: i1,i2
         
        s1=1
        s=s1
        i=0
         
        do while(i<n**2/2)
            r=randomnumber()
            i1=int(r*n)+1
            i2=mod(int(r*n**2)+1,n)
            if(i2==0) i2=n
				
            if(s%ii([i1,i2])==1) then
                call s%setValue([i1,i2],-1)
                i=i+1
            endif
        end do
    end subroutine

	subroutine spin_destory(spin)
		implicit none
		type(spinconfig) :: spin
		integer :: i
		spin%spin_stat=0
		call spin%s%deallocate()
		do i=1,2*l-1
			if(allocated(spin%Tensor(i)%Tt)) then
				deallocate(spin%Tensor(i)%Tt)
				spin%Tensor(i)%tn_stat=0
			endif
			if(allocated(spin%Tensor(i)%imp)) then
				deallocate(spin%Tensor(i)%imp)
				spin%Tensor(i)%num_imp=0
			endif
		end do
		spin%spin_weight=1.0d0
		spin%spin_energy=0.0d0
		spin%spin_energy_x=0.0d0	
		spin%spin_energy_y=0.0d0
		spin%spin_energy_x=0.0d0
		spin%spin_energy_w=0.0d0
		spin%spin_channel=1
		if(allocated(spin%weight_gradient%Tt)) then
			deallocate(spin%weight_gradient%Tt)
			spin%weight_gradient%tn_stat=0
		endif
	end subroutine
     
    subroutine spin_write(spin,file_id)
        implicit none
        integer :: file_id
        type(spinconfig) :: spin
        integer :: i,i1,j1
		 
        write(file_id,*) spin%spin_stat
        if(spin%spin_stat==0) then
            stop 'error at write, spin not exist'
        else
            write(file_id,*) spin%spin_stat
            call spin%s%write(file_id)
        endif
         
        do i=1,2*l-1
             
            write(file_id,*) spin%Tensor(i)%tn_stat
             
            if((spin%Tensor(i)%tn_stat).ne. 0) then
                do i1=1,size(spin%Tensor(i)%Tt,1)
                    do j1=1,size(spin%Tensor(i)%Tt,2)
                        call spin%Tensor(i)%Tt(i1,j1)%A%write(file_id)
                         
                        write(file_id,*) spin%Tensor(i)%Tt(i1,j1)%node_stat
                         
                        call spin%Tensor(i)%Tt(i1,j1)%A1%write(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%A2%write(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%A3%write(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%A4%write(file_id)
                         
                        !write(file_id,*) spin%Tensor(i)%Tt(i1,j1)%bond_stat
                         
                        call spin%Tensor(i)%Tt(i1,j1)%BR%write(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%BD%write(file_id)
                         
                        call spin%Tensor(i)%Tt(i1,j1)%B13%write(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%B24%write(file_id)
                    enddo
                enddo
                
                 
            else
                exit
            endif

        enddo
        
        write(file_id,*) spin%spin_weight
        write(file_id,*) spin%spin_energy
        write(file_id,*) spin%spin_channel
         
         
        write(file_id,*) spin%weight_gradient%tn_stat
        if(spin%weight_gradient%tn_stat==1) then
            do i1=1,n
                do j1=1,n
                    call spin%weight_gradient%Tt(i1,j1)%A%write(file_id)
                enddo
            enddo
		endif
         
         
        !write(file_id,*) spin%eigen_quantity_stat
        !if(spin%eigen_quantity_stat==1) then
        !    write(file_id,*) spin%Sz_r0
        !    write(file_id,*) spin%Sz_rr
        !    write(file_id,*) spin%Ez
        !endif
         
        !write(file_id,*) spin%spin_cor_stat
        !if(spin%spin_cor_stat==1) then
        !    write(file_id,*) spin%S_r0
        !    write(file_id,*) spin%S_rr
        !    write(file_id,*) spin%Dx_r0
        !    write(file_id,*) spin%Dx_rr
        !    write(file_id,*) spin%Dzx_r0
        !    write(file_id,*) spin%Dzx_rr
        !endif
        
         
    end subroutine
    
    subroutine spin_read(spin,file_id,err)
        implicit none 
        integer :: file_id
        integer,optional :: err
        type(spinconfig) :: spin
		integer :: i,i1,j1
        
        if(present(err)) then
            read(file_id,*,iostat=err) spin%spin_stat
        else
            read(file_id,*) spin%spin_stat
        endif
         
        if(present(err).and. err<0) then
            return
        endif
         
         
        if(spin%spin_stat==0) then
            stop 'error at read, spin not exist'
        else
            call spin%s%read(file_id)
        endif
         
         
        do i=1,2*l-1
             
            read(file_id,*) spin%Tensor(i)%tn_stat
             
            if((spin%Tensor(i)%tn_stat).ne. 0) then
                do i1=1,size(spin%Tensor(i)%Tt,1)
                    do j1=1,size(spin%Tensor(i)%Tt,2)
                        call spin%Tensor(i)%Tt(i1,j1)%A%read(file_id)
                         
                        read(file_id,*) spin%Tensor(i)%Tt(i1,j1)%node_stat
                         
                        call spin%Tensor(i)%Tt(i1,j1)%A1%read(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%A2%read(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%A3%read(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%A4%read(file_id)
                         
                        !read(file_id,*) spin%Tensor(i)%Tt(i1,j1)%bond_stat
                         
                        call spin%Tensor(i)%Tt(i1,j1)%BR%read(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%BD%read(file_id)
                         
                        call spin%Tensor(i)%Tt(i1,j1)%B13%read(file_id)
                        call spin%Tensor(i)%Tt(i1,j1)%B24%read(file_id)
                    enddo
                enddo
                
                 
            else
                exit
            endif
             

        enddo
        
        read(file_id,*) spin%spin_weight
        read(file_id,*) spin%spin_energy
        read(file_id,*) spin%spin_channel
         
         
        read(file_id,*) spin%weight_gradient%tn_stat
        if(spin%weight_gradient%tn_stat==1) then
            do i1=1,n
                do j1=1,n
                    call spin%weight_gradient%Tt(i1,j1)%A%read(file_id)
                enddo
            enddo
		endif
         
         
         
        !read(file_id,*) spin%eigen_quantity_stat
        !if(spin%eigen_quantity_stat==1) then
        !    read(file_id,*) spin%Sz_r0
        !    read(file_id,*) spin%Sz_rr
        !    read(file_id,*) spin%Ez
        !endif
         
        !read(file_id,*) spin%spin_cor_stat
        !if(spin%spin_cor_stat==1) then
        !    read(file_id,*) spin%S_r0
        !    read(file_id,*) spin%S_rr
        !    read(file_id,*) spin%Dx_r0
        !    read(file_id,*) spin%Dx_rr
        !    read(file_id,*) spin%Dzx_r0
        !    read(file_id,*) spin%Dzx_rr
        !endif
         
         
         
    end subroutine
     
     
end module
