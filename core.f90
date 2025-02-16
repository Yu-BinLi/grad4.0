module core
    use Tensor_type
    use Dimension_typede
    use datas
	use bond_op
    implicit none
     
contains
    
    subroutine get_spin_weight(spin)
        implicit none
        type(spinconfig) :: spin
        integer :: i,j,k
        type(Tensor) :: w1,w2,w3,w,w22,w33,ww,USV(3),T2x2(2,2)
		type(node):: wi(3,3),w11,w12,w21
		double precision :: temp
        double precision :: weight
        
        if(spin%spin_stat==0 .or. spin%Tensor(1)%tn_stat==0) then
            write(*,*) spin%spin_stat, spin%Tensor(1)%tn_stat
            stop 'error_at_weight!'
        endif
        
        do i=2,2*l-1
            if(spin%Tensor(i)%tn_stat==0) then
                if(mod(i,2)==0) then
                    call coarse_grain_odd(spin%Tensor(i-1),spin%Tensor(i))
                else
				    call coarse_grain_even(spin%Tensor(i-1),spin%Tensor(i))
                endif
            endif
            
        enddo
         
		if(base==2) then
			spin%spin_weight=contract_2x2(spin%Tensor(2*l-1),1).di.([1,1])
		else if(base==3) then
			spin%spin_weight=contract_3x3(spin%Tensor(2*l-1),1).di.([1,1])
		endif
			!w11=contract(spin%Tensor(2*l-1)%Tt(1,1)%A,['T1_1.r'],spin%Tensor(2*l-1)%Tt(1,2)%A,['T1_2.l'])
			!w1=contract(w11,['T1_1.l','T1_2.r'],spin%Tensor(2*l-1)%Tt(1,3)%A,['T1_3.r','T1_3.l'])
			 
			!w22=contract(spin%Tensor(2*l-1)%Tt(2,1)%A,['T2_1.r'],spin%Tensor(2*l-1)%Tt(2,2)%A,['T2_2.l'])
			!w2=contract(w22,['T2_1.l','T2_2.r'],spin%Tensor(2*l-1)%Tt(2,3)%A,['T2_3.r','T2_3.l'])
			 
			!w33=contract(spin%Tensor(2*l-1)%Tt(3,1)%A,['T3_1.r'],spin%Tensor(2*l-1)%Tt(3,2)%A,['T3_2.l'])
			!w3=contract(w33,['T3_1.l','T3_2.r'],spin%Tensor(2*l-1)%Tt(3,3)%A,['T3_3.r','T3_3.l'])
			 
			!ww=contract(w1,['T1_1.d','T1_2.d','T1_3.d'],w2,['T2_1.u','T2_2.u','T2_3.u'])
			 
			!w=contract(ww,['T1_1.u','T1_2.u','T1_3.u','T2_1.d','T2_2.d','T2_3.d'],w3,&
			!&['T3_1.d','T3_2.d','T3_3.d','T3_1.u','T3_2.u','T3_3.u'])
			 
			!weight=w%di([1,1])
    end subroutine
	 
	 
	type(Tensor) function contract_2x2(Tensor_in,contract_all,i0,j0) result(tout)
		implicit none
		type(tn) :: Tensor_in
		integer,intent(in),optional :: contract_all   !1 for contract all tensor to give a number, 0 for leave T(i0,j0).
		integer,intent(in),optional :: i0,j0
		type(Tensor) :: w(2,2)
		type(Tensor) :: w1,w2,w3,ww,A11,A22,A33,A44
		type(Tensor) :: USV(3)
		type(node) ::w11,w22,w33,w12,w21
		integer :: i,j,iw,i11,i1,j1
		double precision :: temp
		 
		if(contract_all==0.and.present(i0).and.present(j0)) then
			do i=1,2
				do j=1,2
					if(.not. ((i==i0) .and.(j==j0))) then
						!move (i0,j0) to (2,2)
						i1=i+2-i0
						if(i1>2) i1=1
						j1=j+2-j0
						if(j1>2) j1=1
					
						iw=0
						if(Tensor_in%num_imp>0) then
						
							do i11=1,Tensor_in%num_imp
								if(Tensor_in%imp(i11)%pos(1)==i .and. Tensor_in%imp(i11)%pos(2)==j) then
									w(i1,j1)=absorb_bond(Tensor_in%imp(i11)%nd)
						 
									iw=1
									exit
								endif
							enddo
						endif
					 
						if(iw==0) then
							w(i1,j1)=absorb_bond(Tensor_in%Tt(i,j))
						 
						endif
					endif
				
				enddo
			enddo
			 
		else 
			!if contract_all==1
			do i=1,2
				do j=1,2
					iw=0
					if(Tensor_in%num_imp>0) then
				 
						do i11=1,Tensor_in%num_imp
							if(Tensor_in%imp(i11)%pos(1)==i .and. Tensor_in%imp(i11)%pos(2)==j) then
								w(i,j)=absorb_bond(Tensor_in%imp(i11)%nd)
						 
								iw=1
								exit
							endif
					 
						enddo
					endif
					 
					if(iw==0) then
						w(i,j)=absorb_bond(Tensor_in%Tt(i,j))
					endif
				enddo
			enddo
			 
			 
		endif
		
		 
		w1=contract(w(1,1),[w(1,1)%getName('r'),w(1,1)%getName('l')],w(1,2),[w(1,2)%getName('l'),w(1,2)%getName('r')])
		tout=contract(w1,[w(1,1)%getName('u'),w(1,1)%getName('d')],w(2,1),[w(2,1)%getName('d'),w(2,1)%getName('u')])
		 
		if(contract_all==1) then
			 
			tout=contract(tout,[w(1,2)%getName('u'),w(1,2)%getName('d'),w(2,1)%getName('l'),w(2,1)%getName('r')],w(2,2),&
			&[w(2,2)%getName('d'),w(2,2)%getName('u'),w(2,2)%getName('r'),w(2,2)%getName('l')])
			
		else
			call tout%setName(w(1,2)%getName('u'),'nabla.d')
			call tout%setName(w(1,2)%getName('d'),'nabla.u')
			call tout%setName(w(2,1)%getName('l'),'nabla.r')
			call tout%setName(w(2,1)%getName('r'),'nabla.l')
			call tout%permute(['nabla.l','nabla.r','nabla.u','nabla.d'])
		endif
		 
	
		 
	end function
	 
	 
	type(Tensor) function contract_3x3(Tensor_in,contract_all,i0,j0) result(tout)
		implicit none
		type(tn) :: Tensor_in
		integer,intent(in),optional :: contract_all     !1 for contract all tensor to give a number, 0 for leave T(i0,j0).
		integer,intent(in),optional :: i0,j0             
		type(node):: wi(3,3),w(3,3)
		type(Tensor) :: w1,w2,w3,ww,A11,A22,A33,A44
		type(Tensor) :: USV(3)
		type(node) ::w11,w22,w33,w12,w21
		integer :: i,j
		double precision :: temp
		integer :: i1,j1,i11,k
		integer :: iw
		if(contract_all==0.and.present(i0).and.present(j0)) then
			do i=1,3
				do j=1,3
					if(.not. ((i==i0) .and.(j==j0))) then
						!move(i0,j0) to (3,1)
						i1=i+3-i0
						if(i1>3) i1=i1-3
						j1=j+1-j0
						if(j1>3) j1=i1-3
						if(j1<1) j1=j1+3
					
						iw=0
						
						do i11=1,Tensor_in%num_imp
							
							!if Tensor_in%num_imp==0 then don't entre this do loop 
							if(Tensor_in%imp(i11)%pos(1)==i .and. Tensor_in%imp(i11)%pos(2)==j) then
								w(i1,j1)=Tensor_in%imp(i11)%nd
						 
								iw=1
								exit
							endif
						enddo
					 
						if(iw==0) then
						
							w(i1,j1)=Tensor_in%Tt(i,j)
						 
						endif
					 
					endif
						 
				enddo
			enddo
			 
		else 
			!if contract_all=1
			do i=1,3
				do j=1,3
					iw=0
					if(Tensor_in%num_imp>0) then
				 
						do i11=1,Tensor_in%num_imp
							if(Tensor_in%imp(i11)%pos(1)==i .and. Tensor_in%imp(i11)%pos(2)==j) then
								w(i,j)=Tensor_in%imp(i11)%nd
						 
								iw=1
								exit
							endif
					 
						enddo
					endif
					 
					if(iw==0) then
						w(i,j)=Tensor_in%Tt(i,j)
					 
					endif
				enddo
			enddo
			 
			 
		endif
		
		
		 
		if(w(1,1)%node_stat==0) then
			call svdA(w(1,1)) 
		endif
		
		if(w(1,2)%node_stat==0) then
			call svdB(w(1,2)) 
		endif
		

		if(w(1,3)%node_stat==0) then
			call svdA(w(1,3))
		endif
		
		 
		if(w(2,1)%node_stat==0) then
			call svdB(w(2,1)) 
		endif
		if(w(2,2)%node_stat==0) then
			call svdA(w(2,2)) 
		endif
		if(w(2,3)%node_stat==0) then
			call svdB(w(2,3)) 
		endif
		 
		if(w(3,2)%node_stat==0) then
			call svdB(w(3,2)) 
		endif
		
		if(w(3,3)%node_stat==0) then
			call svdA(w(3,3)) 
		endif
		
		 
		call contract4to1(w(1,1)%A1,w(1,2)%A2,w(2,2)%A3,w(2,1)%A4,wi(1,1))
		 
		wi(1,1)%BR=w(2,2)%B13
		call set_bond_name(wi(1,1)%BR,'BB','r')
		wi(1,1)%BD=w(2,1)%B24
		call set_bond_name(wi(1,1)%BD,'BB','d')
		!wi(1,1)%bond_stat=1
		
		 
		 

		call contract4to1(w(2,2)%A1,w(2,3)%A2,w(3,3)%A3,w(3,2)%A4,wi(2,1))
		
		wi(2,1)%BR=w(3,3)%B13
		call set_bond_name(wi(2,1)%BR,'BB','r')
		wi(2,1)%BD=w(3,2)%B24
		call set_bond_name(wi(2,1)%BD,'BB','d')
		!wi(2,1)%bond_stat=1
		 
		 
		 
		wi(1,2)%A=contract(w(1,3)%A1,w(1,3)%A1%getName('d'),w(2,3)%A4,w(2,3)%A4%getName('u'))
		 
		wi(1,2)%BD=w(2,3)%B24
		call set_bond_name(wi(1,2)%BD,'BB','d')
		!wi(1,2)%bond_stat=1
		 
		 
		wi(3,2)%A=contract(w(1,2)%A4,w(1,2)%A4%getName('r'),w(1,3)%A3,w(1,3)%A3%getName('l'))
		
		wi(3,2)%BR=w(1,3)%B13
		call set_bond_name(wi(3,2)%BR,'BB','r')
		wi(3,2)%BD=w(1,2)%B24
		call set_bond_name(wi(3,2)%BD,'BB','d')
		!wi(3,2)%bond_stat=1
		 
		

		 
		call svdB(wi(1,1))
		call set_bond_name(wi(1,1)%B24,'BB','r')
		 
		call svdA(wi(2,1))
		call set_bond_name(wi(2,1)%B13,'BB','u')
		 
		 
		
		call wi(1,2)%A%setName('A1.s','A2.l')
		call wi(1,2)%A%setName('A4.s','A2.d')
		call wi(1,2)%A%setName('A1.r','RR.r1')
		call wi(1,2)%A%setName('A4.r','RR.r2')
		USV=wi(1,2)%A%SVDTensor('A2','RR',Dc)
		
		call init_bond(wi(1,2)%B24,'BB','r',Dc)
        do i=1,Dc
            temp=(USV(2)%di([i]))**bond_index
			call wi(1,2)%B24%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do

		USV(2)=eye(USV(2))
		wi(1,2)%A2=USV(1)*USV(2)
		wi(1,2)%A4=USV(2)*USV(3)
		call wi(1,2)%A2%setName(wi(1,2)%A2%getRank(),'A2.s')
		call wi(1,2)%A4%setName(1,'A4.s')
			 
		 
		call wi(3,2)%A%setName('A4.s','A1.d')
		call wi(3,2)%A%setName('A3.s','A1.r')
		call wi(3,2)%A%setName('A4.u','UU.u1')
		call wi(3,2)%A%setName('A3.u','UU.u2')
		USV=wi(3,2)%A%SVDTensor('A1','UU',Dc)
		
		call init_bond(wi(3,2)%B13,'BB','u',Dc) 
		
        do i=1,Dc 
            temp=(USV(2)%di([i]))**bond_index
			call wi(3,2)%B13%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do
		 
		USV(2)=eye(USV(2))
		wi(3,2)%A1=USV(1)*USV(2)
		wi(3,2)%A3=USV(2)*USV(3)
		call wi(3,2)%A1%setName(wi(3,2)%A1%getRank(),'A1.s')
		call wi(3,2)%A3%setName(1,'A3.s')
			 
	 
			
		A11=absorb_bond_rank3(wi(3,2)%A1,wi(3,2)%BR,'r')
		A11=absorb_bond_rank3(A11,wi(3,2)%BD,'d')
		call A11%setName('A1')
		 
		A22=absorb_bond_rank3(wi(1,2)%A2,wi(1,2)%BD,'d')
		call A22%setName('A2')
		 
		call contract4to1(A11,A22,wi(2,1)%A3,wi(1,1)%A4,w11)
		w11%A=contract(w11%A,'A.r',wi(2,1)%B13,'BB.u')
		w11%A=contract(w11%A,'A.u',wi(1,2)%B24,'BB.l')
		w11%A=contract(w11%A,'A.l',wi(3,2)%B13,'BB.d')
		w11%A=contract(w11%A,'A.d',wi(1,1)%B24,'BB.r')
		call w11%A%setName('T11')
			 
			 
		call set_bond_name(w(1,1)%B13,'BB','r') 
		A33=contract(w(1,1)%A3,'A3.s',w(1,1)%B13,'BB.l')
		!A22=contract(wi(1,1)%A2,wi(1,1)%A2%getName('d'),w(2,1)%B24,'BB.u')
		!A33=contract(w(2,1)%A2,w(2,1)%A2%getName('d'),w(2,1)%BD,w(2,1)%BD%getName('d'))
		!A44=contract(wi(1,2)%A4,'RR.r2',w(2,3)%BR,w(2,3)%BR%getName('l'))
		
		
		w1=contract(wi(1,2)%A4,'RR.r1',A33,A33%getName('l'))
		call wi(1,1)%A2%setName('A2.l','A2.l1')
		w2=contract(w(2,1)%A2,'A2.s',wi(1,1)%A2,'A2.d')
		w12%A=contract(w1,[w1%getName('r2'),'BB.r'],w2,['A2.l ','A2.l1'])
		call w12%A%setName('A2.d','T12.d')
		call w12%A%setName('A2.s','T12.r')
		call w12%A%setName('A3.u','T12.u')
		call w12%A%setName('A4.s','T12.l')
	
		
		
		 
		 
		 
		w1=contract(wi(3,2)%A3,'UU.u1',w(3,2)%A2,w(3,2)%A2%getName('d'))
		call wi(2,1)%A1%setName('A1.d','A1.d1')
		w2=contract(w(3,3)%A1,'A1.s',wi(2,1)%A1,'A1.r')
		w21%A=contract(w1,[w1%getName('u2'),'A2.s'],w2,['A1.d ','A1.d1'])
		call w21%A%setName(w21%A%getName('l'),'T21.l')
		call w21%A%setName('A3.s','T21.d')
		call w21%A%setName(w21%A%getName('r'),'T21.r')
		call w21%A%setName('A1.s','T21.u')
		 
		 
		w1=contract(w11%A,['T11.l','T11.r'],w12%A,['T12.r','T12.l'])
		tout=contract(w1,['T11.u','T11.d'],w21%A,['T21.d','T21.u'])
		 
		if(contract_all==1) then
			 
			tout=contract(tout,['T12.d','T12.u','T21.l','T21.r'],w(3,1)%A,[w(3,1)%A%getName('u'),w(3,1)%A%getName('d'),&
			&w(3,1)%A%getName('r'),w(3,1)%A%getName('l')])
			 
			 
			!call tout%setName('Tout')
			
		else
			call tout%setName('T12.u','nabla.d')
			call tout%setName('T12.d','nabla.u')
			call tout%setName('T21.l','nabla.r')
			call tout%setName('T21.r','nabla.l')
			 
			call tout%permute(['nabla.l','nabla.r','nabla.u','nabla.d'])
		endif
		 
	
		 
	end function
    
    
   
	 
    subroutine coarse_grain_odd(Tensor1, Tensor2)
        implicit none
        type(tn) :: Tensor1, Tensor2
        integer :: i,j,k,k1,j1
        integer :: n1,n2
		type(Tensor) :: A11,A22,A33,A44 
         
        if(Tensor1%tn_stat==0) then 
            stop 'error_at_coarse_odd!'
        endif
		 
        n1=size(Tensor1%Tt,1)
        n2=size(Tensor1%Tt,2)
        if(.not. (n1==n2)) then
            stop 'error_size_T1_odd!'
		endif
         
        do i=1,n1
            do j=1,n1
                if(Tensor1%Tt(i,j)%node_stat==0) then
                     
                    if(mod(i+j,2)==0) then
                        call svdA(Tensor1%Tt(i,j))
                    else
                        call svdB(Tensor1%Tt(i,j))
                    endif
                     
                endif
                 
            enddo
        enddo
                       
        !        \     /
        !      k,jA1--A2k,j+1          l\    /u
        !         |   |        ---->     Tmid(k,m) m: j=m'th odd/even number. k, j is both even or both odd.
        !   k+1,jA4--A3k+1,j+1         d/    \r
        !        /     \
        
        do k=1,n1-1,2
        do j=1,n1-1,2
			k1=k+1
			j1=j+1
			 
			

            call contract4to1(Tensor1%Tt(k,j)%A1,Tensor1%Tt(k,j1)%A2,Tensor1%Tt(k1,j1)%A3,Tensor1%Tt(k1,j)%A4,Tensor2%Tt(k,j1/2))
			 
            
			 
			
			Tensor2%Tt(k,j1/2)%BR=Tensor1%Tt(k1,j1)%B13
			call set_bond_name(Tensor2%Tt(k,j1/2)%BR,'T'+k+'_'+(j1/2),'r')
			 
			 
			Tensor2%Tt(k,j1/2)%BD=Tensor1%Tt(k1,j)%B24
			call set_bond_name(Tensor2%Tt(k,j1/2)%BD,'T'+k+'_'+(j1/2),'d')
			 
			!Tensor2%Tt(k,j1/2)%bond_stat=1
                 
        end do
        end do
        
        do k=2,n1,2
            do j=2,n1,2
                k1=k+1
                j1=j+1
                if(k==n1) k1=1
                if(j==n1) j1=1
				 
				

				call contract4to1(Tensor1%Tt(k,j)%A1,Tensor1%Tt(k,j1)%A2,Tensor1%Tt(k1,j1)%A3,Tensor1%Tt(k1,j)%A4,Tensor2%Tt(k,j/2))
                
                
				Tensor2%Tt(k,j/2)%BR=Tensor1%Tt(k1,j1)%B13
				call set_bond_name(Tensor2%Tt(k,j/2)%BR,'T'+k+'_'+(j/2),'r')
				 
				 
				Tensor2%Tt(k,j/2)%BD=Tensor1%Tt(k1,j)%B24
				call set_bond_name(Tensor2%Tt(k,j/2)%BD,'T'+k+'_'+(j/2),'d')
				 
				 
				!Tensor2%Tt(k,j/2)%bond_stat=1

            end do
        end do
        
        Tensor2%tn_stat=1
                
    end subroutine
	 
    subroutine coarse_grain_even(Tensor1, Tensor2)
        implicit none
        type(tn) :: Tensor1, Tensor2
        integer :: j,k,k1,j1,k2,j2
        integer :: n1,n2
        type(Tensor) :: A11,A22,A33,A44
        if(Tensor1%tn_stat==0) then
            stop 'error_at_coarse_even!'
		endif
            
        n1=size(Tensor1%Tt,1)
        n2=size(Tensor1%Tt,2)
        if(.not. (n1/2==n2)) then
            stop 'error_size_T1_even!'
		endif
         
        do k=1,n1
            do j=1,n1/2
                if(Tensor1%Tt(k,j)%node_stat==0) then
                    if(mod(k,2)==0) then
                        call svdA(Tensor1%Tt(k,j))
                    else
                        call svdB(Tensor1%Tt(k,j))
                    endif
                    
                endif
                
            end do
        end do

        !  odd row:   l\ /u           l\     /u
        !               T      ---->    S2--S4
        !             d/ \r           d/     \r
        !
        !  even row:
        !             l\ /u          l\ /u
        !               T      ---->   S3
        !             d/ \r            |
        !                              S1
        !                            d/ \r

        do  k=1,n1-1,2
            do j=1,n1/2
				 
                k1=k-1
                j1=j+1
                if(k==1) k1=n1
                if(j==n1/2) j1=1
				k2=k+1
				 
				
                call contract4to1(Tensor1%Tt(k1,j)%A1,Tensor1%Tt(k,j1)%A2,Tensor1%Tt(k2,j)%A3,Tensor1%Tt(k,j)%A4,Tensor2%Tt(k2/2,j))
				 
				Tensor2%Tt(k2/2,j)%BR=Tensor1%Tt(k,j1)%B24
				call set_bond_name(Tensor2%Tt(k2/2,j)%BR,'T'+(k2/2)+'_'+j,'r')
					
				Tensor2%Tt(k2/2,j)%BD=Tensor1%Tt(k2,j)%B13
				call set_bond_name(Tensor2%Tt(k2/2,j)%BD,'T'+(k2/2)+'_'+j,'d')
				 
				!Tensor2%Tt(k2/2,j)%bond_stat=1
				
                k1=(k+1)/2
				 
                 
                call Tensor2%Tt(k1,j)%A%setName('A.u','T'+k1+'_'+j+'.r')
                call Tensor2%Tt(k1,j)%A%setName('A.l','T'+k1+'_'+j+'.u')
                call Tensor2%Tt(k1,j)%A%setName('A.d','T'+k1+'_'+j+'.l')
                call Tensor2%Tt(k1,j)%A%setName('A.r','T'+k1+'_'+j+'.d')
				
				 
            end do
        end do
        
        Tensor2%tn_stat=1

        !
        !           |
        !           A1k-1,j
        !          /  \                                |l
        !    --k,jA4   A2k,j+1--       ---->      d--Tout(m,j)--u  m: k=m'th odd number.
        !          \  /                                |r
        !           A3k+1,j
        !           |
        !                                              ||
        !                                              ||
        !                                              \/
        !
        !                                              |u
        !                                           l--T--r
        !                                              |d
    end subroutine
    


    subroutine svdA(T)
                        
        !     |u                   u|     
        !  l--A--r   ---->       l--A3
        !     |d                     \s 
        !                            s\
        !                              A1--r
        !                              |d
        !  1234=ruld
                        
        implicit none
        type(node) :: T
        character(len=100) :: nameA(4)
        type(Tensor) :: USV(3)
        integer :: i
        double precision :: temp
		integer :: d0,d1
		 
        nameA=T%A%outName()
        call T%A%setName(T%A%getName('r'),'A1.r')
        call T%A%setName(T%A%getName('u'),'A3.u')
        call T%A%setName(T%A%getName('l'),'A3.l')
        call T%A%setName(T%A%getName('d'),'A1.d')
		
		d1=T%A%dim('A1.r')
		!d2=T%A%dim('A1.d')
		!d3=T%A%dim('A3.u')
		!d4=T%A%dim('A3.l')
		 
		if(d1**2<Dc) then
			d0=d1**2
		else
			d0=Dc
		endif
		 
		USV=T%A%SVDTensor('A1','A3',d0)
		 
		 
		call T%B13%allocate([d0,d0],'real(kind=8)')
		call T%B13%eye()
		 
        do i=1,d0 
            temp=(USV(2)%di([i]))**bond_index
			call T%B13%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do

		 
		 
        USV(2)=eye(USV(2))
        T%A1=USV(1)*USV(2)
        T%A3=USV(2)*USV(3)
        do i=1,4
            call T%A%setName(i,nameA(i))
        end do
        call T%A1%setName(T%A1%getRank(),'A1.s')
        call T%A3%setName(1,'A3.s')
		 
		!if(T%bond_stat==1) then
			T%A1=absorb_bond_rank3(T%A1,T%BR,'r')
			T%A1=absorb_bond_rank3(T%A1,T%BD,'d')
		!endif
		call T%A1%setName('A1')
		 
		T%node_stat=1
    end subroutine
	 
	 
    subroutine svdB(T)
                        
        !     |u                          |u     
        !  l--A--r   ---->                A4--r
        !     |d                         /s
        !                               /s
        !                           l--A2
        !                              |d
        ! 1234=ruld
                     
        implicit none
        type(node) :: T
        character(len=100) :: nameA(4)
        type(Tensor) :: USV(3)
        integer :: i
        double precision :: temp
		integer :: d0,d1
		 
        nameA=T%A%outName()
        call T%A%setName(T%A%getName('r'),'A4.r')
        call T%A%setName(T%A%getName('u'),'A4.u')
        call T%A%setName(T%A%getName('l'),'A2.l')
        call T%A%setName(T%A%getName('d'),'A2.d')
		
		d1=T%A%dim('A4.r')
		!d2=T%A%dim('A1.d')
		!d3=T%A%dim('A3.u')
		!d4=T%A%dim('A3.l')
		 
		if(d1**2<Dc) then
			d0=d1**2
		else
			d0=Dc
		endif
		 
        USV=T%A%SVDTensor('A2','A4',d0)
		 
		call T%B24%allocate([d0,d0],'real(kind=8)')
		call T%B24%eye()
		 
        do i=1,d0 
            temp=(USV(2)%di([i]))**bond_index
			call T%B24%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do
        USV(2)=eye(USV(2))
        T%A2=USV(1)*USV(2)
        T%A4=USV(2)*USV(3)
        do i=1,4
            call T%A%setName(i,nameA(i))
        end do
        call T%A2%setName(T%A2%getRank(),'A2.s')
        call T%A4%setName(1,'A4.s')
		 
		!if(T%bond_stat==1) then
			T%A2=absorb_bond_rank3(T%A2,T%BD,'d')
			T%A4=absorb_bond_rank3(T%A4,T%BR,'r')
		!endif
		call T%A2%setName('A2')
		call T%A4%setName('A4')
		 
		T%node_stat=1
    end subroutine



    
    subroutine contract4to1(A1,A2,A3,A4,T)
  
        !    \          /            l\  /u      l   u 
        !     A1--  --A2               w1         \ /
        !     |       |       ---->   i||j ---->   T
        !     |       |               j||i        / \
        !     A4--  --A3               w2        d   r
        !    /          \            d/  \r 


        implicit none
        type(Tensor) :: A1,A2,A3,A4
        type(node) :: T
        type(Tensor) :: w1,w2
		 
        w1=contract(A1,A1%getName('r'),A2,A2%getName('l'))
        w2=contract(A4,A4%getName('r'),A3,A3%getName('l'))
		 
		 
        T%A=contract(w1,[A1%getName('d'),A2%getName('d')],w2,[A4%getName('u'),A3%getName('u')])
        call T%A%setName('A1.s','A.l')
        call T%A%setName('A2.s','A.u')
        call T%A%setName('A3.s','A.r')
        call T%A%setName('A4.s','A.d')
		!T%node_normalized=0
		 
		

    end subroutine
	 
    !subroutine normalize_node(T)
    !    implicit none
    !    type(node):: T
        !T%f=T%A%maxmin('maxa')
        !T%A=T%A*(1.0d0/(T%f))
		 
	!	T%f=1.0d0 
		 
	!	T%node_normalized=1
    !end subroutine
	 

	 
end module
