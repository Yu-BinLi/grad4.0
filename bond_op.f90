module bond_op
    use Tensor_type
    use Dimension_typede
    use datas
     
    implicit none
     

contains

    subroutine init_bond(B,name1,RR,dim1)
		implicit none
		type(Tensor) :: B
		character(len=*) ::name1
		character :: RR
		integer, optional :: dim1
		if(present(dim1)) then
			call B%allocate([dim1,dim1],'real(kind=8)')
		else
			call B%allocate([D,D],'real(kind=8)')
		endif
		call B%eye()	
		call B%setName(1,name1+'.'+RR)
		call B%setName(2,name1+'.'+inv_index(RR))
	end subroutine
	 
	 
	 
	subroutine set_bond_name(B,name1,RR)
		implicit none
		type(Tensor) :: B
		character(len=*) ::name1
		character :: RR
		
		call B%setName(1,name1+'.'+RR)
		call B%setName(2,name1+'.'+inv_index(RR))
	 
	end subroutine
	 
	 
	 
	character function inv_index(R)
		implicit none
		character :: R
		if(R=='r') then
			inv_index='l'
		elseif(R=='l') then
			 
			inv_index='r'
		elseif(R=='u') then
			inv_index='d'
		elseif(R=='d') then
			inv_index='u'
		endif
	end function
	 
	 
	type(Tensor) function absorb_bond(nd) result(Tensor_out)
		implicit none
		type(node) :: nd
		Tensor_out=contract(nd%A,nd%A%getName('r'),nd%BR,nd%BR%getName('l'))
		Tensor_out=contract(Tensor_out,Tensor_out%getName('d'),nd%BD,nd%BD%getName('u'))
	end function
	 
	 
	 
     
	type(Tensor) function absorb_bond_rank3(A3,BB,R) result(Tensor_out)
		implicit none
		character :: R
		type(Tensor) :: A3,BB    !A3 is a rank-3 tensor, BB is the bond

		Tensor_out=contract(A3,A3%getName(R),BB,BB%getName(inv_index(R)))
		
	end function
end module
