module impurity_op
    use Tensor_type
    use Dimension_typede
	use core
    use datas
    implicit none
    
contains
	
	subroutine ist_imp(tn1)
		!insert the impurity (tensor and bonds) into the tn1, output tn1,
		implicit none
		type(tn):: tn1
		integer :: i
		!if(.not.(allocated(tn1%imp))) then
		!	stop 'error at ist_imp: imp not allocated'
		!endif
		if(allocated(tn1%imp)) then
			do i=1,tn1%num_imp
				if(tn1%imp(i)%imp_stat==1) then
					tn1%Tt(tn1%imp(i)%pos(1),tn1%imp(i)%pos(2))=tn1%imp(i)%nd
				 
				endif
			enddo
		 
			deallocate(tn1%imp)
			tn1%num_imp=0
		endif
	end subroutine

	 
	 
    subroutine inh_imp(tn1,imp1,lay)
		!from a former layer tn get a imp of a new layer
		implicit none
		type(tn):: tn1
		integer,intent(in) :: lay    !lay= the layer of the former layer
		character(len=1) :: ch
		type(impurity),allocatable :: imp1(:)
		integer :: next(2,2)
		integer :: i,sz,sz1,n_imp,j
		integer :: i1,j1,i2,j2,i0,i3,k
		integer :: a1i,a2i,a3i,a4i
		type(Tensor) :: A11,A22,A33,A44
		integer :: n1,n2
		 
		if(tn1%tn_stat==0) then
			stop 'error at inh_imp: tn_stat=0'
		endif
		 
		if(.not. (allocated(tn1%imp))) then
			stop 'error at inh_imp: tn1%imp not allocated' 
		endif
		 
		n1=size(tn1%Tt,1)
		n2=size(tn1%Tt,2)
		
		 
		n_imp=0 
		 
		if(mod(lay,2)==0) then
			ch='e'
		else
			ch='o'
		endif
		
		sz1=n1*n2/2!min(lay+4,n1*n2/2)
		
		if(.not.(allocated(imp1))) then
			allocate(imp1(sz1))          !sz1=the largest number of the next layer imp, which is no larger than lay+4 ???
		endif
		 
		sz=size(tn1%imp)
		 
		
		do i1=1,n1
			do j1=1,n2				!in case that tn1 itself is not svded
				 
				if(tn1%Tt(i1,j1)%node_stat==0) then
					 
					if(ch=='e') then
						 
						if(mod(i1,2)==0) then
							call svdA(tn1%Tt(i1,j1)) 
						else
							call svdB(tn1%Tt(i1,j1))
						endif
						 
					else
						if(mod(i1+j1,2)==0) then
							call svdA(tn1%Tt(i1,j1))
						else
							call svdB(tn1%Tt(i1,j1))
						endif
						 
					endif
					 
				endif
				 
			enddo
		enddo
		 
		 
		 
		do i=1,sz
			if(tn1%imp(i)%imp_stat==1) then
				 
				if(tn1%imp(i)%nd%node_stat==0) then       !first svd the imp
					 
					if(ch=='e') then
						 
						if(mod(tn1%imp(i)%pos(1),2)==0) then
							call svdA(tn1%imp(i)%nd) 
						else
							call svdB(tn1%imp(i)%nd)
						endif
						 
					else
						if(mod(tn1%imp(i)%pos(1)+tn1%imp(i)%pos(2),2)==0) then
							call svdA(tn1%imp(i)%nd)
						else
							call svdB(tn1%imp(i)%nd)
						endif
						 
					endif
					 
				endif
			endif
		enddo

		 
		!open(1,file='messy.dat',access='append')
		 
		do i=1,sz
			if(tn1%imp(i)%imp_stat==1) then
				 
				call inh_imp_pos(tn1%imp(i)%pos(1),tn1%imp(i)%pos(2),next,ch,n1)
				 
				do j=1,2
					 
					if(.not. any(imp1%pos(1)==next(j,1).and.imp1%pos(2)==next(j,2))) then
						n_imp=n_imp+1
						 
						if(n_imp>sz1) then
							write(*,*)n1,n2,sz1,lay,n_imp
							stop 'error at inh_imp: seg fault'
						endif
						 
						imp1(n_imp)%pos=next(j,:) 
						 
						if(ch=='e') then
							 
							 
							i1=next(j,1)*2-1
							j1=next(j,2)
							 
							 
							i2=i1-1
							if(i2<1) i2=n1
							j2=j1+1
							if(j2>n1/2) j2=1
							
							i3=i1+1
							 
							
							a1i=0
							a2i=0
							a3i=0
							a4i=0
							
							do k=1,sz
								 
								if(tn1%imp(k)%imp_stat==1) then
									 
								if(tn1%imp(k)%pos(1)==i2.and.tn1%imp(k)%pos(2)==j1) then
									 
									A11=tn1%imp(k)%nd%A1
									 
									a1i=1
								endif
								if(tn1%imp(k)%pos(1)==i1.and.tn1%imp(k)%pos(2)==j2) then
									 
									 
									A22=tn1%imp(k)%nd%A2
									 
									imp1(n_imp)%nd%BR=tn1%imp(k)%nd%B24
									a2i=1
								endif
								if(tn1%imp(k)%pos(1)==i3.and.tn1%imp(k)%pos(2)==j1) then
									 
									 
									A33=tn1%imp(k)%nd%A3
									 
									imp1(n_imp)%nd%BD=tn1%imp(k)%nd%B13
									a3i=1
								endif
								if(tn1%imp(k)%pos(1)==i1.and.tn1%imp(k)%pos(2)==j1) then
									 
									A44=tn1%imp(k)%nd%A4
									
									a4i=1
								endif
								 
								endif
								 
								if(k==sz) then
									if(a1i==0) then
										A11=tn1%Tt(i2,j1)%A1
									endif
									if(a2i==0) then
										A22=tn1%Tt(i1,j2)%A2
										imp1(n_imp)%nd%BR=tn1%Tt(i1,j2)%B24
									endif
									if(a3i==0) then
										A33=tn1%Tt(i3,j1)%A3
										imp1(n_imp)%nd%BD=tn1%Tt(i3,j1)%B13
									endif
									if(a4i==0) then
										A44=tn1%Tt(i1,j1)%A4
									endif
								endif
								 
							enddo
							 
							call contract4to1(A11,A22,A33,A44,imp1(n_imp)%nd)
							 
			                call imp1(n_imp)%nd%A%setName('A.u','T'+imp1(n_imp)%pos(1)+'_'+imp1(n_imp)%pos(2)+'.r')
						    call imp1(n_imp)%nd%A%setName('A.l','T'+imp1(n_imp)%pos(1)+'_'+imp1(n_imp)%pos(2)+'.u')
			                call imp1(n_imp)%nd%A%setName('A.d','T'+imp1(n_imp)%pos(1)+'_'+imp1(n_imp)%pos(2)+'.l')
						    call imp1(n_imp)%nd%A%setName('A.r','T'+imp1(n_imp)%pos(1)+'_'+imp1(n_imp)%pos(2)+'.d') 
							 
							 
							call set_bond_name(imp1(n_imp)%nd%BR,'T'+imp1(n_imp)%pos(1)+'_'+imp1(n_imp)%pos(2),'r')
							call set_bond_name(imp1(n_imp)%nd%BD,'T'+imp1(n_imp)%pos(1)+'_'+imp1(n_imp)%pos(2),'d')
							 
							 
						else
							!else ch=='o' 

							 
							i1=next(j,1)
							if(mod(i1,2)==0) then
								j1=2*next(j,2)
							else
								j1=2*next(j,2)-1
							endif
							 
							i2=i1+1
							if(i2>n1) i2=1
							j2=j1+1
							if(j2>n1) j2=1
							
							a1i=0
							a2i=0
							a3i=0
							a4i=0
							
							if(sz>0) then
							 
								 
								 
							do k=1,sz
								 
								if(tn1%imp(k)%imp_stat==1) then
									if(tn1%imp(k)%pos(1)==i1 .and. tn1%imp(k)%pos(2)==j1) then
										A11=tn1%imp(k)%nd%A1
									 
										a1i=1
									endif
									if(tn1%imp(k)%pos(1)==i1.and.tn1%imp(k)%pos(2)==j2) then
										 
										A22=tn1%imp(k)%nd%A2
										a2i=1
									endif
									if(tn1%imp(k)%pos(1)==i2.and.tn1%imp(k)%pos(2)==j2) then
									 
										A33=tn1%imp(k)%nd%A3
										imp1(n_imp)%nd%BR=tn1%imp(k)%nd%B13
									
										a3i=1
									endif
									if(tn1%imp(k)%pos(1)==i2.and.tn1%imp(k)%pos(2)==j1) then
									
										A44=tn1%imp(k)%nd%A4
										imp1(n_imp)%nd%BD=tn1%imp(k)%nd%B24
										a4i=1
									endif
								 
								endif
								 
							enddo
							
							endif
								 
							 
							if(a1i==0) then
										 
								A11=tn1%Tt(i1,j1)%A1
										
							endif
							if(a2i==0) then
										 
								A22=tn1%Tt(i1,j2)%A2
							endif
							if(a3i==0) then
										 
								A33=tn1%Tt(i2,j2)%A3
								imp1(n_imp)%nd%BR=tn1%Tt(i2,j2)%B13
							endif
							if(a4i==0) then
										 
								A44=tn1%Tt(i2,j1)%A4
								imp1(n_imp)%nd%BD=tn1%Tt(i2,j1)%B24
							endif
							
							call set_bond_name(imp1(n_imp)%nd%BR,'BB','r')
							call set_bond_name(imp1(n_imp)%nd%BD,'BB','d')
							 
							call contract4to1(A11,A22,A33,A44,imp1(n_imp)%nd)
							
							
							 
						endif
						 
						imp1(n_imp)%imp_stat=1
						  
					endif
					  
				enddo
				  
			endif
			 
		enddo
		 
	end subroutine
	 
	 
	 
	subroutine inh_imp_pos(i,j,next_imp,ch,siz)
		!if the impurity in former layer is at (i,j), get the position of the impurity in the next layer 
		implicit none
		integer,intent(in) :: i,j
		integer :: next_imp(2,2)     !next_imp(1,:) and next_imp(2,:) are the position of the 1st and 2nd impurity
		character(len=1) :: ch       !ch is the odd/even of the former layer
		integer,intent(in) :: siz    !siz=the size of the first index of the former layer
		 
		if(ch=='e') then
			 
			if(mod(i,2)==0) then
				 
				next_imp(1,1)=i/2
				next_imp(1,2)=j
				next_imp(2,1)=i/2+1
				if(i==siz) next_imp(2,1)=1
				 
				next_imp(2,2)=j
				 
			else
				 
				next_imp(1,1)=(i+1)/2
				next_imp(1,2)=j
				next_imp(2,1)=(i+1)/2
				next_imp(2,2)=j-1
				if(j==1) next_imp(2,2)=siz/2
				 
			end if
			 
		else if(ch=='o') then
			 
			if(mod(j,2)==0) then

				next_imp(1,1)=i-1
				if(i==1) next_imp(1,1)=siz
				 
				next_imp(1,2)=j/2
				next_imp(2,1)=i
				next_imp(2,2)=j/2
			else
				 
				if(mod(i,2)==0) then
					
					next_imp(1,1)=i-1
					next_imp(1,2)=(j+1)/2
					 
					next_imp(2,1)=i
					next_imp(2,2)=(j-1)/2
					if(j==1) next_imp(2,2)=siz/2
				else
					
					next_imp(1,1)=i-1
					if(i==1) next_imp(1,1)=siz 
					 
					next_imp(1,2)=(j-1)/2
					if(j==1) next_imp(1,2)=siz/2
					 
					next_imp(2,1)=i
					next_imp(2,2)=(j+1)/2
				endif
				 
			endif
			 
		else
			stop 'error at inh_imp: ch\=e or o'
		endif
		 
	end subroutine
	 
end module
