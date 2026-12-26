module impurity_op
    use Tensor_type
    use Dimension_typede
	use core
    use datas
    implicit none
    private :: copy_split, pack_trial_bits, split_sweep_impurity, packed_words
    private :: forget_trial_node
#ifdef PBC_REUSE_STATS
    integer(8), private, save :: reuse_queries(2*l-1)=0, reuse_hits(2*l-1)=0, reuse_early(2*l-1)=0
#endif
    integer, parameter :: packed_words=(n*n+bit_size(0_8)-1)/bit_size(0_8)
    
contains

    ! Each energy cache belongs to one fixed Tin and a single Heis_energy.
    ! Only a flipped site on the shared row can reappear across this boundary.
    ! Keep both families of touching first-layer plaquettes; each still uses
    ! its complete four-bit key. Unused payloads are freed, not just untagged.
    subroutine advance_energy_strip(cache,first)
        type(trial_cache), intent(inout) :: cache
        integer, intent(in) :: first
        integer :: i,j,h,k,site
        do j=1,n
            do i=1,n
                if(i==first) cycle
                do h=1,2
                    if(cache%physical(i,j,h)%node_stat/=0) call forget_trial_node(cache%physical(i,j,h))
                enddo
            enddo
        enddo
        do j=1,n/2
            do i=1,n
                if(i==first.or.mod(i,n)+1==first) cycle
                do h=1,size(cache%key,3)
                    if(cache%key(i,j,h)<0) cycle
                    call forget_trial_node(cache%plaquette(i,j,h))
                    cache%key(i,j,h)=-1
                enddo
                cache%victim(i,j)=1
            enddo
        enddo
        do k=lbound(cache%coarse,1),ubound(cache%coarse,1)
            associate(c=>cache%coarse(k))
                if(.not.allocated(c%key)) cycle
                do j=1,size(c%key,2)
                    do i=1,size(c%key,1)
                        do h=1,size(c%key,3)
                            site=c%key(i,j,h)
                            if(site==0) cycle
                            if(1+mod(site-1,n)==first) cycle
                            call forget_trial_node(c%site(i,j,h))
                            c%key(i,j,h)=0
                        enddo
                    enddo
                enddo
            end associate
        enddo
    end subroutine

    subroutine forget_trial_node(entry)
        ! Allocatable payloads are recursively deallocated on INTENT(OUT) entry.
        type(node), intent(out) :: entry
        entry%node_stat=0
    end subroutine

#ifdef PBC_REUSE_STATS
    subroutine reset_reuse_counts()
        reuse_queries=0_8
        reuse_hits=0_8
        reuse_early=0_8
    end subroutine

    subroutine show_reuse_counts(phase)
        character(*), intent(in) :: phase
        integer :: k
        do k=2,2*l-1
            if(reuse_queries(k)==0_8) cycle
            write(*,'(a,1x,a,4(1x,i0))') 'PBC_REUSE',phase,k,reuse_queries(k),reuse_hits(k),reuse_early(k)
        enddo
    end subroutine
#endif


    ! Copy only factors. On an MC hit the newly contracted A, BR and BD survive.
    subroutine copy_split(dest,src,split_a)
        type(node), intent(inout) :: dest
        type(node), intent(in) :: src
        logical, intent(in) :: split_a
        if(split_a) then
            dest%A1=src%A1
            dest%A3=src%A3
            dest%B13=src%B13
        else
            dest%A2=src%A2
            dest%A4=src%A4
            dest%B24=src%B24
        endif
        dest%node_stat=1
    end subroutine

    subroutine start_sweep_splits(cache)
        type(trial_cache), intent(inout) :: cache
        integer, parameter :: slots=4, width=bit_size(0_8)
        integer(8), allocatable :: parent(:,:,:), child(:,:,:)
        integer :: i,j,k,site,lay,rows,cols,x,y,next(2,2)
        character :: ch

        ! Each bit identifies one physical site, with no hashing. Propagate the
        ! unions by exactly the same parent-to-child map used for impurities.
        allocate(cache%sweep(3:2*l-2),cache%packed(packed_words))
        allocate(parent(packed_words,n,n))
        parent=0_8
        do j=1,n
            do i=1,n
                site=(j-1)*n+i-1
                parent(1+site/width,i,j)=ibset(0_8,mod(site,width))
            enddo
        enddo
        do lay=1,2*l-3
            rows=size(parent,2)
            cols=size(parent,3)
            ch=merge('e','o',mod(lay,2)==0)
            allocate(child(packed_words,merge(rows/2,rows,ch=='e'),merge(cols,cols/2,ch=='e')))
            child=0_8
            do j=1,cols
                do i=1,rows
                    call inh_imp_pos(i,j,next,ch,rows)
                    do k=1,2
                        x=next(k,1)
                        y=next(k,2)
                        child(:,x,y)=ior(child(:,x,y),parent(:,i,j))
                    enddo
                enddo
            enddo
            call move_alloc(child,parent)
            if(lay<2) cycle
            rows=size(parent,2)
            cols=size(parent,3)
            associate(c=>cache%sweep(lay+1))
                allocate(c%split(rows,cols,slots),c%victim(rows,cols),c%key(packed_words,rows,cols,slots))
                c%support=parent
                c%victim=1
            end associate
        enddo
    end subroutine

    subroutine pack_trial_bits(cache)
        type(trial_cache), intent(inout) :: cache
        integer, parameter :: width=bit_size(0_8)
        integer :: i,j,site,word
        cache%packed=0_8
        do j=1,n
            do i=1,n
                if(cache%bits(i,j)==0) cycle
                site=(j-1)*n+i-1
                word=1+site/width
                cache%packed(word)=ibset(cache%packed(word),mod(site,width))
            enddo
        enddo
    end subroutine

    subroutine split_sweep_impurity(imp,cache,lay,probe)
        logical, optional, intent(out) :: probe
        type(impurity), intent(inout) :: imp
        type(trial_cache), intent(inout) :: cache
        integer, intent(in) :: lay
        integer(8) :: key(packed_words)
        integer :: x,y,slot
        logical :: split_a
        if(present(probe)) probe=.false.
        x=imp%pos(1)
        y=imp%pos(2)
        split_a=merge(mod(x,2)==0,mod(x+y,2)==0,mod(lay,2)==0)
        associate(c=>cache%sweep(lay))
            ! At a fixed Tin, site and level these bits determine the entire
            ! input, including bonds. Retain all words, even across a wrap.
            key=iand(cache%packed,c%support(:,x,y))
            do slot=1,size(c%split,3)
                if(c%split(x,y,slot)%node_stat==0) exit
                if(all(c%key(:,x,y,slot)==key)) then
                    call copy_split(imp%nd,c%split(x,y,slot),split_a)
                    if(present(probe)) probe=.true.
#ifdef PBC_REUSE_STATS
                    reuse_queries(lay)=reuse_queries(lay)+1_8
                    reuse_hits(lay)=reuse_hits(lay)+1_8
                    if(present(probe)) reuse_early(lay)=reuse_early(lay)+1_8
#endif
                    return
                endif
            enddo
            ! A miss falls through to the normal contract, split and FIFO insertion.
            ! Count only that final lookup and do not touch the cache during the probe.
            if(present(probe)) return
#ifdef PBC_REUSE_STATS
            reuse_queries(lay)=reuse_queries(lay)+1_8
#endif
            if(split_a) then
                call svdA(imp%nd)
            else
                call svdB(imp%nd)
            endif
            slot=c%victim(x,y)
            call copy_split(c%split(x,y,slot),imp%nd,split_a)
            c%key(:,x,y,slot)=key
            c%victim(x,y)=mod(slot,size(c%split,3))+1
        end associate
    end subroutine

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

	 
	 
    subroutine inh_imp(tn1,imp1,lay,out_count,cache)
		!from a former layer tn get a imp of a new layer
		implicit none
		type(tn):: tn1
		integer,intent(in) :: lay    !lay= the layer of the former layer
		character(len=1) :: ch
		type(impurity),allocatable :: imp1(:)
        integer, optional, intent(out) :: out_count
        type(trial_cache), optional, intent(inout) :: cache
        integer :: key,slot,x,y,coarse_key,coarse_slot,child_rows,child_cols
        integer, allocatable :: masks(:,:)
        logical :: early_child,found_child
        logical :: track_flips, split_a, reuse_split, direct_square
        ! Each entry stores two rank-3 factors and one bond instead of Dc**4 data.
        integer, parameter :: slots=16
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
		
        ! Each live impurity reaches exactly two candidate children before deduplication.
        sz=tn1%num_imp
        sz1=min(n1*n2/2,2*sz)
        if(allocated(imp1)) deallocate(imp1)
        allocate(imp1(sz1))
        track_flips=.false.
        reuse_split=.false.
        early_child=.false.
        if(present(cache)) then
            if(allocated(cache%coarse)) track_flips=lay<=ubound(cache%coarse,1)
            if(allocated(cache%sweep)) then
                if(lay==1) call pack_trial_bits(cache)
                reuse_split=lay>=3
#ifndef PBC_DISABLE_MC_REUSE
                ! Only compact, nonterminal nodes are completely represented
                ! by A1/A3/B13 or A2/A4/B24. Never bypass the final contraction.
                early_child=cache%compact_sr.and.lay>=2.and.lay<2*l-2
#endif
            endif
        endif
        if(track_flips) then
            child_rows=merge(n1/2,n1,ch=='e')
            child_cols=merge(n2,n2/2,ch=='e')
            allocate(masks(child_rows,child_cols))
            masks=0
            do i=1,sz
                if(tn1%imp(i)%imp_stat/=1) cycle
                call inh_imp_pos(tn1%imp(i)%pos(1),tn1%imp(i)%pos(2),next,ch,n1)
                do j=1,2
                    x=next(j,1)
                    y=next(j,2)
                    masks(x,y)=ior(masks(x,y),tn1%imp(i)%flip_mask)
                enddo
            enddo
            if(lay>=2) then
                associate(c=>cache%coarse(lay))
                    if(.not.allocated(c%key)) then
                        allocate(c%site(child_rows,child_cols,slots),c%key(child_rows,child_cols,slots), &
                                 c%victim(child_rows,child_cols))
                        c%key=0
                        c%victim=1
                    endif
                end associate
            endif
        endif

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
                    if(reuse_split) then
                        call split_sweep_impurity(tn1%imp(i),cache,lay)
                        cycle
                    endif
					 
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

		 
		! The parent split already includes BR and BD. Release the remaining
        ! input only after both possible orientations and sweep hits are handled.
        if(present(cache)) then
            if(cache%compact_sr.and.lay>=2) then
                do i=1,sz
                    if(tn1%imp(i)%imp_stat==1) call release_sr_input(tn1%imp(i)%nd)
                enddo
            endif
        endif
		 
		do i=1,sz
			if(tn1%imp(i)%imp_stat==1) then
				 
				call inh_imp_pos(tn1%imp(i)%pos(1),tn1%imp(i)%pos(2),next,ch,n1)
				 
				do j=1,2
					 
					if(.not. any(imp1(:n_imp)%pos(1)==next(j,1).and.imp1(:n_imp)%pos(2)==next(j,2))) then
						n_imp=n_imp+1
						 
						if(n_imp>sz1) then
							write(*,*)n1,n2,sz1,lay,n_imp
							stop 'error at inh_imp: seg fault'
						endif
						 
						imp1(n_imp)%pos=next(j,:)
                        x=next(j,1)
                        y=next(j,2)
                        if(early_child) then
                            call split_sweep_impurity(imp1(n_imp),cache,lay+1,found_child)
                            if(found_child) then
                                imp1(n_imp)%imp_stat=1
                                cycle
                            endif
                        endif
                        coarse_key=0
                        if(track_flips) then
#ifdef PBC_REUSE_STATS
                            if(.not.(lay==2*l-2.and.x==3.and.y==1)) &
                                reuse_queries(lay+1)=reuse_queries(lay+1)+1_8
#endif
                            imp1(n_imp)%flip_mask=masks(x,y)
                            if(lay>=2.and.popcnt(masks(x,y))==1.and. &
                               .not.(lay==2*l-2.and.x==3.and.y==1)) then
                                ! With a fixed background, the output at this position depends on a single flipped site.
                                coarse_key=cache%flipped_site(trailz(masks(x,y))+1)
                                do coarse_slot=1,slots
                                    if(cache%coarse(lay)%key(x,y,coarse_slot)==coarse_key) exit
                                enddo
                                if(coarse_slot<=slots) then
                                    imp1(n_imp)%nd=cache%coarse(lay)%site(x,y,coarse_slot)
#ifdef PBC_REUSE_STATS
                                    if(track_flips) reuse_hits(lay+1)=reuse_hits(lay+1)+1_8
#endif
                                    imp1(n_imp)%imp_stat=1
                                    cycle
                                endif
                            endif
                        endif
						 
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
                            ! At the first coarse layer these four physical slices
                            ! determine both the contracted tensor and its split.
                            if(present(cache).and.lay==1) then
                                x=next(j,1)
                                y=next(j,2)
                                key=cache%bits(i1,j1)+2*cache%bits(i1,j2)+ &
                                    4*cache%bits(i2,j2)+8*cache%bits(i2,j1)
                                ! For a fixed Tin, the position and four raw spin bits
                                ! determine this split, even across periodic edges.
                                if(cache%compact_sr.and.associated(cache%shared)) then
                                    associate(c=>cache%shared)
#ifdef PBC_POOL_TRACE
                                        c%queries=c%queries+1
#endif
                                        if(c%cell(x,y,key)%node_stat==1) then
                                            imp1(n_imp)%nd=c%cell(x,y,key)
#ifdef PBC_POOL_TRACE
                                            c%hits=c%hits+1
#endif
#ifdef PBC_REUSE_STATS
                                            if(track_flips) reuse_hits(lay+1)=reuse_hits(lay+1)+1_8
#endif
                                            imp1(n_imp)%imp_stat=1
                                            cycle
                                        endif
                                    end associate
                                else
                                do slot=1,size(cache%key,3)
                                    if(cache%key(x,y,slot)==key) exit
                                enddo
                                if(slot<=size(cache%key,3)) then
                                    imp1(n_imp)%nd=cache%plaquette(x,y,slot)
#ifdef PBC_REUSE_STATS
                                    if(track_flips) reuse_hits(lay+1)=reuse_hits(lay+1)+1_8
#endif
                                    imp1(n_imp)%imp_stat=1
                                    cycle
                                endif
                                endif
                            endif

							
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
							 
							direct_square=.false.
                            if(present(cache).and.lay==1.and.physical_square) then
                                direct_square=cache%compact_sr
                            endif
                            if(direct_square) then
                                call first_plaquette(A11,A22,A33,A44,imp1(n_imp)%nd,mod(x,2)==0,2)
                            else
                                call contract4to1(A11,A22,A33,A44,imp1(n_imp)%nd)
                            endif
                            if(present(cache).and.lay==1) then
                                if(.not.direct_square) then
                                    if(mod(x,2)==0) then
                                        call svdA(imp1(n_imp)%nd)
                                    else
                                        call svdB(imp1(n_imp)%nd)
                                    endif
                                endif
                                if(cache%compact_sr.and.associated(cache%shared)) then
                                    ! Store factors only. No background, derivatives, or
                                    ! higher-level data may escape a measurement.
                                    call copy_split(cache%shared%cell(x,y,key),imp1(n_imp)%nd,mod(x,2)==0)
                                    imp1(n_imp)%imp_stat=1
                                    cycle
                                endif
                                slot=cache%victim(x,y)
                                if(track_flips) then
                                    ! A pair occurs once per energy pass. Reserve the four
                                    ! slots for the four possible one-site changes instead.
                                    if(popcnt(masks(x,y))==2) then
                                        imp1(n_imp)%imp_stat=1
                                        cycle
                                    endif
                                    call copy_split(cache%plaquette(x,y,slot),imp1(n_imp)%nd,mod(x,2)==0)
                                else if(cache%compact_sr) then
                                    call copy_split(cache%plaquette(x,y,slot),imp1(n_imp)%nd,mod(x,2)==0)
                                else
                                    cache%plaquette(x,y,slot)=imp1(n_imp)%nd
                                endif
                                cache%key(x,y,slot)=key
                                cache%victim(x,y)=mod(slot,size(cache%key,3))+1
                            endif

							
							
							 
						endif
						 
                        if(coarse_key/=0) then
                            ! The next inh_imp or the unrotated contract_3x3 uses this same split.
                            split_a=merge(mod(x+y,2)==0,mod(x,2)==0,ch=='e')
                            if(split_a) then
                                call svdA(imp1(n_imp)%nd)
                            else
                                call svdB(imp1(n_imp)%nd)
                            endif
                            associate(c=>cache%coarse(lay))
                                coarse_slot=c%victim(x,y)
                                call copy_split(c%site(x,y,coarse_slot),imp1(n_imp)%nd,split_a)
                                c%key(x,y,coarse_slot)=coarse_key
                                c%victim(x,y)=mod(coarse_slot,slots)+1
                            end associate
                        endif
						imp1(n_imp)%imp_stat=1
						  
					endif
					  
				enddo
				  
			endif
			 
		enddo
		 
	if(present(out_count)) out_count=n_imp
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
