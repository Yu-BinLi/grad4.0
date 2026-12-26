! Experimental real64 square TRG kernels, independent of TNSP and the MC RNG.
! An output is usable ONLY when ok is true. Keep A or the original four
! factors until acceptance; on failure use the original dense SVD path.
module pbc_square_impl
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: square_project, square_product
    integer, parameter :: dp=real64, rank9=81, panel=96, lwork=96*panel
    real(dp), parameter :: orth_tol=5d-13, residual_tol=5d-13
contains
    logical function supported(n,k)
        integer, intent(in) :: n,k
        supported=k>=24 .and. k<=32 .and. n==k*k
    end function

    logical function safe_scale(x)
        real(dp), intent(in) :: x(:,:)
        real(dp) :: xmax
        safe_scale=.false.
        if(.not.all(ieee_is_finite(x))) return
        xmax=maxval(abs(x))
        safe_scale=xmax>=1d-90 .and. xmax<=1d90
    end function

    subroutine upper_part(n,r,q,t)
        integer, intent(in) :: n,r
        real(dp), intent(in) :: q(n,r)
        real(dp), intent(out) :: t(r,r)
        integer :: j
        t=0d0
        do j=1,r
            t(1:j,j)=q(1:j,j)
        enddo
    end subroutine

    ! If A^T Q = Z R, the SVD of R gives the right vectors of the
    ! projection in basis Z, and its left vectors in basis Q.
    ! For A=X Y^T with X=Q Rx, Y=Z Ry, use R=Ry Rx^T.
    subroutine small_svd(r,t,sw,v0,u0t,info)
        integer, intent(in) :: r
        real(dp), intent(inout) :: t(r,r)
        real(dp), intent(out) :: sw(r),v0(r,r),u0t(r,r)
        integer, intent(out) :: info
        real(dp) :: work(lwork)
        call dgesvd('S','S',r,r,t,r,sw,v0,r,u0t,r,work,lwork,info)
    end subroutine

    integer function check_spectrum(sw,k,unseen) result(reason)
        real(dp), intent(in) :: sw(:),unseen
        integer, intent(in) :: k
        real(dp) :: top
        reason=3
        if(.not.all(ieee_is_finite(sw)).or..not.ieee_is_finite(unseen)) return
        if(sw(1)<=0d0.or.sw(k)<=0d0) return
        top=sw(1)**2+unseen
        if(sw(k)**2<=1d-4*top) return
        reason=4
        if(sw(k)**2-sw(k+1)**2<=1d-5*sw(1)**2) return
        reason=5
        if(sw(k)**2-sw(k+1)**2-unseen<=1d-5*top) return
        reason=0
    end function

    ! Apply the implicit Householder Q to the first k columns of a
    ! small orthogonal matrix padded with zeros.
    subroutine expand_q(n,r,k,q,tau,small,full,info)
        integer, intent(in) :: n,r,k
        real(dp), intent(in) :: q(n,r),tau(r),small(r,k)
        real(dp), intent(out) :: full(n,k)
        integer, intent(out) :: info
        real(dp) :: work(lwork)
        full(1:r,:)=small
        full(r+1:,:)=0d0
        call dormqr('L','N',n,k,r,q,n,tau,full,n,work,lwork,info)
    end subroutine

    logical function orthogonal(n,k,u)
        integer, intent(in) :: n,k
        real(dp), intent(in) :: u(n,k)
        real(dp) :: g(k,k)
        integer :: j
        orthogonal=.false.
        if(.not.all(ieee_is_finite(u))) return
        call dgemm('T','N',k,k,n,1d0,u,n,u,n,0d0,g,k)
        do j=1,k
            g(j,j)=g(j,j)-1d0
        enddo
        if(.not.all(ieee_is_finite(g))) return
        orthogonal=maxval(abs(g))<=orth_tol
    end function

    integer function check_vectors(n,k,s,u,v,av,atu) result(reason)
        integer, intent(in) :: n,k
        real(dp), intent(in) :: s(k),u(n,k),v(n,k)
        real(dp), intent(inout) :: av(n,k),atu(n,k)
        integer :: j
        real(dp) :: err
        reason=6
        if(.not.orthogonal(n,k,u)) return
        if(.not.orthogonal(n,k,v)) return
        reason=7
        do j=1,k
            av(:,j)=av(:,j)-s(j)*u(:,j)
            atu(:,j)=atu(:,j)-s(j)*v(:,j)
        enddo
        err=norm2(av)
        if(.not.ieee_is_finite(err).or.err>residual_tol*s(1)) return
        err=norm2(atu)
        if(.not.ieee_is_finite(err).or.err>residual_tol*s(1)) return
        reason=0
    end function

    subroutine square_project(n,k,a,s,u,vt,ok,info,reason,limit,passes)
        integer, intent(in) :: n,k,limit
        real(dp), intent(in) :: a(n,n)
        real(dp), intent(out) :: s(k),u(n,k),vt(k,n)
        logical, intent(out) :: ok
        integer, intent(out) :: info,reason,passes
        integer, parameter :: r=panel
        real(dp), allocatable :: q(:,:),z(:,:),v(:,:),av(:,:),atu(:,:),energy(:)
        real(dp) :: work(lwork),tauq(r),tauz(r),t(r,r),sw(r),v0(r,r),u0t(r,r)
        real(dp) :: total,guard,unseen
        integer :: piv(r),step,j,col
        ok=.false.
        info=0
        reason=1
        passes=0
        if(.not.supported(n,k)) return
        if(.not.safe_scale(a)) return
        allocate(q(n,r),z(n,r),v(n,k),av(n,k),atu(n,k),energy(n))
        ! Pick a reproducible panel without consuming any random numbers.
        ! It can miss a direction, so the trace and residual tests are vital.
        do j=1,n
            energy(j)=dot_product(a(:,j),a(:,j))
        enddo
        total=sum(energy)
        do j=1,r
            col=maxloc(energy,dim=1)
            q(:,j)=a(:,col)
            energy(col)=-1d0
        enddo
        reason=8
        piv=0
        call dgeqp3(n,r,q,n,piv,tauq,work,lwork,info)
        if(info/=0) return
        if(limit==0) then
            ! Cheap rejection of generic higher-layer matrices. Only the
            ! upper triangle is R. Below it LAPACK stores reflectors.
            reason=2
            do j=rank9+1,r
                if(maxval(abs(q(rank9+1:j,j)))>1d-10*sqrt(total)) return
            enddo
        endif
        guard=128d0*epsilon(1d0)*real(n+r,dp)*total
        do step=0,limit
            passes=step+1
            reason=8
            call dorgqr(n,r,r,q,n,tauq,work,lwork,info)
            if(info/=0) return
            call dgemm('T','N',n,r,n,1d0,a,n,q,n,0d0,z,n)
            call dgeqrf(n,r,z,n,tauz,work,lwork,info)
            if(info/=0) return
            call upper_part(n,r,z,t)
            call small_svd(r,t,sw,v0,u0t,info)
            if(info/=0) return
            ! G=A^T A=B B^T + E^T E with B=A^T Q and E=(I-Q Q^T)A.
            ! ||E||_2^2 <= ||A||_F^2 - ||B||_F^2. Add a roundoff margin.
            unseen=total-dot_product(sw,sw)
            reason=5
            if(.not.ieee_is_finite(unseen).or.unseen< -guard) return
            unseen=max(0d0,unseen)+guard
            reason=check_spectrum(sw,k,unseen)
            if(reason==0) then
                reason=8
                call expand_q(n,r,k,z,tauz,v0(:,1:k),v,info)
                if(info/=0) return
                call dgemm('N','T',n,k,r,1d0,q,n,u0t,r,0d0,u,n)
                s=sw(1:k)
                call dgemm('N','N',n,k,n,1d0,a,n,v,n,0d0,av,n)
                call dgemm('T','N',n,k,n,1d0,a,n,u,n,0d0,atu,n)
                reason=check_vectors(n,k,s,u,v,av,atu)
                if(reason==0) then
                    vt=transpose(v)
                    ok=.true.
                    return
                endif
            endif
            if(step==limit) return
            ! Optional block subspace iteration. Orthogonalize on both
            ! sides to avoid squaring the condition number in the basis.
            reason=8
            call dorgqr(n,r,r,z,n,tauz,work,lwork,info)
            if(info/=0) return
            call dgemm('N','N',n,r,n,1d0,a,n,z,n,0d0,q,n)
            call dgeqrf(n,r,q,n,tauq,work,lwork,info)
            if(info/=0) return
        enddo
    end subroutine

    subroutine square_product(n,r,k,x,y,s,u,vt,ok,info,reason)
        integer, intent(in) :: n,r,k
        real(dp), intent(in) :: x(n,r),y(n,r)
        real(dp), intent(out) :: s(k),u(n,k),vt(k,n)
        logical, intent(out) :: ok
        integer, intent(out) :: info,reason
        real(dp), allocatable :: q(:,:),z(:,:),v(:,:),av(:,:),atu(:,:),tmp(:,:)
        real(dp), allocatable :: rx(:,:),ry(:,:),t(:,:),sw(:),v0(:,:),u0t(:,:),tauq(:),tauz(:)
        real(dp) :: work(lwork)
        ok=.false.
        info=0
        reason=1
        if(.not.supported(n,k).or.r/=rank9) return
        if(.not.safe_scale(x).or..not.safe_scale(y)) return
        ! Keep products and their squares in the normal exponent range.
        if(maxval(abs(x))*maxval(abs(y))<1d-90.or.maxval(abs(x))*maxval(abs(y))>1d90) return
        allocate(q(n,r),z(n,r),v(n,k),av(n,k),atu(n,k),tmp(r,k))
        allocate(rx(r,r),ry(r,r),t(r,r),sw(r),v0(r,r),u0t(r,r),tauq(r),tauz(r))
        q=x
        z=y
        reason=8
        call dgeqrf(n,r,q,n,tauq,work,lwork,info)
        if(info/=0) return
        call dgeqrf(n,r,z,n,tauz,work,lwork,info)
        if(info/=0) return
        call upper_part(n,r,q,rx)
        call upper_part(n,r,z,ry)
        call dgemm('N','T',r,r,r,1d0,ry,r,rx,r,0d0,t,r)
        call small_svd(r,t,sw,v0,u0t,info)
        if(info/=0) return
        reason=check_spectrum(sw,k,0d0)
        if(reason/=0) return
        reason=8
        call expand_q(n,r,k,z,tauz,v0(:,1:k),v,info)
        if(info/=0) return
        call expand_q(n,r,k,q,tauq,transpose(u0t(1:k,:)),u,info)
        if(info/=0) return
        s=sw(1:k)
        call dgemm('T','N',r,k,n,1d0,y,n,v,n,0d0,tmp,r)
        call dgemm('N','N',n,k,r,1d0,x,n,tmp,r,0d0,av,n)
        call dgemm('T','N',r,k,n,1d0,x,n,u,n,0d0,tmp,r)
        call dgemm('N','N',n,k,r,1d0,y,n,tmp,r,0d0,atu,n)
        reason=check_vectors(n,k,s,u,v,av,atu)
        if(reason/=0) return
        vt=transpose(v)
        ok=.true.
    end subroutine
end module

! Compact ABI for TData (ldu=n, ldvt=k). No use of caller scratch.
subroutine pbc_square_trial(n,k,a,s,u,vt,ok,info,reason)
    use pbc_square_impl, only: square_project
    implicit none
    integer, intent(in) :: n,k
    real(8), intent(in) :: a(n,n)
    real(8), intent(out) :: s(k),u(n,k),vt(k,n)
    logical, intent(out) :: ok
    integer, intent(out) :: info,reason
    integer :: passes
    call square_project(n,k,a,s,u,vt,ok,info,reason,0,passes)
end subroutine

subroutine pbc_square_iterative(n,k,a,s,u,vt,ok,info,reason,passes)
    use pbc_square_impl, only: square_project
    implicit none
    integer, intent(in) :: n,k
    real(8), intent(in) :: a(n,n)
    real(8), intent(out) :: s(k),u(n,k),vt(k,n)
    logical, intent(out) :: ok
    integer, intent(out) :: info,reason,passes
    call square_project(n,k,a,s,u,vt,ok,info,reason,2,passes)
end subroutine

subroutine pbc_square_product(n,r,k,x,y,s,u,vt,ok,info,reason)
    use pbc_square_impl, only: square_product
    implicit none
    integer, intent(in) :: n,r,k
    real(8), intent(in) :: x(n,r),y(n,r)
    real(8), intent(out) :: s(k),u(n,k),vt(k,n)
    logical, intent(out) :: ok
    integer, intent(out) :: info,reason
    call square_product(n,r,k,x,y,s,u,vt,ok,info,reason)
end subroutine

module core
    use Tensor_type
    use Dimension_typede
    use datas
	use bond_op
    implicit none
     
    type :: terminal_factors
        type(node) :: site(3,3,2)
    end type
    private :: terminal_background, split_compact_child, side_lookup, terminal_view
    logical, parameter :: physical_square=D==9.and.Dc>=24.and.Dc<=32
    private :: finish_square_a, finish_square_b, check_square_matrix, square_legs
#ifdef PBC_SQUARE_STATS
    integer(8), private, save :: square_count(0:9,2,2)=0
    real(8), private, save :: square_elapsed(0:9,2,2)=0d0,square_attempt(0:9,2,2)=0d0
#endif

    private :: four_axes, four_pack, four_swap, four_compare
    private :: fuse_permute, fuse_transpose, fuse_pair_svd, split_four_tensor
    private :: t3_pack, t3_layout, t3_product, t3_identity, t3_absorb
    private :: terminal2_identity, terminal2_site, terminal2_reorder
contains
    
    ! Only a compact, nonterminal physical plaquette may discard the raw A.
    ! origin=1 for the initial layer, 2 for uncached impurity updates.
    subroutine first_plaquette(a1,a2,a3,a4,child,split_a,origin)
        type(Tensor), intent(in) :: a1,a2,a3,a4
        type(node), intent(inout) :: child
        logical, intent(in) :: split_a
        integer, intent(in) :: origin
        type(Tensor) :: usv(3)
        integer :: reason,side
        integer(8) :: start,finish,rate,attempt
        logical :: ok
#ifdef PBC_SQUARE_STATS
        call system_clock(start,rate)
#endif
        ok=.false.
        reason=9
#ifndef PBC_DISABLE_SQUARE
        if(physical_square.and.child%node_stat==0.and.child%A%getRank()==0) &
            call try_physical_square(a1,a2,a3,a4,split_a,usv,ok,reason)
#endif
#ifdef PBC_SQUARE_STATS
        call system_clock(attempt)
#endif
        if(ok) then
#ifdef PBC_CHECK_SQUARE
            call verify_physical_square(a1,a2,a3,a4,split_a,usv)
#endif
            if(split_a) then
                call finish_square_a(child,usv,Dc)
            else
                call finish_square_b(child,usv,Dc)
            endif
            ! release_sr_input returns early on empty A. Here the incoming
            ! bonds were present, but a full A was deliberately never built.
            call child%BR%deallocate()
            call child%BD%deallocate()
        else
            call contract4to1(a1,a2,a3,a4,child)
            call split_compact_child(child,split_a)
        endif
#ifdef PBC_SQUARE_STATS
        call system_clock(finish)
        side=merge(1,2,split_a)
        square_count(reason,side,origin)=square_count(reason,side,origin)+1
        square_elapsed(reason,side,origin)=square_elapsed(reason,side,origin)+dble(finish-start)/dble(rate)
        square_attempt(reason,side,origin)=square_attempt(reason,side,origin)+dble(attempt-start)/dble(rate)
#endif
    end subroutine

    subroutine dump_square_stats(phase)
        integer, intent(in) :: phase
#ifdef PBC_SQUARE_STATS
        integer :: i,j,h,fd
        open(newunit=fd,file='square_times.dat',status='unknown',position='append',action='write')
        do h=1,2
            do j=1,2
                do i=0,9
                    if(square_count(i,j,h)==0) cycle
                    write(fd,*) phase,h,j,i,square_count(i,j,h),square_elapsed(i,j,h),square_attempt(i,j,h)
                enddo
            enddo
        enddo
        close(fd)
        square_count=0
        square_elapsed=0d0
        square_attempt=0d0
#endif
    end subroutine

    logical function square_legs(t,legs)
        type(Tensor), intent(in) :: t
        character(*), intent(in) :: legs(3)
        integer :: i,j,seen(3),dims(3)
        square_legs=.false.
        if(t%getRank()/=3.or.t%getType()/=3) return
        seen=0
        dims=[D,D,Dc]
        do i=1,3
            do j=1,3
                if(t%getName(i)/=legs(j)) cycle
                if(t%dim(i)/=dims(j)) return
                seen(j)=seen(j)+1
            enddo
        enddo
        square_legs=all(seen==1)
    end function

    subroutine try_physical_square(a1,a2,a3,a4,split_a,usv,ok,reason)
        type(Tensor), intent(in) :: a1,a2,a3,a4
        logical, intent(in) :: split_a
        type(Tensor), intent(inout) :: usv(3)
        logical, intent(out) :: ok
        integer, intent(out) :: reason
        type(Tensor) :: xx,yy
        real(8), pointer :: x(:),y(:),u(:),s(:),vt(:)
        character(4) :: left(3),right(3)
        integer :: info,j
        ok=.false.
        reason=1
        if(.not.physical_square) return
        if(.not.square_legs(a1,['A1.r','A1.d','A1.s'])) return
        if(.not.square_legs(a2,['A2.l','A2.d','A2.s'])) return
        if(.not.square_legs(a3,['A3.l','A3.u','A3.s'])) return
        if(.not.square_legs(a4,['A4.r','A4.u','A4.s'])) return
        ! contract4to1 keeps (l,u,d,r) in that order. SVDTensor stably
        ! moves the two row labels forward. Column pairs carry the two
        ! original physical virtual bonds crossing each cut.
        if(split_a) then
            xx=contract(a4,'A4.r',a3,'A3.l')
            yy=contract(a1,'A1.r',a2,'A2.l')
            call xx%permute(['A4.s','A3.s','A4.u','A3.u'])
            call yy%permute(['A1.s','A2.s','A1.d','A2.d'])
            left=['A1.d','A1.r','A1.s']
            right=['A3.s','A3.l','A3.u']
        else
            xx=contract(a1,'A1.d',a4,'A4.u')
            yy=contract(a2,'A2.d',a3,'A3.u')
            call xx%permute(['A1.s','A4.s','A1.r','A4.r'])
            call yy%permute(['A2.s','A3.s','A2.l','A3.l'])
            left=['A2.l','A2.d','A2.s']
            right=['A4.s','A4.u','A4.r']
        endif
        call xx%pointer(x)
        call yy%pointer(y)
        if(size(x)/=Dc*Dc*D*D.or.size(y)/=Dc*Dc*D*D) return
        do j=1,3
            call usv(j)%empty()
        enddo
        call usv(1)%allocate([Dc,Dc,Dc],'real(kind=8)')
        call usv(2)%allocate([Dc],'real(kind=8)')
        call usv(3)%allocate([Dc,Dc,Dc],'real(kind=8)')
        call usv(1)%pointer(u)
        call usv(2)%pointer(s)
        call usv(3)%pointer(vt)
        call pbc_square_product(Dc*Dc,D*D,Dc,x,y,s,u,vt,ok,info,reason)
        if(.not.ok) return
        do j=1,3
            call usv(1)%setName(j,left(j))
            call usv(3)%setName(j,right(j))
        enddo
    end subroutine

    subroutine verify_physical_square(a1,a2,a3,a4,split_a,actual)
        type(Tensor), intent(in) :: a1,a2,a3,a4,actual(3)
        logical, intent(in) :: split_a
        type(node) :: tmp
        type(Tensor) :: ref(3)
        call contract4to1(a1,a2,a3,a4,tmp)
        if(split_a) then
            call tmp%A%setName('A.d','A1.d')
            call tmp%A%setName('A.r','A1.r')
            call tmp%A%setName('A.l','A3.l')
            call tmp%A%setName('A.u','A3.u')
            ref=tmp%A%SVDTensor('A1','A3',Dc)
        else
            call tmp%A%setName('A.l','A2.l')
            call tmp%A%setName('A.d','A2.d')
            call tmp%A%setName('A.u','A4.u')
            call tmp%A%setName('A.r','A4.r')
            ref=tmp%A%SVDTensor('A2','A4',Dc)
        endif
        call check_square_matrix(ref,actual)
    end subroutine

    subroutine check_square_matrix(ref,actual)
        use ieee_arithmetic, only: ieee_is_finite
        type(Tensor), intent(in) :: ref(3),actual(3)
        integer :: h,i,j,k,rows,cols,last
        real(8), pointer :: xr(:),yr(:),sr(:),xa(:),ya(:),sa(:)
        real(8), pointer :: vr(:,:),va(:,:)
        real(8), allocatable :: ur(:,:),ua(:,:),diff(:,:)
        real(8) :: err2,scale
        do h=1,3
            if(ref(h)%getRank()/=actual(h)%getRank()) error stop 'square rank'
            if(any(ref(h)%dim()/=actual(h)%dim())) error stop 'square shape'
            if(h==2) cycle
            do i=1,ref(h)%getRank()
                if(h==1.and.i==ref(h)%getRank()) cycle
                if(h==3.and.i==1) cycle
                if(ref(h)%getName(i)/=actual(h)%getName(i)) error stop 'square external leg'
            enddo
        enddo
        call ref(1)%pointer(xr)
        call ref(2)%pointer(sr)
        call ref(3)%pointer(yr)
        call actual(1)%pointer(xa)
        call actual(2)%pointer(sa)
        call actual(3)%pointer(ya)
        k=size(sr)
        scale=norm2(sr)
        if(.not.ieee_is_finite(scale).or.scale<=0d0) error stop 'square reference spectrum'
        if(.not.all(ieee_is_finite(sa)).or.norm2(sr-sa)>1d-11*scale) error stop 'square spectrum'
        rows=size(xr)/k
        cols=size(yr)/k
        vr(1:k,1:cols)=>yr
        va(1:k,1:cols)=>ya
        allocate(ur(rows,k),ua(rows,k))
        do i=1,k
            ur(:,i)=xr(1+(i-1)*rows:i*rows)*(sr(i)/scale)
            ua(:,i)=xa(1+(i-1)*rows:i*rows)*(sa(i)/scale)
        enddo
        err2=0d0
        do j=1,cols,64
            last=min(cols,j+63)
            diff=matmul(ur,vr(:,j:last))-matmul(ua,va(:,j:last))
            err2=err2+sum(diff*diff)
        enddo
        if(.not.ieee_is_finite(err2).or.sqrt(err2)>1d-10) error stop 'square retained matrix'
    end subroutine

    subroutine finish_square_a(T,USV,d0)
        type(node), intent(inout) :: T
        type(Tensor), intent(inout) :: USV(3)
        integer, intent(in) :: d0
        integer :: i
        double precision :: temp
        call T%B13%allocate([d0,d0],'real(kind=8)')
		call T%B13%eye()
		 
        do i=1,d0 
            temp=(USV(2)%di([i]))**bond_index
			call T%B13%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do

		 
		 
        call scale_svd_factors(USV,T%A1,T%A3)
        
        call T%A1%setName(T%A1%getRank(),'A1.s')
        call T%A3%setName(1,'A3.s')
		 
		!if(T%bond_stat==1) then
			T%A1=absorb_bond_rank3(T%A1,T%BR,'r')
			T%A1=absorb_bond_rank3(T%A1,T%BD,'d')
		!endif
		call T%A1%setName('A1')
		 
		T%node_stat=1
    end subroutine

    subroutine finish_square_b(T,USV,d0)
        type(node), intent(inout) :: T
        type(Tensor), intent(inout) :: USV(3)
        integer, intent(in) :: d0
        integer :: i
        double precision :: temp
        call T%B24%allocate([d0,d0],'real(kind=8)')
		call T%B24%eye()
		 
        do i=1,d0 
            temp=(USV(2)%di([i]))**bond_index
			call T%B24%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do
        call scale_svd_factors(USV,T%A2,T%A4)
        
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

    subroutine scale_svd_factors(usv,left,right)
        type(Tensor), intent(inout) :: usv(3),left,right
        double precision, pointer :: weights(:),u(:),v(:)
        integer :: k,j,width

        ! The singular index is last in U and first in VT in Fortran storage.
        left=usv(1)
        right=usv(3)
        call usv(2)%pointer(weights)
        call left%pointer(u)
        call right%pointer(v)
        k=size(weights)
        width=size(u)/k
        do j=1,k
            u((j-1)*width+1:j*width)=u((j-1)*width+1:j*width)*weights(j)
        enddo
        do j=1,size(v),k
            v(j:j+k-1)=v(j:j+k-1)*weights
        enddo
    end subroutine

    ! SR never serializes a spinconfig. Its nonterminal coarse layers
    ! are read only through the split, including by contract_with_defect.
    subroutine split_compact_child(child,split_a)
        type(node), intent(inout) :: child
        logical, intent(in) :: split_a
        if(split_a) then
            call svdA(child)
        else
            call svdB(child)
        endif
        call release_sr_input(child)
    end subroutine

    subroutine release_sr_input(child)
        type(node), intent(inout) :: child
        if(child%node_stat/=1) error stop 'SR release before split'
        if(child%A%getRank()==0) return  ! cache hit already contains just factors
        call child%A%deallocate()
        call child%BR%deallocate()
        call child%BD%deallocate()
    end subroutine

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
                    call coarse_grain_odd(spin%Tensor(i-1),spin%Tensor(i),spin%compact_sr.and.i<2*l-1)
                else
				    call coarse_grain_even(spin%Tensor(i-1),spin%Tensor(i),spin%compact_sr.and.i<2*l-1)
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
	 
	 
	! Preserve the original rotations, first-match impurity priority and BLAS
    ! order. Only identity bonds on the even-layer u,r,l,d layout qualify.
    type(Tensor) function contract_2x2(Tensor_in,contract_all,i0,j0) result(tout)
        type(tn) :: Tensor_in
        integer, intent(in), optional :: contract_all,i0,j0
        logical :: ok
#ifdef PBC_CHECK_TERMINAL2
        type(Tensor) :: ref
#endif
        ok=.false.
#ifndef PBC_DISABLE_TERMINAL2
        if(present(contract_all)) call try_terminal2(Tensor_in,contract_all,tout,ok,i0,j0)
#endif
        if(.not.ok) then
            tout=contract_2x2_ref(Tensor_in,contract_all,i0,j0)
            return
        endif
#ifdef PBC_CHECK_TERMINAL2
        ref=contract_2x2_ref(Tensor_in,contract_all,i0,j0)
        call check_terminal2(tout,ref)
#endif
    end function

    subroutine check_terminal2(actual,ref)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(Tensor), intent(in) :: actual,ref
        real(8), pointer :: x(:),y(:)
        integer :: i
        if(actual%getRank()/=ref%getRank()) error stop 'terminal2 rank'
        if(any(actual%dim()/=ref%dim())) error stop 'terminal2 shape'
        if(actual%getRank()==4) then
            do i=1,4
                if(actual%getName(i)/=ref%getName(i)) error stop 'terminal2 gradient keys'
            enddo
        endif
        call actual%pointer(x)
        call ref%pointer(y)
        do i=1,size(x)
            if(.not.ieee_is_finite(x(i)).or.transfer(x(i),0_8)/=transfer(y(i),0_8)) then
                print *, 'terminal2 mismatch rank, index, packed, original',ref%getRank(),i,x(i),y(i)
                error stop 'terminal2 bits'
            endif
        enddo
    end subroutine

    logical function terminal2_identity(bond,e,first,last) result(valid)
        type(Tensor), intent(in) :: bond
        integer, intent(in) :: e
        character(*), intent(in) :: first,last
        real(8), pointer :: data0(:)
        integer :: i,j
        valid=.false.
        if(bond%getRank()/=2.or.bond%getType()/=3) return
        if(bond%outNameFlag()/=1.or.any(bond%dim()/=e)) return
        if(.not.((bond%outDimName(1)==first.and.bond%outDimName(2)==last).or. &
                 (bond%outDimName(2)==first.and.bond%outDimName(1)==last))) return
        call bond%pointer(data0)
        do j=1,e
            do i=1,e
                if(data0(i+(j-1)*e)/=merge(1d0,0d0,i==j)) return
            enddo
        enddo
        valid=.true.
    end function

    subroutine terminal2_site(net,x,y,e,data0,ok)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(tn), intent(in), target :: net
        integer, intent(in) :: x,y
        integer, intent(inout) :: e
        real(8), pointer, intent(out) :: data0(:)
        logical, intent(out) :: ok
        type(node), pointer :: sel
        integer :: j
        ok=.false.
        sel=>net%Tt(x,y)
        do j=1,net%num_imp
            if(any(net%imp(j)%pos/=[x,y])) cycle
            sel=>net%imp(j)%nd
            exit
        enddo
        if(sel%A%getRank()/=4.or.sel%A%getType()/=3) return
        if(sel%A%outNameFlag()/=1) return
        if(e==0) e=sel%A%dim(1)
        if(e<2.or.e>64.or.any(sel%A%dim()/=e)) return
        if(sel%A%outDimName(1)/='u'.or.sel%A%outDimName(2)/='r'.or. &
           sel%A%outDimName(3)/='l'.or.sel%A%outDimName(4)/='d') return
        if(.not.terminal2_identity(sel%BR,e,'r','l')) return
        if(.not.terminal2_identity(sel%BD,e,'d','u')) return
        call sel%A%pointer(data0)
        ok=all(ieee_is_finite(data0))
    end subroutine

    subroutine terminal2_reorder(e,mode,x,y)
        integer, intent(in) :: e,mode
        real(8), intent(in) :: x(e,e,e,e)
        real(8), intent(out) :: y(e,e,e,e)
        integer :: i,j,k,h
        select case(mode)
        case(12) ! A12(u,r,l,d) -> (l,r,u,d)
            do h=1,e
                do k=1,e
                    do j=1,e
                        do i=1,e
                            y(k,j,i,h)=x(i,j,k,h)
                        enddo
                    enddo
                enddo
            enddo
        case(21) ! A21(u,r,l,d) -> (d,u,l,r)
            do j=1,e
                do k=1,e
                    do h=1,e
                        do i=1,e
                            y(h,i,k,j)=x(i,j,k,h)
                        enddo
                    enddo
                enddo
            enddo
        case(22) ! A22(u,r,l,d) -> (d,u,r,l)
            do k=1,e
                do j=1,e
                    do h=1,e
                        do i=1,e
                            y(h,i,j,k)=x(i,j,k,h)
                        enddo
                    enddo
                enddo
            enddo
        case(0) ! (u12,d12,l21,r21) -> (nabla.l,nabla.r,nabla.u,nabla.d)
            do k=1,e
                do j=1,e
                    do h=1,e
                        do i=1,e
                            y(h,k,j,i)=x(i,j,k,h)
                        enddo
                    enddo
                enddo
            enddo
        case default
            error stop 'terminal2 invalid permutation'
        end select
    end subroutine

    subroutine try_terminal2(net,mode,tout,ok,i0,j0)
        type(tn), target, intent(in) :: net
        integer, intent(in) :: mode
        type(Tensor), intent(inout) :: tout
        logical, intent(out) :: ok
        integer, optional, intent(in) :: i0,j0
        integer :: e,h,len4,x,y,stat
        logical :: valid
        real(8), pointer :: a11(:),a12(:),a21(:),a22(:),out(:)
        real(8), external :: ddot
        real(8), allocatable, save :: lhs(:),rhs(:),product0(:)
!$omp threadprivate(lhs,rhs,product0)
        ok=.false.
        if(mode/=0.and.mode/=1) return
        if(.not.allocated(net%Tt)) return
        if(any(shape(net%Tt)/=[2,2])) return
        if(net%num_imp>0) then
            if(.not.allocated(net%imp)) return
            if(net%num_imp>size(net%imp)) return
        endif
        x=1
        y=1
        if(mode==0) then
            if(.not.present(i0).or..not.present(j0)) return
            if(min(i0,j0)<1.or.max(i0,j0)>2) return
            x=3-i0
            y=3-j0
        endif
        e=0
        call terminal2_site(net,x,y,e,a11,valid)
        if(.not.valid) return
        call terminal2_site(net,x,3-y,e,a12,valid)
        if(.not.valid) return
        call terminal2_site(net,3-x,y,e,a21,valid)
        if(.not.valid) return
        if(mode==1) then
            call terminal2_site(net,3-x,3-y,e,a22,valid)
            if(.not.valid) return
        endif
        h=e*e
        len4=h*h
        if(allocated(lhs)) then
            if(size(lhs)<len4) deallocate(lhs,rhs,product0)
        endif
        if(.not.allocated(lhs)) then
            allocate(lhs(len4),rhs(len4),product0(len4),stat=stat)
            if(stat/=0) then
                if(allocated(lhs)) deallocate(lhs)
                if(allocated(rhs)) deallocate(rhs)
                if(allocated(product0)) deallocate(product0)
                return
            endif
        endif

        ! Identity absorption would first move r, then d to the tail.
        ! Pack directly from the incoming A, retaining both NN GEMMs.
        call fuse_permute(e,14,a11,lhs)
        call terminal2_reorder(e,12,a12,rhs)
        call dgemm('N','N',h,h,h,1d0,lhs,h,rhs,h,0d0,product0,h)
        call fuse_transpose(h,product0,lhs)
        call terminal2_reorder(e,21,a21,rhs)
        call dgemm('N','N',h,h,h,1d0,lhs,h,rhs,h,0d0,product0,h)
        call tout%empty()
        if(mode==1) then
            ! TNSP ProductTensor(vector,vector) allocates a length-one vector.
            call terminal2_reorder(e,22,a22,rhs)
            call tout%allocate([1],'real(kind=8)')
            call tout%pointer(out)
            out(1)=ddot(len4,product0,1,rhs,1)
        else
            call tout%allocate([e,e,e,e],'real(kind=8)')
            call tout%setName(1,'nabla.l')
            call tout%setName(2,'nabla.r')
            call tout%setName(3,'nabla.u')
            call tout%setName(4,'nabla.d')
            call tout%pointer(out)
            call terminal2_reorder(e,0,product0,out)
        endif
        ok=.true.
    end subroutine

    type(Tensor) function contract_2x2_ref(Tensor_in,contract_all,i0,j0) result(tout)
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
	 
	 
	type(Tensor) function contract_3x3(Tensor_in,contract_all,i0,j0,factors,memo) result(tout)
        type(trial_cache), optional, intent(inout) :: memo
        type(tn) :: Tensor_in
        type(terminal_factors), optional, intent(inout) :: factors
        integer, intent(in), optional :: contract_all,i0,j0
#ifdef PBC_CHECK_TERMINAL3
        type(Tensor) :: ref
#endif
#ifdef PBC_DISABLE_TERMINAL3
        tout=contract_3x3_ref(Tensor_in,contract_all,i0,j0,factors)
#else
        tout=contract_3x3_packed(Tensor_in,contract_all,i0,j0,factors,memo=memo)
#ifdef PBC_CHECK_TERMINAL3
        ! Use an independent background here so stale cache entries cannot mask errors.
        ref=contract_3x3_ref(Tensor_in,contract_all,i0,j0)
        call check_terminal3(tout,ref)
#endif
#endif
    end function

    subroutine check_terminal3(actual,ref)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(Tensor), intent(in) :: actual,ref
        real(8), pointer :: x(:),y(:)
        integer :: i
        if(actual%getRank()/=ref%getRank()) error stop 'terminal3 rank'
        if(any(actual%dim()/=ref%dim())) error stop 'terminal3 shape'
        if(actual%getRank()==4) then
            do i=1,4
                if(actual%getName(i)/=ref%getName(i)) error stop 'terminal3 gradient keys'
            enddo
        endif
        call actual%pointer(x)
        call ref%pointer(y)
        do i=1,size(x)
            if(.not.ieee_is_finite(x(i)).or.transfer(x(i),0_8)/=transfer(y(i),0_8)) then
                print *, 'terminal3 mismatch rank, index, packed, original',ref%getRank(),i,x(i),y(i)
                error stop 'terminal3 bits'
            endif
        enddo
    end subroutine

    ! Move the requested axes in exactly the caller's order. Other axes
    ! retain their original relative order on both sides of each NN DGEMM.
    subroutine t3_layout(a,keys,left_side,e,order,ok)
        type(Tensor), intent(in) :: a
        character(*), intent(in) :: keys(:)
        logical, intent(in) :: left_side
        integer, intent(in) :: e
        integer, intent(out) :: order(4)
        logical, intent(out) :: ok
        integer :: i,j,r,h,free0,pair0
        ok=.false.
        if(a%getType()/=3.or.a%outNameFlag()/=1) return
        if(any(a%dim()/=e)) return
        r=a%getRank()
        h=size(keys)
        order=0
        pair0=merge(r-h,0,left_side)
        free0=merge(0,h,left_side)
        do j=1,h
            do i=1,r
                if(a%getName(i)==keys(j)) exit
            enddo
            if(i>r.or.any(order==i)) return
            order(pair0+j)=i
        enddo
        do i=1,r
            if(any(order(pair0+1:pair0+h)==i)) cycle
            free0=free0+1
            order(free0)=i
        enddo
        ok=.true.
    end subroutine

    subroutine t3_pack(e,order,x,y)
        integer, intent(in) :: e,order(4)
        real(8), intent(in) :: x(*)
        real(8), intent(out) :: y(*)
        integer :: u(4),v(4),i,j,k,h,s,t,f
        v=[1,e,e*e,e**3]
        u=v(order)
        f=minloc(order,dim=1)
        if(f>2) then
            u([2,f])=u([f,2])
            v([2,f])=v([f,2])
        endif
        do h=0,e-1
            do k=0,e-1
                s=1+h*u(4)+k*u(3)
                t=1+h*v(4)+k*v(3)
                if(f==1) then
                    do j=0,e-1
                        y(t+j*e:t+j*e+e-1)=x(s+j*u(2):s+j*u(2)+e-1)
                    enddo
                else
                    do j=0,e-1
                        do i=0,e-1
                            y(t+j*v(2)+i)=x(s+j+i*u(1))
                        enddo
                    enddo
                endif
            enddo
        enddo
    end subroutine

    subroutine t3_product(dst,a,ka,b,kb,ok)
        type(Tensor), intent(inout) :: dst
        type(Tensor), intent(in) :: a,b
        character(*), intent(in) :: ka(:),kb(:)
        logical, intent(out) :: ok
        logical :: ready
        integer :: r,h,e,n2,len4,i,pa(4),pb(4),step0(3),stat
        real(8), pointer :: av(:),bv(:),z(:)
        real(8), external :: ddot
        real(8), allocatable, save :: lhs(:),rhs(:)
!$omp threadprivate(lhs,rhs)
        ok=.false.
        r=a%getRank()
        h=size(ka)
        if(r/=b%getRank().or.h/=size(kb)) return
        if(.not.((r==3.and.h==1).or.(r==4.and.(h==2.or.h==4)))) return
        e=a%dim(1)
        if(e<2.or.e>64) return
        call t3_layout(a,ka,.true.,e,pa,ready)
        if(.not.ready) return
        call t3_layout(b,kb,.false.,e,pb,ready)
        if(.not.ready) return
        n2=e*e
        len4=n2*n2
        if(allocated(lhs)) then
            if(size(lhs)<len4) deallocate(lhs,rhs)
        endif
        if(.not.allocated(lhs)) then
            allocate(lhs(len4),rhs(len4),stat=stat)
            if(stat/=0) then
                if(allocated(lhs)) deallocate(lhs)
                if(allocated(rhs)) deallocate(rhs)
                return
            endif
        endif
        if(r==3) then
            step0=[1,e,n2]
            call four_pack(a,[e,e,e],step0(pa(1:3)),lhs)
            call four_pack(b,[e,e,e],step0(pb(1:3)),rhs)
        else
            call a%pointer(av)
            call b%pointer(bv)
            call t3_pack(e,pa,av,lhs)
            call t3_pack(e,pb,bv,rhs)
        endif
        call dst%empty()
        if(h==4) then
            call dst%allocate([1],'real(kind=8)')
            call dst%pointer(z)
            z(1)=ddot(len4,lhs,1,rhs,1)
        else
            call dst%allocate([e,e,e,e],'real(kind=8)')
            do i=1,2
                call dst%setName(i,a%getName(pa(i)))
                call dst%setName(i+2,b%getName(pb(i+h)))
            enddo
            call dst%pointer(z)
            call dgemm('N','N',n2,n2,e**h,1d0,lhs,n2,rhs,e**h,0d0,z,n2)
        endif
        ok=.true.
    end subroutine

    logical function t3_identity(b,e,k1,k2) result(valid)
        type(Tensor), intent(in) :: b
        integer, intent(in) :: e
        character(*), intent(in) :: k1,k2
        real(8), pointer :: x(:)
        integer :: i,j
        valid=.false.
        if(b%getRank()/=2.or.b%getType()/=3) return
        if(b%outNameFlag()/=1.or.any(b%dim()/=e)) return
        if(b%getName(1)/=k1.or.b%getName(2)/=k2) return
        call b%pointer(x)
        do j=1,e
            do i=1,e
                if(x(i+(j-1)*e)/=merge(1d0,0d0,i==j)) return
            enddo
        enddo
        valid=.true.
    end function

    subroutine t3_absorb(a,br,bu,bl,bd,ok)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(Tensor), intent(inout) :: a
        type(Tensor), intent(in) :: br,bu,bl,bd
        logical, intent(out) :: ok
        integer :: e
        real(8), pointer :: x(:),y(:)
        type(Tensor), save :: packed
!$omp threadprivate(packed)
        ok=.false.
        if(a%getRank()/=4.or.a%getType()/=3) return
        e=a%dim(1)
        if(e<2.or.e>64.or.any(a%dim()/=e)) return
        if(a%outNameFlag()/=1) return
        if(any(a%outName()/=['A.l','A.u','A.d','A.r'])) return
        if(.not.t3_identity(br,e,'BB.u','BB.d')) return
        if(.not.t3_identity(bu,e,'BB.r','BB.l')) return
        if(.not.t3_identity(bl,e,'BB.u','BB.d')) return
        if(.not.t3_identity(bd,e,'BB.r','BB.l')) return
        call a%pointer(x)
        if(.not.all(ieee_is_finite(x))) return
        ! Four successive right multiplications append the surviving labels
        ! BB.d, BB.r, BB.u, BB.l from the original r,u,l,d legs respectively.
        call packed%empty()
        call packed%allocate([e,e,e,e],'real(kind=8)')
        call packed%pointer(y)
        call t3_pack(e,[4,2,1,3],x,y)
        call packed%setName(1,'T11.d')
        call packed%setName(2,'T11.r')
        call packed%setName(3,'T11.u')
        call packed%setName(4,'T11.l')
        nullify(x,y)
        a=packed
        ok=.true.
    end subroutine

    ! Only a single Heis_energy owns this cache. Each pair uses its own
    ! direction and a fixed pair of terminal sites. Zero denotes background.
    ! A slot for a changed leg is indexed by its physical site, independent
    ! of which of the two endpoints encoded it. Never reuse a two-flip case.
    subroutine side_lookup(net,memo,keys,slots,hits0)
        type(tn), intent(in) :: net
        type(trial_cache), optional, intent(inout) :: memo
        integer, intent(out) :: keys(2),slots(2)
        logical, intent(out) :: hits0(2)
        integer :: m(3,3),p(2),i,k,key,s
        keys=-1
        slots=0
        hits0=.false.
        if(.not.present(memo))return
        if(.not.memo%compact_sr.or..not.allocated(memo%coarse))return
        if(net%num_imp<=0.or..not.allocated(net%imp))return
        if(any(memo%flipped_site<=0).or.any(memo%flipped_site>n*n))return
        m=0
        do i=1,net%num_imp
            associate(a=>net%imp(i))
                if(a%imp_stat/=1.or.a%flip_mask<1.or.a%flip_mask>3)return
                if(any(a%pos<1).or.any(a%pos>3))return
                m(a%pos(1),a%pos(2))=ior(m(a%pos(1),a%pos(2)),a%flip_mask)
            end associate
        enddo
        p(1)=ior(m(1,3),m(2,3))
        p(2)=ior(m(1,2),m(1,3))
        if(.not.allocated(memo%side))then
            allocate(memo%side(2,9))
            memo%side_key=-1
            memo%side_next=2
        endif
        do k=1,2
            if(p(k)==3)cycle
            key=0
            if(p(k)/=0)key=memo%flipped_site(p(k))
            keys(k)=key
            if(key==0)then
                slots(k)=1
                hits0(k)=memo%side_key(k,1)==0
            else
                do s=2,9
                    if(memo%side_key(k,s)/=key)cycle
                    slots(k)=s
                    hits0(k)=.true.
                    exit
                enddo
                if(slots(k)==0)then
                    slots(k)=memo%side_next(k)
                    memo%side_next(k)=2+mod(slots(k)-1,8)
                endif
            endif
        enddo
#ifdef PBC_SIDE_TRACE
        memo%side_calls=memo%side_calls+1
        where(hits0) memo%side_hits=memo%side_hits+1
#endif
    end subroutine

    ! Use just the split when available. The (3,1) corner needs the raw A.
    subroutine terminal_view(dst,src,i,j)
        type(node),intent(out)::dst
        type(node),intent(in)::src
        integer,intent(in)::i,j
        if((i==3.and.j==1).or.src%node_stat/=1)then
            dst=src
        else
            if(mod(i+j,2)==0)then
                dst%A1=src%A1
                dst%A3=src%A3
                dst%B13=src%B13
            else
                dst%A2=src%A2
                dst%A4=src%A4
                dst%B24=src%B24
            endif
            dst%node_stat=1
        endif
    end subroutine


    type(Tensor) function contract_3x3_packed(Tensor_in,contract_all,i0,j0,factors,hits,memo) result(tout)
		implicit none
		type(tn) :: Tensor_in
        type(terminal_factors), optional, intent(inout) :: factors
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
        integer, optional, intent(out) :: hits
        logical :: used, hit_side(2), cheap
        type(trial_cache), optional, intent(inout) :: memo
        integer :: key_side(2), slot_side(2)
        cheap=.false.
        if(present(memo))cheap=contract_all==1.and.memo%compact_sr.and.allocated(memo%coarse)
        hit_side=.false.
        slot_side=0
        key_side=-1
        if(cheap)call side_lookup(Tensor_in,memo,key_side,slot_side,hit_side)
        if(present(hits)) hits=0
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
						
							call terminal_background(Tensor_in,i,j,i1,j1,w(i1,j1),factors)
						 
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
								if(cheap)then
                                    call terminal_view(w(i,j),Tensor_in%imp(i11)%nd,i,j)
                                else
                                    w(i,j)=Tensor_in%imp(i11)%nd
                                endif
						 
								iw=1
								exit
							endif
					 
						enddo
					endif
					 
					if(iw==0) then
						if(cheap)then
                            call terminal_view(w(i,j),Tensor_in%Tt(i,j),i,j)
                        else
                            call terminal_background(Tensor_in,i,j,i,j,w(i,j),factors)
                        endif
					 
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
		 
		 
		 
		if(.not.hit_side(1))then
        call t3_product(wi(1,2)%A,w(1,3)%A1,[w(1,3)%A1%getName('d')],w(2,3)%A4,[w(2,3)%A4%getName('u')],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            wi(1,2)%A=contract(w(1,3)%A1,w(1,3)%A1%getName('d'),w(2,3)%A4,w(2,3)%A4%getName('u'))
        endif
        endif
        wi(1,2)%BD=w(2,3)%B24
		call set_bond_name(wi(1,2)%BD,'BB','d')
		!wi(1,2)%bond_stat=1
		 
		 
		if(.not.hit_side(2))then
        call t3_product(wi(3,2)%A,w(1,2)%A4,[w(1,2)%A4%getName('r')],w(1,3)%A3,[w(1,3)%A3%getName('l')],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            wi(3,2)%A=contract(w(1,2)%A4,w(1,2)%A4%getName('r'),w(1,3)%A3,w(1,3)%A3%getName('l'))
        endif
        endif
        wi(3,2)%BR=w(1,3)%B13
		call set_bond_name(wi(3,2)%BR,'BB','r')
		wi(3,2)%BD=w(1,2)%B24
		call set_bond_name(wi(3,2)%BD,'BB','d')
		!wi(3,2)%bond_stat=1
		 
		

		 
		call svdB(wi(1,1))
		call set_bond_name(wi(1,1)%B24,'BB','r')
		 
		call svdA(wi(2,1))
		call set_bond_name(wi(2,1)%B13,'BB','u')
		 
		 
		
		if(hit_side(1))then
            associate(entry=>memo%side(1,slot_side(1)))
                wi(1,2)%A2=entry%A2
                wi(1,2)%A4=entry%A4
                wi(1,2)%B24=entry%B24
            end associate
        else
        call wi(1,2)%A%setName('A1.s','A2.l')
		call wi(1,2)%A%setName('A4.s','A2.d')
		call wi(1,2)%A%setName('A1.r','RR.r1')
		call wi(1,2)%A%setName('A4.r','RR.r2')
		call try_fused_split(wi(1,2)%A,'A2','RR',Dc,USV,used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            USV=wi(1,2)%A%SVDTensor('A2','RR',Dc)
        endif
		
		call init_bond(wi(1,2)%B24,'BB','r',Dc)
        do i=1,Dc
            temp=(USV(2)%di([i]))**bond_index
			call wi(1,2)%B24%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do

		call scale_svd_factors(USV,wi(1,2)%A2,wi(1,2)%A4)
		call wi(1,2)%A2%setName(wi(1,2)%A2%getRank(),'A2.s')
		call wi(1,2)%A4%setName(1,'A4.s')
            if(slot_side(1)>0)then
                associate(entry=>memo%side(1,slot_side(1)))
                    entry%A2=wi(1,2)%A2
                    entry%A4=wi(1,2)%A4
                    entry%B24=wi(1,2)%B24
                end associate
                memo%side_key(1,slot_side(1))=key_side(1)
            endif
        endif
			 
		 
		if(hit_side(2))then
            associate(entry=>memo%side(2,slot_side(2)))
                wi(3,2)%A1=entry%A1
                wi(3,2)%A3=entry%A3
                wi(3,2)%B13=entry%B13
            end associate
        else
        call wi(3,2)%A%setName('A4.s','A1.d')
		call wi(3,2)%A%setName('A3.s','A1.r')
		call wi(3,2)%A%setName('A4.u','UU.u1')
		call wi(3,2)%A%setName('A3.u','UU.u2')
		call try_fused_split(wi(3,2)%A,'A1','UU',Dc,USV,used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            USV=wi(3,2)%A%SVDTensor('A1','UU',Dc)
        endif
		
		call init_bond(wi(3,2)%B13,'BB','u',Dc) 
		
        do i=1,Dc 
            temp=(USV(2)%di([i]))**bond_index
			call wi(3,2)%B13%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do
		 
		call scale_svd_factors(USV,wi(3,2)%A1,wi(3,2)%A3)
		call wi(3,2)%A1%setName(wi(3,2)%A1%getRank(),'A1.s')
		call wi(3,2)%A3%setName(1,'A3.s')
            if(slot_side(2)>0)then
                associate(entry=>memo%side(2,slot_side(2)))
                    entry%A1=wi(3,2)%A1
                    entry%A3=wi(3,2)%A3
                    entry%B13=wi(3,2)%B13
                end associate
                memo%side_key(2,slot_side(2))=key_side(2)
            endif
        endif
			 
	 
			
		A11=absorb_bond_rank3(wi(3,2)%A1,wi(3,2)%BR,'r')
		A11=absorb_bond_rank3(A11,wi(3,2)%BD,'d')
		call A11%setName('A1')
		 
		A22=absorb_bond_rank3(wi(1,2)%A2,wi(1,2)%BD,'d')
		call A22%setName('A2')
		 
		call contract4to1(A11,A22,wi(2,1)%A3,wi(1,1)%A4,w11)
		call t3_absorb(w11%A,wi(2,1)%B13,wi(1,2)%B24,wi(3,2)%B13,wi(1,1)%B24,used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            w11%A=contract(w11%A,'A.r',wi(2,1)%B13,'BB.u')
		w11%A=contract(w11%A,'A.u',wi(1,2)%B24,'BB.l')
		w11%A=contract(w11%A,'A.l',wi(3,2)%B13,'BB.d')
		w11%A=contract(w11%A,'A.d',wi(1,1)%B24,'BB.r')
		call w11%A%setName('T11')
        endif
			 
			 
		call set_bond_name(w(1,1)%B13,'BB','r') 
		A33=contract(w(1,1)%A3,'A3.s',w(1,1)%B13,'BB.l')
		!A22=contract(wi(1,1)%A2,wi(1,1)%A2%getName('d'),w(2,1)%B24,'BB.u')
		!A33=contract(w(2,1)%A2,w(2,1)%A2%getName('d'),w(2,1)%BD,w(2,1)%BD%getName('d'))
		!A44=contract(wi(1,2)%A4,'RR.r2',w(2,3)%BR,w(2,3)%BR%getName('l'))
		
		
		call t3_product(w1,wi(1,2)%A4,['RR.r1'],A33,[A33%getName('l')],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            w1=contract(wi(1,2)%A4,'RR.r1',A33,A33%getName('l'))
        endif
		call wi(1,1)%A2%setName('A2.l','A2.l1')
		call t3_product(w2,w(2,1)%A2,['A2.s'],wi(1,1)%A2,['A2.d'],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            w2=contract(w(2,1)%A2,'A2.s',wi(1,1)%A2,'A2.d')
        endif
		call t3_product(w12%A,w1,[w1%getName('r2'),'BB.r'],w2,['A2.l ','A2.l1'],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            w12%A=contract(w1,[w1%getName('r2'),'BB.r'],w2,['A2.l ','A2.l1'])
        endif
		call w12%A%setName('A2.d','T12.d')
		call w12%A%setName('A2.s','T12.r')
		call w12%A%setName('A3.u','T12.u')
		call w12%A%setName('A4.s','T12.l')
	
		
		
		 
		 
		 
		call t3_product(w1,wi(3,2)%A3,['UU.u1'],w(3,2)%A2,[w(3,2)%A2%getName('d')],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            w1=contract(wi(3,2)%A3,'UU.u1',w(3,2)%A2,w(3,2)%A2%getName('d'))
        endif
		call wi(2,1)%A1%setName('A1.d','A1.d1')
		call t3_product(w2,w(3,3)%A1,['A1.s'],wi(2,1)%A1,['A1.r'],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            w2=contract(w(3,3)%A1,'A1.s',wi(2,1)%A1,'A1.r')
        endif
		call t3_product(w21%A,w1,[w1%getName('u2'),'A2.s'],w2,['A1.d ','A1.d1'],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            w21%A=contract(w1,[w1%getName('u2'),'A2.s'],w2,['A1.d ','A1.d1'])
        endif
		call w21%A%setName(w21%A%getName('l'),'T21.l')
		call w21%A%setName('A3.s','T21.d')
		call w21%A%setName(w21%A%getName('r'),'T21.r')
		call w21%A%setName('A1.s','T21.u')
		 
		 
		call t3_product(w1,w11%A,['T11.l','T11.r'],w12%A,['T12.r','T12.l'],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            w1=contract(w11%A,['T11.l','T11.r'],w12%A,['T12.r','T12.l'])
        endif
		call t3_product(tout,w1,['T11.u','T11.d'],w21%A,['T21.d','T21.u'],used)
        if(used) then
            if(present(hits)) hits=hits+1

        else
            tout=contract(w1,['T11.u','T11.d'],w21%A,['T21.d','T21.u'])
        endif
		 
		if(contract_all==1) then
			 
			call t3_product(ww,tout,['T12.d','T12.u','T21.l','T21.r'],w(3,1)%A,[w(3,1)%A%getName('u'),w(3,1)%A%getName('d'),&
			&w(3,1)%A%getName('r'),w(3,1)%A%getName('l')],used)
        if(used) then
            if(present(hits)) hits=hits+1
            tout=ww
        else
            tout=contract(tout,['T12.d','T12.u','T21.l','T21.r'],w(3,1)%A,[w(3,1)%A%getName('u'),w(3,1)%A%getName('d'),&
			&w(3,1)%A%getName('r'),w(3,1)%A%getName('l')])
        endif
			 
			 
			!call tout%setName('Tout')
			
		else
			call tout%setName('T12.u','nabla.d')
			call tout%setName('T12.d','nabla.u')
			call tout%setName('T21.l','nabla.r')
			call tout%setName('T21.r','nabla.l')
			 
			call tout%permute(['nabla.l','nabla.r','nabla.u','nabla.d'])
		endif
		 
	
		 
	end function
    type(Tensor) function contract_3x3_ref(Tensor_in,contract_all,i0,j0,factors) result(tout)
		implicit none
		type(tn) :: Tensor_in
        type(terminal_factors), optional, intent(inout) :: factors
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
						
							call terminal_background(Tensor_in,i,j,i1,j1,w(i1,j1),factors)
						 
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
						call terminal_background(Tensor_in,i,j,i,j,w(i,j),factors)
					 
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

		call scale_svd_factors(USV,wi(1,2)%A2,wi(1,2)%A4)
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
		 
		call scale_svd_factors(USV,wi(3,2)%A1,wi(3,2)%A3)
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
    
    
   
	 
    ! Only unchanged background nodes are eligible. The translated defect
    ! changes which of the two SVD orientations a given original site needs.
    subroutine terminal_background(layer,i,j,row,col,w,factors)
        type(tn), intent(in) :: layer
        integer, intent(in) :: i,j,row,col
        type(node), intent(out) :: w
        type(terminal_factors), optional, intent(inout) :: factors
        integer :: orientation
        if(.not.present(factors).or.(row==3.and.col==1)) then
            w=layer%Tt(i,j)
            return
        endif
        orientation=1+mod(row+col,2)
        associate(slot=>factors%site(i,j,orientation))
            if(slot%node_stat==0) then
                slot=layer%Tt(i,j)
                if(slot%node_stat==0) then
                    if(orientation==1) then
                        call svdA(slot)
                    else
                        call svdB(slot)
                    endif
                endif
            endif
            w=slot
        end associate
    end subroutine

    subroutine coarse_grain_odd(Tensor1, Tensor2, compact_sr)
        implicit none
        type(tn) :: Tensor1, Tensor2
        logical, optional, intent(in) :: compact_sr
        logical :: compact_child
        integer :: i,j,k,k1,j1
        integer :: n1,n2
		type(Tensor) :: A11,A22,A33,A44 
        compact_child=.false.
        if(present(compact_sr)) compact_child=compact_sr
         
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
			 
			

            ! Physical plaquette contraction follows BR/BD assignment.
			 
            
			 
			
			Tensor2%Tt(k,j1/2)%BR=Tensor1%Tt(k1,j1)%B13
			call set_bond_name(Tensor2%Tt(k,j1/2)%BR,'T'+k+'_'+(j1/2),'r')
			 
			 
			Tensor2%Tt(k,j1/2)%BD=Tensor1%Tt(k1,j)%B24
			call set_bond_name(Tensor2%Tt(k,j1/2)%BD,'T'+k+'_'+(j1/2),'d')
                if(physical_square.and.compact_child.and.n1==n) then
                    call first_plaquette(Tensor1%Tt(k,j)%A1,Tensor1%Tt(k,j1)%A2,Tensor1%Tt(k1,j1)%A3,Tensor1%Tt(k1,j)%A4,Tensor2%Tt(k,j1/2),mod(k,2)==0,1)
                else
                    call contract4to1(Tensor1%Tt(k,j)%A1,Tensor1%Tt(k,j1)%A2,Tensor1%Tt(k1,j1)%A3,Tensor1%Tt(k1,j)%A4,Tensor2%Tt(k,j1/2))
                    if(compact_child) call split_compact_child(Tensor2%Tt(k,j1/2),mod(k,2)==0)
                endif
			 
			!Tensor2%Tt(k,j1/2)%bond_stat=1
                 
        end do
        end do
        
        do k=2,n1,2
            do j=2,n1,2
                k1=k+1
                j1=j+1
                if(k==n1) k1=1
                if(j==n1) j1=1
				 
				

				! Physical plaquette contraction follows BR/BD assignment.
                
                
				Tensor2%Tt(k,j/2)%BR=Tensor1%Tt(k1,j1)%B13
				call set_bond_name(Tensor2%Tt(k,j/2)%BR,'T'+k+'_'+(j/2),'r')
				 
				 
				Tensor2%Tt(k,j/2)%BD=Tensor1%Tt(k1,j)%B24
				call set_bond_name(Tensor2%Tt(k,j/2)%BD,'T'+k+'_'+(j/2),'d')
                if(physical_square.and.compact_child.and.n1==n) then
                    call first_plaquette(Tensor1%Tt(k,j)%A1,Tensor1%Tt(k,j1)%A2,Tensor1%Tt(k1,j1)%A3,Tensor1%Tt(k1,j)%A4,Tensor2%Tt(k,j/2),mod(k,2)==0,1)
                else
                    call contract4to1(Tensor1%Tt(k,j)%A1,Tensor1%Tt(k,j1)%A2,Tensor1%Tt(k1,j1)%A3,Tensor1%Tt(k1,j)%A4,Tensor2%Tt(k,j/2))
                    if(compact_child) call split_compact_child(Tensor2%Tt(k,j/2),mod(k,2)==0)
                endif
				 
				 
				!Tensor2%Tt(k,j/2)%bond_stat=1

            end do
        end do
        
        Tensor2%tn_stat=1
                
    end subroutine
	 
    subroutine coarse_grain_even(Tensor1, Tensor2, compact_sr)
        implicit none
        type(tn) :: Tensor1, Tensor2
        logical, optional, intent(in) :: compact_sr
        logical :: compact_child
        integer :: j,k,k1,j1,k2,j2
        integer :: n1,n2
        type(Tensor) :: A11,A22,A33,A44
        compact_child=.false.
        if(present(compact_sr)) compact_child=compact_sr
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
                if(compact_child) call split_compact_child(Tensor2%Tt(k1,j),mod(k1+j,2)==0)
				
				 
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
    


! SVDcutoff_name first assigns the full tensor and calls forward(name_u).
    ! Match its stable order exactly, without changing the last DGEMM or
    ! exchanging left and right singular vectors for a transposed matrix.
    subroutine split_four_tensor(a,name_u,name_v,cut,usv)
        type(Tensor), intent(inout) :: a,usv(3)
        character(*), intent(in) :: name_u,name_v
        integer, intent(in) :: cut
        logical :: ok
#ifdef PBC_CHECK_FUSE
        type(Tensor) :: saved,ref(3)
        saved=a
#endif
        ok=.false.
#ifndef PBC_DISABLE_FUSE
        call try_fused_split(a,name_u,name_v,cut,usv,ok)
#endif
        if(.not.ok) then
            usv=a%SVDTensor(name_u,name_v,cut)
            return
        endif
#ifdef PBC_CHECK_FUSE
        call four_compare(a,saved)
        ref=saved%SVDTensor(name_u,name_v,cut)
        call check_fused_split(usv,ref)
#endif
    end subroutine

    subroutine check_fused_split(actual,ref)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(Tensor), intent(in) :: actual(3),ref(3)
        real(8), pointer :: x(:),y(:)
        integer :: h,i
        do h=1,3
            if(actual(h)%getRank()/=ref(h)%getRank()) error stop 'fused split rank'
            if(any(actual(h)%dim()/=ref(h)%dim())) error stop 'fused split shape'
            if(h/=2) then
                do i=1,actual(h)%getRank()
                    ! The fresh singular leg has no public name until the caller sets it.
                    if(h==1.and.i==actual(h)%getRank()) cycle
                    if(h==3.and.i==1) cycle
                    if(actual(h)%getName(i)/=ref(h)%getName(i)) error stop 'fused split key'
                enddo
            endif
            call actual(h)%pointer(x)
            call ref(h)%pointer(y)
            do i=1,size(x)
                if(.not.ieee_is_finite(x(i)).or.transfer(x(i),0_8)/=transfer(y(i),0_8)) then
                    print *, 'fused split factor, element, packed, reference',h,i,x(i),y(i)
                    error stop 'fused split bits'
                endif
            enddo
        enddo
    end subroutine

    subroutine try_fused_split(a,name_u,name_v,cut,usv,ok)
        type(Tensor), intent(inout) :: a,usv(3)
        character(*), intent(in) :: name_u,name_v
        integer, intent(in) :: cut
        logical, intent(out) :: ok
        type(Tensor), save :: packed
!$omp threadprivate(packed)
        real(8), pointer :: x(:),y(:)
        integer :: side,order(4),nu,nv,i,mode
        ok=.false.
        if(a%getRank()/=4.or.a%getType()/=3) return
        side=a%dim(1)
        if(side<2.or.side>64.or.any(a%dim()/=side)) return
        if(cut<1.or.cut>side*side) return
        nu=0
        nv=0
        do i=1,4
            if(a%outTensorName(i)==name_u) then
                nu=nu+1
                if(nu>2) return
                order(nu)=i
            else if(a%outTensorName(i)==name_v) then
                nv=nv+1
                if(nv>2) return
                order(2+nv)=i
            else
                return
            endif
        enddo
        if(nu/=2.or.nv/=2) return
        mode=10*order(1)+order(2)
        if(mode==12) then
            ! TNSP fuse/split only edit rank and TenDim, including leg names.
            ! SVDroutine reads the input. Its destructive fallback makes a copy.
            call fuse_pair_svd(a,cut,usv)
            call a%split()
        else
            call packed%empty()
            call packed%allocate([side,side,side,side],'real(kind=8)')
            do i=1,4
                call packed%setName(i,a%getName(order(i)))
            enddo
            call a%pointer(x)
            call packed%pointer(y)
            if(mode==34) then
                call fuse_transpose(side*side,x,y)
            else
                call fuse_permute(side,mode,x,y)
            endif
            nullify(x,y)
            call fuse_pair_svd(packed,cut,usv)
        endif
        ok=.true.
    end subroutine

    subroutine fuse_pair_svd(a,cut,usv)
        type(Tensor), intent(inout) :: a,usv(3)
        integer, intent(in) :: cut
        call a%fuse(1,2)
        call a%fuse(2,3)
        call a%SVDroutine(usv(1),usv(2),usv(3),cut)
        call usv(1)%split()
        call usv(3)%split()
    end subroutine

    ! Pairs (3,4) and (1,2) exchange roles. Transpose in cache-sized tiles.
    subroutine fuse_transpose(ext,x,y)
        integer, intent(in) :: ext
        real(8), intent(in) :: x(ext,ext)
        real(8), intent(out) :: y(ext,ext)
        integer :: i,j,i0,j0
        do i0=1,ext,16
            do j0=1,ext,16
                do i=i0,min(i0+15,ext)
                    do j=j0,min(j0+15,ext)
                        y(j,i)=x(i,j)
                    enddo
                enddo
            enddo
        enddo
    end subroutine

    ! Mode encodes the two original row axes in ascending order. The other
    ! two stay in their original order, including on the even rotated layer.
    subroutine fuse_permute(e,mode,x,y)
        integer, intent(in) :: e,mode
        real(8), intent(in) :: x(e,e,e,e)
        real(8), intent(out) :: y(e,e,e,e)
        integer :: i,j,k,h
        select case(mode)
        case(13)
            do h=1,e
                do j=1,e
                    do k=1,e
                        y(:,k,j,h)=x(:,j,k,h)
                    enddo
                enddo
            enddo
        case(14)
            do k=1,e
                do j=1,e
                    do h=1,e
                        y(:,h,j,k)=x(:,j,k,h)
                    enddo
                enddo
            enddo
        case(23)
            do h=1,e
                do k=1,e
                    do i=1,e
                        do j=1,e
                            y(j,k,i,h)=x(i,j,k,h)
                        enddo
                    enddo
                enddo
            enddo
        case(24)
            do k=1,e
                do h=1,e
                    do i=1,e
                        do j=1,e
                            y(j,h,i,k)=x(i,j,k,h)
                        enddo
                    enddo
                enddo
            enddo
        case default
            error stop 'fused split unsupported axis order'
        end select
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
		 
		call split_four_tensor(T%A,'A1','A3',d0,USV)
		 
		 
		call T%B13%allocate([d0,d0],'real(kind=8)')
		call T%B13%eye()
		 
        do i=1,d0 
            temp=(USV(2)%di([i]))**bond_index
			call T%B13%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do

		 
		 
        call scale_svd_factors(USV,T%A1,T%A3)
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
		 
        call split_four_tensor(T%A,'A2','A4',d0,USV)
		 
		call T%B24%allocate([d0,d0],'real(kind=8)')
		call T%B24%eye()
		 
        do i=1,d0 
            temp=(USV(2)%di([i]))**bond_index
			call T%B24%setValue([i,i],temp)
			 
			temp=(USV(2)%di([i]))**((1.0d0-bond_index)/2.0d0)
            call USV(2)%setValue([i],temp)
        end do
        call scale_svd_factors(USV,T%A2,T%A4)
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



    
subroutine four_axes(a,labels,ext,stride,ok)
        type(Tensor), intent(in) :: a
        character(*), intent(in) :: labels(3)
        integer, intent(out) :: ext(3),stride(3)
        logical, intent(inout) :: ok
        integer :: i,j,step_size
        if(.not.ok) return
        ok=.false.
        if(a%getRank()/=3.or.a%getType()/=3) return
        ext=0
        step_size=1
        do i=1,3
            do j=1,3
                if(a%getName(i)==labels(j)) then
                    ext(j)=a%dim(i)
                    stride(j)=step_size
                    exit
                endif
            enddo
            if(j>3) return
            step_size=step_size*a%dim(i)
        enddo
        ok=all(ext>0)
    end subroutine

    subroutine four_pack(a,h,stride,out)
        type(Tensor), intent(in) :: a
        integer, intent(in) :: h(3),stride(3)
        real(8), intent(out) :: out(h(1),h(2),h(3))
        real(8), pointer :: val(:)
        integer :: i,j,k,off
        call a%pointer(val)
        do k=1,h(3)
            do j=1,h(2)
                off=1+(j-1)*stride(2)+(k-1)*stride(3)
                do i=1,h(1)
                    out(i,j,k)=val(off+(i-1)*stride(1))
                enddo
            enddo
        enddo
    end subroutine

    subroutine four_swap(m,n,p,q,src,dst,flip1,flip2)
        integer, intent(in) :: m,n,p,q
        logical, intent(in) :: flip1,flip2
        real(8), intent(in) :: src(m*n,p*q)
        real(8), intent(out) :: dst(m,p,n,q)
        integer :: i,j,h,l0,b
        do l0=1,q
            do j=1,n
                do h=1,p
                    b=merge(l0+(h-1)*q,h+(l0-1)*p,flip2)
                    if (flip1) then
                        do i=1,m
                            dst(i,h,j,l0)=src(j+(i-1)*n,b)
                        enddo
                    else
                        dst(:,h,j,l0)=src((j-1)*m+1:j*m,b)
                    endif
                enddo
            enddo
        enddo
    end subroutine

    subroutine try_contract4(A1,A2,A3,A4,T,ok)
        type(Tensor), intent(in) :: A1,A2,A3,A4
        type(node), intent(inout) :: T
        logical, intent(out) :: ok
        integer :: ext(3,4),stride(3,4),k0,d0,m,h,p,stat
        logical :: flip(4)
        real(8), pointer :: result_data(:)
        ! One cache per MPI process, or per OpenMP thread if used.
        real(8), allocatable, save :: left(:),right(:),raw(:),upper(:),lower(:)
!$omp threadprivate(left,right,raw,upper,lower)
        ok=.true.
        call four_axes(A1,['A1.s','A1.d','A1.r'],ext(:,1),stride(:,1),ok)
        call four_axes(A2,['A2.l','A2.s','A2.d'],ext(:,2),stride(:,2),ok)
        call four_axes(A3,['A3.l','A3.u','A3.s'],ext(:,3),stride(:,3),ok)
        call four_axes(A4,['A4.u','A4.s','A4.r'],ext(:,4),stride(:,4),ok)
        if(.not.ok) return
        ok=.false.
        k0=ext(1,1)
        d0=ext(2,1)
        if(min(k0,d0)<2.or.max(k0,d0)>64) return
        if(ext(3,1)/=d0.or.any(ext(:,2)/=[d0,k0,d0]).or.any(ext(:,3)/=[d0,d0,k0]) &
           .or.any(ext(:,4)/=[d0,k0,d0])) return
        m=k0*d0
        h=k0*k0
        p=d0*d0
        if(allocated(raw)) then
            if(size(raw)<m*m.or.size(left)<m*d0) deallocate(left,right,raw,upper,lower)
        endif
        if(.not.allocated(raw)) then
            allocate(left(m*d0),right(m*d0),raw(m*m),upper(m*m),lower(m*m),stat=stat)
            if(stat/=0) then
                if(allocated(left)) deallocate(left)
                if(allocated(right)) deallocate(right)
                if(allocated(raw)) deallocate(raw)
                if(allocated(upper)) deallocate(upper)
                if(allocated(lower)) deallocate(lower)
                return
            endif
        endif
        ! TNSP preserves the relative order of both uncontracted axes.
        ! Preserve their actual storage order, including BLAS row/column
        ! placement, until AFTER the first two matrix products.
        do stat=1,4
            if (stat==1.or.stat==4) then
                flip(stat)=stride(1,stat)>stride(2,stat)
                if(flip(stat)) then
                    ext(1:2,stat)=ext(2:1:-1,stat)
                    stride(1:2,stat)=stride(2:1:-1,stat)
                endif
            else
                flip(stat)=stride(2,stat)>stride(3,stat)
                if(flip(stat)) then
                    ext(2:3,stat)=ext(3:2:-1,stat)
                    stride(2:3,stat)=stride(3:2:-1,stat)
                endif
            endif
        enddo
        call four_pack(A1,ext(:,1),stride(:,1),left)
        call four_pack(A2,ext(:,2),stride(:,2),right)
        call dgemm('N','N',m,m,d0,1d0,left,m,right,d0,0d0,raw,m)
        call four_swap(k0,d0,k0,d0,raw,upper,flip(1),flip(2))
        ! Lower row (y,d,w)(w,z,r) -> (y,d,z,r) -> (y,z,d,r).
        call four_pack(A4,ext(:,4),stride(:,4),left)
        call four_pack(A3,ext(:,3),stride(:,3),right)
        call dgemm('N','N',m,m,d0,1d0,left,m,right,d0,0d0,raw,m)
        call four_swap(d0,k0,d0,k0,raw,lower,flip(4),flip(3))
        call T%A%empty()
        call T%A%allocate([k0,k0,k0,k0],'real(kind=8)')
        call T%A%setName(1,'A.l')
        call T%A%setName(2,'A.u')
        call T%A%setName(3,'A.d')
        call T%A%setName(4,'A.r')
        call T%A%pointer(result_data)
        call dgemm('N','N',h,h,p,1d0,upper,h,lower,p,0d0,result_data,h)
        ok=.true.
    end subroutine

    subroutine four_compare(actual,reference)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(Tensor), intent(in) :: actual,reference
        real(8), pointer :: av(:),rv(:)
        integer :: j
        if(actual%getRank()/=4.or.reference%getRank()/=4) error stop 'four rank'
        if(any(actual%dim()/=reference%dim())) error stop 'four extents'
        do j=1,4
            if(actual%getName(j)/=reference%getName(j)) error stop 'four labels'
        enddo
        call actual%pointer(av)
        call reference%pointer(rv)
        do j=1,size(av)
            if(.not.ieee_is_finite(av(j)).or.transfer(av(j),0_8)/=transfer(rv(j),0_8)) then
                print *, 'four mismatch',j,av(j),rv(j)
                error stop 'four value'
            endif
        enddo
    end subroutine

    subroutine contract4to1(A1,A2,A3,A4,T)
        type(Tensor) :: A1,A2,A3,A4
        type(node) :: T
        logical :: ok
#ifdef PBC_CHECK_FOUR
        type(node) :: reference
#endif
        ok=.false.
#ifndef PBC_DISABLE_FOUR
        call try_contract4(A1,A2,A3,A4,T,ok)
#endif
        if(.not.ok) then
            call contract4to1_ref(A1,A2,A3,A4,T)
            return
        endif
#ifdef PBC_CHECK_FOUR
        call contract4to1_ref(A1,A2,A3,A4,reference)
        call four_compare(T%A,reference%A)
#endif
    end subroutine

    subroutine contract4to1_ref(A1,A2,A3,A4,T)
  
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
