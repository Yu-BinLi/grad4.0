! Real thin factors from the unmodified matrix. On rejection TData performs
! its existing truncated/full LAPACK route on a fresh destructive copy.
subroutine pbc_thin_gram(m,n,k,a,s,u,vt,reason)
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: m,n,k
    real(real64), intent(in) :: a(m,n)
    real(real64), intent(out) :: u(m,k),s(k),vt(k,n)
    integer, intent(out) :: reason
    real(real64), allocatable :: gram(:,:),vec(:,:),left(:,:),res(:,:),orth(:,:),eval(:),w(:)
    integer, allocatable :: iw(:),support(:)
    integer :: r,t,i,j,nfound,info
    integer :: cert_code,cert_powers
    real(8) :: cert_time
    real(real64) :: amax,sigma,normerr
    character :: op,tr
    reason=1
    r=min(m,n)
    t=max(m,n)
    if(k<1.or.k>=r) return
    amax=maxval(abs(a))
    if(.not.ieee_is_finite(amax).or.amax<1d-90.or.amax>1d90) return
    op=merge('N','T',m>=n)
    tr=merge('T','N',m>=n)
    allocate(gram(r,r),vec(r,k+1),eval(r),w(40*r),iw(12*r),support(2*r))
    ! Only a square k^2 by k^2. Build a Gram only after rejection.
    if(m==n.and.n==k*k.and.any(k==[20,24,28,32])) then
        call pbc_try_gram(n,k,a,gram,s,u,vt,cert_code,cert_powers,cert_time,merge(24,10,k==32),14)
        call krylov_hist(cert_code,cert_powers)
        if(cert_code==0) then
            reason=0
            return
        endif
    endif
    call dsyrk('U',tr,r,t,1d0,a,m,0d0,gram,r)
    do i=1,r
        if(.not.ieee_is_finite(gram(i,i))) return
    enddo
    reason=2
    call dsyevr('V','I','U',r,gram,r,0d0,0d0,r-k,r,0d0,nfound,eval,vec,r,support,w,size(w),iw,size(iw),info)
    if(info/=0.or.nfound/=k+1) return
    if(.not.all(ieee_is_finite(eval(1:nfound)))) return
    reason=3
    if(eval(nfound)<=0d0.or.eval(2)<=1d-4*eval(nfound)) return
    reason=4
    if(eval(2)-eval(1)<=1d-5*eval(nfound)) return
    allocate(left(t,k),orth(k,k),res(r,k))
    call dgemm(op,'N',t,k,r,1d0,a,m,vec(1,2),r,0d0,left,t)
    reason=5
    do j=1,k
        sigma=norm2(left(:,j))
        if(.not.ieee_is_finite(sigma).or.sigma<=0d0) return
        left(:,j)=left(:,j)/sigma
        s(k+1-j)=sigma
    enddo
    call dgemm('T','N',k,k,t,1d0,left,t,left,t,0d0,orth,k)
    do i=1,k
        orth(i,i)=orth(i,i)-1d0
    enddo
    normerr=maxval(abs(orth))
    if(.not.ieee_is_finite(normerr).or.normerr>5d-13) return
    reason=6
    call dgemm(tr,'N',r,k,t,1d0,a,m,left,t,0d0,res,r)
    do j=1,k
        res(:,j)=res(:,j)-s(k+1-j)*vec(:,1+j)
    enddo
    normerr=norm2(res)
    if(.not.ieee_is_finite(normerr).or.normerr>5d-13*s(1)) return
    do j=1,k
        if(m>=n) then
            u(:,j)=left(:,k+1-j)
            vt(j,:)=vec(:,k+2-j)
        else
            u(:,j)=vec(:,k+2-j)
            vt(j,:)=left(:,k+1-j)
        endif
    enddo
    reason=0
end subroutine

! Top singular subspace from a full-rank real Gram. Only upper(G) is
! authoritative. Keep it intact so a failed attempt can enter DSYEVR.
subroutine pbc_try_gram(n,k,a,g,s,u,vt,code,powers,cert_s,block_width,max_power)
    use ieee_arithmetic, only: ieee_is_finite
    use iso_fortran_env, only: int64
    implicit none
    integer, intent(in) :: n,k,block_width,max_power
    real(8), intent(in) :: a(n,n)
    real(8), intent(inout) :: g(n,n)
    real(8), intent(out) :: s(k),u(n,k),vt(k,n),cert_s
    integer, intent(out) :: code,powers
    ! An expanding block Krylov basis. One G-times-block product adds
    ! one whole block of directions instead of discarding earlier iterates.
    real(8), allocatable :: q(:,:),z(:,:),v(:,:),h(:,:),eval(:),tau(:),work(:),diag(:)
    real(8), allocatable :: trial(:,:),err(:,:),ortho(:,:),cert(:,:),scaled_v(:,:)
    real(8), allocatable :: small(:,:),coef(:,:),corr(:,:)
    integer, allocatable :: piv(:),iwork(:),support(:)
    real(8) :: scale,bound,margin,top,ritz_error,err_av,err_atu,znorm,smallest
    integer :: b,i,j,p,info,col,cap,first,last,nb,nfound,next_check,remain,kept
    integer(int64) :: t0,t1,rate
    integer :: previous,local_cols,check_at,stop_at,pilot
    real(8) :: pivot,approx
    logical :: ready
    integer :: nc,rankcol,cols(n)
    real(8) :: traceg
    real(8),allocatable :: aq(:,:),pool(:,:),sketch(:,:),resdiag(:),action(:,:)
    integer, parameter :: tile=1
    integer :: ii,jj,ni,nj,fin
    powers=0
    code=1
    cert_s=0d0
    if(k<20.or.k>32.or.n/=k*k) return
    b=block_width
    if(b<2.or.b>n.or.max_power<1.or.max_power>n) return
    ! The replay controls the maximum effort. Do not spend 15-18
    ! blocks on difficult spectra that have already failed two checks.
    check_at=max(4,min(12,3+(16*k+5*b-1)/(5*b)))
    stop_at=min(max_power,check_at+2)
    pilot=max(2,(5*k+2*b-1)/(2*b))
    cap=min(n,b*stop_at)
    if(cap<=k) return
    allocate(diag(n))
    do i=1,n
        diag(i)=dot_product(a(:,i),a(:,i))
    enddo
    if(.not.all(ieee_is_finite(diag))) return
    scale=maxval(diag)
    if(scale<1d-180.or.scale>1d185.or.minval(diag)<0d0) return
    ! Matrix-free actions use A twice. Do not touch the caller's Gram.
    traceg=sum(diag/scale)
    if(.not.ieee_is_finite(traceg)) return
    allocate(aq(n,b),action(n,cap))
    allocate(q(n,cap),z(n,b),v(n,k),h(cap,cap),eval(cap),tau(max(k,b)),work(max(96*cap,1+6*cap+2*cap*cap)))
    allocate(trial(n,k),err(n,k),ortho(k,k),scaled_v(n,k))
    allocate(small(cap,cap),coef(cap,k+1),corr(cap,b),piv(b),iwork(12*cap),support(2*cap))
    nc=min(n,1*b)
    allocate(pool(n,nc),sketch(n,nc),resdiag(nc))
    diag=diag/scale
    do j=1,nc
        col=maxloc(diag,dim=1)
        cols(j)=col
        resdiag(j)=diag(col)
        diag(col)=-1d0
        pool(:,j)=a(:,col)
    enddo
    call dgemm('T','N',n,nc,n,1d0/scale,a,n,pool,n,0d0,sketch,n)
    ! Use diagonal-pivoted seeds from a small panel. The window affects
    ! only initialization. Coverage is checked against the entire matrix.
    do j=1,b
        rankcol=maxloc(resdiag,dim=1)
        pivot=resdiag(rankcol)
        col=cols(rankcol)
        code=3
        if(.not.ieee_is_finite(pivot).or.pivot<=128d0*epsilon(1d0)) return
        q(:,j)=sketch(:,rankcol)
        if(j>1) call dgemv('N',n,j-1,-1d0,q,n,q(col,1),n,1d0,q(1,j),1)
        q(:,j)=q(:,j)/sqrt(pivot)
        resdiag=resdiag-q(cols(:nc),j)**2
        resdiag(rankcol)=-1d0
    enddo
    code=2
    call dgeqrf(n,b,q,n,tau,work,size(work),info)
    if(info/=0) return
    call dorgqr(n,b,b,q,n,tau,work,size(work),info)
    if(info/=0) return
    first=1
    last=b
    previous=1
    next_check=check_at
    do p=1,stop_at
        powers=p
        nb=last-first+1
        call dgemm('N','N',n,nb,n,1d0,a,n,q(1,first),n,0d0,aq,n)
        call dgemm('T','N',n,nb,n,1d0/scale,a,n,aq,n,0d0,z,n)
        action(:,first:last)=z(:,:nb)
        ! In exact arithmetic a symmetric Krylov operator couples this
        ! block only to itself and its predecessor. Correct globally
        ! after those two local projections; retain all correction terms.
        local_cols=last-previous+1
        call dgemm('T','N',local_cols,nb,n,1d0,q(1,previous),n,z,n,0d0,h(previous,first),cap)
        call dgemm('N','N',n,nb,local_cols,-1d0,q(1,previous),n,h(previous,first),cap,1d0,z,n)
        call dgemm('T','N',last,nb,n,1d0,q,n,z,n,0d0,corr,cap)
        call dgemm('N','N',n,nb,last,-1d0,q,n,corr,cap,1d0,z,n)
        h(1:previous-1,first:last)=corr(1:previous-1,1:nb)
        h(previous:last,first:last)=h(previous:last,first:last)+corr(previous:last,1:nb)
        znorm=maxval(abs(z(:,1:nb)))
        code=2
        if(.not.ieee_is_finite(znorm)) return
        remain=cap-last
        ! Cheap eigenvalues-only veto of a nearly tied or weak cutoff.
        ! It can only request a direct solve, never accept an approximation.
        if(p==pilot.and.p<check_at.and.last>k.and.znorm>1d-15) then
            do j=1,last
                small(:j,j)=h(:j,j)
            enddo
            call dsyev('N','U',last,small,cap,eval,work,size(work),info)
            if(info/=0.or..not.all(ieee_is_finite(eval(:last)))) return
            code=3
            if(eval(last-k+1)<7d-5*eval(last)) return
            if(eval(last-k+1)-eval(last-k)<4d-6*eval(last)) return
        endif
        code=4
        if(last>k.and.(p>=next_check.or.p==stop_at.or.remain==0.or.znorm<=1d-15)) then
          assess: block
            next_check=p+1
            do j=1,last
                small(:j,j)=h(:j,j)
            enddo
            code=2
            call dsyevd('V','U',last,small,cap,eval,work,size(work),iwork,size(iwork),info)
            if(info/=0) return
            coef(1:last,1:k+1)=small(1:last,last-k:last)
            do j=1,k+1
                eval(j)=eval(last-k-1+j)
            enddo
            nfound=k+1
            if(info/=0.or.nfound/=k+1) return
            if(.not.all(ieee_is_finite(eval(:k+1)))) return
            top=eval(k+1)
            code=3
            if(top<=0d0.or.eval(2)<=1d-4*top.or.eval(2)-eval(1)<=1d-5*top) return
            ! Earlier residual blocks lie in Q. The last residual times
            ! the trailing Ritz coefficients predicts convergence cheaply.
            ! The actual AV and A^T U tests below are always authoritative.
            call dgemm('N','N',n,k,nb,1d0,z,n,coef(first,2),cap,0d0,err,n)
            code=4
            ! Weight projected Gram residuals by inverse singular values
            ! to predict A^T U - V S. An actual acceptance still uses A.
            ritz_error=0d0
            do j=1,k
                ritz_error=ritz_error+dot_product(err(:,j),err(:,j))/eval(j+1)
            enddo
            approx=sqrt(ritz_error/top)
            if(.not.ieee_is_finite(approx)) return
            if(approx>9d-14) then
                if(approx>1d-7.and.p>=check_at) return
                if(approx>1d-9) next_check=p+2
                exit assess
            endif
            do j=1,k
                small(:last,j)=coef(:last,k+2-j)
            enddo
            call dgemm('N','N',n,k,last,1d0,q,n,small,cap,0d0,v,n)
            ! In a well separated spectrum V and the normalized AV often
            ! already satisfy both orthogonality gates. Keep that product
            ! for the AV residual. Otherwise use the original QR-SVD polish.
            ready=.false.
            if(orthogonal(v)) then
                call dgemm('N','N',n,k,n,1d0,a,n,v,n,0d0,trial,n)
                ready=.true.
                do j=1,k
                    s(j)=norm2(trial(:,j))
                    if(.not.ieee_is_finite(s(j)).or.s(j)<=0d0) then
                        ready=.false.
                        exit
                    endif
                    u(:,j)=trial(:,j)/s(j)
                enddo
                if(ready) ready=all(s(2:k)<=s(1:k-1))
                if(ready) ready=orthogonal(u)
            endif
            if(ready) then
                code=5
                if(s(k)**2<=1.00001d-4*s(1)**2) return
                err=trial
            else
        ! A projected eigenvector basis can lose orthogonality in clusters.
        ! QR fixes its span before the existing AV polish and strict checks.
        code=2
        call dgeqrf(n,k,v,n,tau,work,size(work),info)
        if(info/=0) return
        call dorgqr(n,k,k,v,n,tau,work,size(work),info)
        if(info/=0) return
        ! Refine both bases with an SVD of the k x k R factor of A V.
        ! Avoid normalization of poorly conditioned Ritz vectors from G.
        call dgemm('N','N',n,k,n,1d0,a,n,v,n,0d0,trial,n)
        call polish(info)
        code=5
        if(info/=0.or..not.all(ieee_is_finite(s))) return
        if(s(1)<=0d0.or.s(k)<=0d0.or.s(k)**2<=1.00001d-4*s(1)**2) return
        code=6
        if(.not.orthogonal(u).or..not.orthogonal(v)) return
        code=7
        call dgemm('N','N',n,k,n,1d0,a,n,v,n,0d0,err,n)
            endif
        code=7
        do j=1,k
            err(:,j)=err(:,j)-s(j)*u(:,j)
        enddo
        err_av=norm2(err)
        if(.not.ieee_is_finite(err_av).or.err_av>5d-14*s(1)) return
        call dgemm('T','N',n,k,n,1d0,a,n,u,n,0d0,err,n)
        do j=1,k
            err(:,j)=err(:,j)-s(j)*v(:,j)
        enddo
        err_atu=norm2(err)
        if(.not.ieee_is_finite(err_atu)) return
        if(err_atu>5d-14*s(1).and.err_atu<=1d-8*s(1)) then
            ! A^T U is available as VS+the measured residual. A QR step
            ! updates the subspace without forming another Gram product.
            do j=1,k
                v(:,j)=err(:,j)+s(j)*v(:,j)
            enddo
            call dgeqrf(n,k,v,n,tau,work,size(work),info)
            if(info/=0) return
            call dorgqr(n,k,k,v,n,tau,work,size(work),info)
            if(info/=0) return
            call dgemm('N','N',n,k,n,1d0,a,n,v,n,0d0,trial,n)
            call polish(info)
            if(info/=0.or..not.all(ieee_is_finite(s))) return
            if(s(1)<=0d0.or.s(k)<=0d0.or.s(k)**2<=1.00001d-4*s(1)**2) return
            if(any(s(2:k)>s(1:k-1))) return
            if(.not.orthogonal(u).or..not.orthogonal(v)) return
            call dgemm('N','N',n,k,n,1d0,a,n,v,n,0d0,err,n)
            do j=1,k
                err(:,j)=err(:,j)-s(j)*u(:,j)
            enddo
            err_av=norm2(err)
            if(.not.ieee_is_finite(err_av).or.err_av>5d-14*s(1)) return
            call dgemm('T','N',n,k,n,1d0,a,n,u,n,0d0,err,n)
            do j=1,k
                err(:,j)=err(:,j)-s(j)*v(:,j)
            enddo
            err_atu=norm2(err)
            if(.not.ieee_is_finite(err_atu)) return
        endif
        if(err_atu>5d-14*s(1)) then
            if(err_atu>1d-8*s(1).or.p>=stop_at) return
            exit assess
        endif
        ! For any vector orthogonal to the k columns of V, the rank-k
        ! update vanishes. A positive definite result implies by min-max
        ! that lambda_(k+1)(G/scale) < bound, even for an unlucky start.
        call system_clock(t0,rate)
        top=s(1)**2/scale
        margin=max(1d-9,256d0*n*epsilon(1d0))*top
        bound=s(k)**2/scale-1d-5*top-margin
        code=8
        if(bound<=0d0.or..not.ieee_is_finite(bound)) return
        ! Interlacing gives a cheaper sufficient test for the same bound.
        ! Otherwise retain the full shifted Gram Cholesky test below.
        if(tail_is_small()) then
            call system_clock(t1)
            cert_s=dble(t1-t0)/dble(rate)
            vt=transpose(v)
            code=0
            return
        endif
        allocate(cert(n,n))
        call dsyrk('U','T',n,n,-1d0/scale,a,n,0d0,cert,n)
        do j=1,n
            cert(j,j)=cert(j,j)+bound
        enddo
        call dsyrk('U','N',n,k,1.01d0*top,v,n,1d0,cert,n)
        call dpotrf('U',n,cert,n,info)
        call system_clock(t1)
        cert_s=dble(t1-t0)/dble(rate)
        if(info/=0) return
        do j=1,n
            if(.not.ieee_is_finite(cert(j,j)).or.cert(j,j)<=0d0) return
        enddo
        vt=transpose(v)
        code=0
        return
          end block assess
        endif
        if(p==stop_at.or.remain==0.or.znorm<=1d-15) return
        ! A rank-deficient residual must not introduce arbitrary vectors
        ! parallel to previous Q blocks. Keep only the independent pivots.
        code=2
        piv(:nb)=0
        call dgeqp3(n,nb,z,n,piv,tau,work,size(work),info)
        if(info/=0) return
        smallest=128d0*epsilon(1d0)*n*abs(z(1,1))
        kept=0
        do j=1,min(remain,nb)
            if(abs(z(j,j))<=smallest) exit
            kept=kept+1
        enddo
        if(kept==0) return
        call dorgqr(n,kept,kept,z,n,tau,work,size(work),info)
        if(info/=0) return
        previous=first
        first=last+1
        last=last+kept
        q(:,first:last)=z(:,1:kept)

    enddo
contains
    logical function tail_is_small()
        real(8) :: trproj,qerr,guard,alpha,beta,gamma,delta,denom
        integer :: idx
        tail_is_small=.false.
        ! Orthogonal complement of range(Q). For G=A^T A / scale >=0,
        ! ||G_perp|| <= trace(G) - trace(Q^T G Q)/(1+qerr).
        trproj=0d0
        do idx=1,last
            trproj=trproj+dot_product(q(:,idx),action(:,idx))
        enddo
        if(.not.ieee_is_finite(trproj).or.trproj<=0d0) return
        guard=4096d0*n*epsilon(1d0)*traceg
        if(traceg-trproj+guard>=bound) return
        call dsyrk('U','T',last,n,1d0,q,n,0d0,small,cap)
        qerr=0d0
        do idx=1,last
            qerr=qerr+(small(idx,idx)-1d0)**2+2d0*dot_product(small(1:idx-1,idx),small(1:idx-1,idx))
        enddo
        if(.not.ieee_is_finite(qerr)) return
        qerr=sqrt(qerr)+16d0*n*epsilon(1d0)
        if(qerr>1d-9) return
        guard=guard+32d0*qerr*traceg
        gamma=traceg-trproj/(1d0+qerr)
        if(gamma< -guard.or.gamma+guard>=bound) return
        gamma=max(0d0,gamma)+guard
        ! H is exactly the symmetric matrix passed to DSYEVD. R=GQ-QH.
        ! This terminal check is only called on the way out of the routine.
        do idx=1,last
            small(1:idx,idx)=h(1:idx,idx)
            small(idx,1:idx)=h(1:idx,idx)
        enddo
        call dgemm('N','N',n,last,last,-1d0,q,n,small,cap,1d0,action,n)
        denom=1d0-qerr
        beta=norm2(action(:,:last))/sqrt(denom)+guard
        if(.not.ieee_is_finite(beta)) return
        ! On the subspace generated by low eigenvectors of H, alpha bounds
        ! the Rayleigh quotient, accounting for projection and QR errors.
        ! ||Q^T G Q-H|| <= ||Q^T R|| + qerr*||H||.
        ! ||Q^T R||_F <= sqrt(1+qerr)*||R||_F. Use only a
        ! sufficient bound here, then compute the original product on doubt.
        delta=(1d0+qerr)*beta+guard
        alpha=(max(0d0,eval(1))+delta+guard)/denom
        if(ieee_is_finite(alpha).and.alpha<bound.and.gamma<bound) then
            if((bound-alpha)*(bound-gamma)>beta**2) then
                tail_is_small=.true.
                return
            endif
        endif
        call dgemm('T','N',last,last,n,1d0,q,n,action,n,0d0,small,cap)
        delta=norm2(small(1:last,1:last))
        if(.not.ieee_is_finite(delta)) return
        alpha=(max(0d0,eval(1))+delta+guard)/denom
        if(alpha>=bound.or.gamma>=bound) return
        ! Min-max on dimension (last-k)+(n-last). For the two summands
        ! beta bounds the coupling. Test positivity of the 2x2 shift.
        tail_is_small=(bound-alpha)*(bound-gamma)>beta**2
    end function

    subroutine polish(status)
        integer, intent(out) :: status
        real(8) :: r(k,k),small_left(k,k),small_right_t(k,k)
        integer :: colno
        call dgeqrf(n,k,trial,n,tau,work,size(work),status)
        if(status/=0) return
        r=0d0
        do colno=1,k
            r(:colno,colno)=trial(:colno,colno)
        enddo
        call dgesvd('S','S',k,k,r,k,s,small_left,k,small_right_t,k,work,size(work),status)
        if(status/=0) return
        u(:k,:)=small_left
        u(k+1:,:)=0d0
        call dormqr('L','N',n,k,k,trial,n,tau,u,n,work,size(work),status)
        if(status/=0) return
        call dgemm('N','T',n,k,k,1d0,v,n,small_right_t,k,0d0,scaled_v,n)
        v=scaled_v
    end subroutine

    logical function orthogonal(x)
        real(8), intent(in) :: x(n,k)
        integer :: idx
        orthogonal=.false.
        if(.not.all(ieee_is_finite(x))) return
        call dgemm('T','N',k,k,n,1d0,x,n,x,n,0d0,ortho,k)
        do idx=1,k
            ortho(idx,idx)=ortho(idx,idx)-1d0
        enddo
        if(.not.all(ieee_is_finite(ortho))) return
        orthogonal=maxval(abs(ortho))<=5d-14
    end function
end subroutine


subroutine krylov_hist(code,power)
    implicit none
    integer, intent(in) :: code,power
    integer(8), save :: count(0:8,0:14)=0
    integer :: fd,i,j
    if(code<0) then
        open(newunit=fd,file='krylov.timing',status='unknown',position='append',action='write')
        do j=0,14
            do i=0,8
                if(count(i,j)>0) write(fd,*) power,i,j,count(i,j)
            enddo
        enddo
        close(fd)
        count=0
    else
        count(code,power)=count(code,power)+1
    endif
end subroutine
