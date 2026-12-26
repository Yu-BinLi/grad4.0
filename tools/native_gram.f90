! Use the matrix in its native orientation for BLAS. The original, explicitly
! scaled implementation handles extreme exponents and keeps its fallback contract.
subroutine pbc_gram_factors(m,n,k,a,s,u,vt,ok,info)
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: m,n,k
    real(real64), intent(in) :: a(m,n)
    real(real64), intent(inout) :: s(min(m,n)),u(m,min(m,n)),vt(min(m,n),n)
    logical, intent(out) :: ok
    integer, intent(out) :: info
    real(real64) :: gram(min(m,n),min(m,n)),values(min(m,n)),vec(min(m,n),k+1)
    real(real64) :: left(max(m,n),k),res(min(m,n),k),ortho(k,k),w(40*min(m,n))
    real(real64) :: amax,sigma
    integer :: iw(12*min(m,n)),support(2*min(m,n)),found,tall,short,j,i
    character :: op,opposite
    ok=.false.
    info=0
    amax=maxval(abs(a))
    if (.not.ieee_is_finite(amax).or.amax<=0) return
    if (amax<1d-90.or.amax>1d90) then
        call pbc_gram_factors_scaled(m,n,k,a,s,u,vt,ok,info)
        return
    endif
    tall=max(m,n)
    short=min(m,n)
    op='N'
    opposite='T'
    if(m<n) then
        op='T'
        opposite='N'
    endif
    call dsyrk('U',opposite,short,tall,1d0,a,m,0d0,gram,short)
    call dsyevr('V','I','U',short,gram,short,0d0,0d0,short-k,short,0d0,found,values,vec,short, &
                support,w,size(w),iw,size(iw),info)
    if(info/=0.or.found/=k+1) return
    if(.not.all(ieee_is_finite(values(1:found)))) return
    if(values(found)<=0.or.values(2)<=1d-4*values(found)) return
    if(values(2)-values(1)<=1d-5*values(found)) return
    call dgemm(op,'N',tall,k,short,1d0,a,m,vec(1,2),short,0d0,left,tall)
    ! Columns of left and vec are in ascending LAPACK eigenvalue order.
    do i=1,k
        sigma=norm2(left(:,i))
        if(.not.ieee_is_finite(sigma).or.sigma<=0) return
        left(:,i)=left(:,i)/sigma
        s(k+1-i)=sigma
    enddo
    call dgemm('T','N',k,k,tall,1d0,left,tall,left,tall,0d0,ortho,k)
    do i=1,k
        ortho(i,i)=ortho(i,i)-1d0
    enddo
    if(maxval(abs(ortho))>5d-13) return
    call dgemm(opposite,'N',short,k,tall,1d0,a,m,left,tall,0d0,res,short)
    do i=1,k
        res(:,i)=res(:,i)-s(k+1-i)*vec(:,1+i)
    enddo
    if(norm2(res)>5d-13*s(1)) return
    do j=1,k
        if(m>=n) then
            u(:,j)=left(:,k+1-j)
            vt(j,:)=vec(:,k+2-j)
        else
            u(:,j)=vec(:,k+2-j)
            vt(j,:)=left(:,k+1-j)
        endif
    enddo
    ok=.true.
end subroutine
