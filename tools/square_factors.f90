! A and the fallback DGESDD workspace remain untouched on rejection.
subroutine pbc_gram_factors(m,n,k,a,s,u,vt,ok,info)
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: m,n,k
    real(real64), intent(in) :: a(m,n)
    real(real64), intent(inout) :: s(min(m,n)),u(m,min(m,n)),vt(min(m,n),n)
    logical, intent(out) :: ok
    integer, intent(out) :: info
    real(real64) :: scaled(max(m,n),min(m,n)), gram(min(m,n),min(m,n)), values(min(m,n))
    real(real64) :: vec(min(m,n),k+1), av(max(m,n),k), left(max(m,n),k)
    real(real64) :: w(40*min(m,n)), right_res(min(m,n),k), ortho(k,k), scale, sigma
    integer :: iw(12*min(m,n)), support(2*min(m,n)), found, j, i, tall, short
    ok=.false.
    info=0
    scale=maxval(abs(a))
    if (.not.ieee_is_finite(scale).or.scale<=0) return
    tall=max(m,n)
    short=min(m,n)
    if(m>=n) then
        scaled=a/scale
    else
        scaled=transpose(a)/scale
    endif
    call dsyrk('U','T',short,tall,1d0,scaled,tall,0d0,gram,short)
    call dsyevr('V','I','U',short,gram,short,0d0,0d0,short-k,short,0d0,found,values,vec,short, &
                support,w,size(w),iw,size(iw),info)
    if (info/=0.or.found/=k+1) return
    if (.not.all(ieee_is_finite(values(1:found)))) return
    ! Require separation from the discarded space and avoid poorly conditioned singular vectors.
    if (values(found)<=0.or.values(2)<=1d-4*values(found)) return
    if (values(2)-values(1)<=1d-5*values(found)) return
    call dgemm('N','N',tall,k,short,1d0,scaled,tall,vec(1,2),short,0d0,av,tall)
    do j=1,k
        i=k+1-j
        sigma=norm2(av(:,i))
        if (.not.ieee_is_finite(sigma).or.sigma<=0) return
        left(:,j)=av(:,i)/sigma
        s(j)=sigma
    enddo
    call dgemm('T','N',k,k,tall,1d0,left,tall,left,tall,0d0,ortho,k)
    do j=1,k
        ortho(j,j)=ortho(j,j)-1d0
    enddo
    if (maxval(abs(ortho))>5d-13) return
    call dgemm('T','N',short,k,tall,1d0,scaled,tall,left,tall,0d0,right_res,short)
    do j=1,k
        right_res(:,j)=right_res(:,j)-s(j)*vec(:,k+2-j)
    enddo
    if (norm2(right_res)>5d-13*s(1)) return
    s(1:k)=s(1:k)*scale
    ok=all(ieee_is_finite(s(1:k))).and.all(s(1:k)>0)
    if(.not.ok) return
    do j=1,k
        if(m>=n) then
            u(:,j)=left(:,j)
            vt(j,:)=vec(:,k+2-j)
        else
            u(:,j)=vec(:,k+2-j)
            vt(j,:)=left(:,j)
        endif
    enddo
end subroutine
