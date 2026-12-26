! Standalone test for the optional gesvdx-gram tensor-library driver.
program test_gram_factors
    implicit none
    integer :: tall,kind,i
    integer, parameter :: dc20_shapes(3)=[400,1620,8000]
    do tall=768,1728,960
        do kind=1,4
            call check(tall,144,12,kind)
            call check(144,tall,12,kind)
        enddo
    enddo
    do i=1,size(dc20_shapes)
        tall=dc20_shapes(i)
        do kind=1,4
            call check(tall,400,20,kind)
            if(tall/=400) call check(400,tall,20,kind)
        enddo
    enddo
    print *, 'PASS square and rectangular Gram factors (36 cases)'
contains
    subroutine check(m,n,k,kind)
        integer, intent(in) :: m,n,k,kind
        real(8), allocatable :: oriented(:,:),a(:,:),saved(:,:),u(:,:),vt(:,:),retained(:,:),expected(:,:)
        real(8) :: singular(min(m,n)),values(min(m,n)),scale,co,si
        integer :: i,j,info,d
        logical :: ok
        d=min(m,n)
        allocate(oriented(max(m,n),d),a(m,n),saved(m,n),u(m,d),vt(d,n),retained(m,n),expected(m,n))
        scale=1d0
        if (kind==2) scale=1d-180
        singular=[(dble(d+1-i),i=1,d)]
        if(kind==3) singular(k+1)=singular(k)
        if(kind==4) singular(k:)=0d0
        ! Mix both singular bases; the exact truncation keeps the first k modes.
        co=0.8d0
        si=0.6d0
        oriented=0d0
        do i=1,d
            j=i+1-2*mod(i+1,2)
            oriented(i,i)=co*singular(i)
            oriented(i,j)=(-1d0)**(i+1)*si*singular(i)
            if(max(m,n)>=2*d) then
                oriented(i+d,:)=si*oriented(i,:)
                oriented(i,:)=co*oriented(i,:)
            endif
        enddo
        if(m>=n) then
            a=oriented*scale
        else
            a=transpose(oriented)*scale
        endif
        saved=a
        call pbc_gram_factors(m,n,k,a,values,u,vt,ok,info)
        if(any(a/=saved)) error stop 'Gram path modified fallback input'
        if(info/=0.or.(ok.neqv.(kind<=2))) error stop 'unexpected acceptance at cutoff'
        if(.not.ok) return
        if(maxval(abs(values(:k)/scale-singular(:k)))>2d-11) error stop 'spectrum'
        do i=1,k
            u(:,i)=u(:,i)*(values(i)/scale)
        enddo
        retained=matmul(u(:,:k),vt(:k,:))
        oriented(k+1:d,:)=0
        if(max(m,n)>=2*d) oriented(d+k+1:,:)=0
        if(m>=n) then
            expected=oriented
        else
            expected=transpose(oriented)
        endif
        if(norm2(retained-expected)>1d-12*norm2(expected)) error stop 'incorrect retained subspace'
    end subroutine
end program
