! Single-rank direct TNSP comparison and timings for the plaquette contraction.
program test_four
    use mpi, only: MPI_Init, MPI_Finalize, MPI_Wtime
    use Tensor_type, only: Tensor
    use datas, only: node
    use core, only: contract4to1,contract4to1_ref,try_contract4
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: ierr,seed(4),id
    integer, parameter :: orders(3,6)=reshape([1,2,3,1,3,2,2,1,3,2,3,1,3,1,2,3,2,1],[3,6])
    call MPI_Init(ierr)
    seed=[73,215,331,131]
    print *, 'k d ref_seconds packed_seconds speedup max_abs bit_diffs'
    call run_case(20,9,510,.true.)
    call run_case(20,20,71,.true.)
    call run_case(24,9,121,.true.)
    call run_case(24,24,312,.true.)
    call run_case(28,9,61,.true.)
    call run_case(28,28,919,.true.)
    call run_case(32,9,172,.true.)
    call run_case(32,32,656,.true.)
    do id=0,6**4-1
        call run_case(16,9,id,.false.)
        call run_case(4,2,id,.false.)
    enddo
    call run_case(16,9,30,.false.,.true.)
    call run_case(4,2,30,.false.)
    print *, 'PASS four 2 x 1296 layouts, 8 shapes, asymmetric fallback'
    call MPI_Finalize(ierr)
contains
    subroutine fill_input(a,labels,k,d,perm)
        type(Tensor), intent(inout) :: a
        integer, intent(in) :: k,d,perm
        character(*), intent(in) :: labels(3)
        integer :: ext(3),j
        real(8), pointer :: values(:)
        ext=[k,d,d]
        call a%allocate(ext(orders(:,perm)),'real(kind=8)')
        do j=1,3
            call a%setName(j,labels(orders(j,perm)))
        enddo
        call a%pointer(values)
        call dlarnv(3,seed,size(values),values)
    end subroutine

    subroutine run_case(k,d,layout,timed,asymmetric)
        integer, intent(in) :: k,d,layout
        logical, intent(in) :: timed
        logical, optional, intent(in) :: asymmetric
        type(Tensor) :: a(4)
        type(node) :: actual,ref
        integer :: j,extra,diffs,rep,pass
        real(8), pointer :: x(:),y(:)
        real(8) :: start,old(3),new(3),time_ref,time_fast,maxerr
        logical :: ok
        extra=0
        if(present(asymmetric)) extra=1
        call fill_input(a(1),['A1.s','A1.r','A1.d'],k+extra,d,1+mod(layout,6))
        call fill_input(a(2),['A2.s','A2.l','A2.d'],k,d,1+mod(layout/6,6))
        call fill_input(a(3),['A3.s','A3.l','A3.u'],k,d,1+mod(layout/36,6))
        call fill_input(a(4),['A4.s','A4.r','A4.u'],k,d,1+mod(layout/216,6))
        call try_contract4(a(1),a(2),a(3),a(4),actual,ok)
        if(ok.neqv.(extra==0)) error stop 'four dispatch'
        if(.not.ok) call contract4to1(a(1),a(2),a(3),a(4),actual)
        call contract4to1_ref(a(1),a(2),a(3),a(4),ref)
        if(any(actual%A%dim()/=ref%A%dim())) error stop 'four shape'
        do j=1,4
            if(actual%A%getName(j)/=ref%A%getName(j)) error stop 'four key'
        enddo
        call actual%A%pointer(x)
        call ref%A%pointer(y)
        maxerr=0d0
        diffs=0
        do j=1,size(x)
            if(.not.ieee_is_finite(x(j)).or..not.ieee_is_finite(y(j))) error stop 'four nonfinite'
            if(transfer(x(j),0_8)/=transfer(y(j),0_8)) diffs=diffs+1
            maxerr=max(maxerr,abs(x(j)-y(j)))
        enddo
        nullify(x,y)
        if(diffs/=0) then
            print *, 'mismatch',k,d,layout,maxerr,diffs
            error stop 'four bitwise mismatch'
        endif
        if(.not.timed) return
        do rep=1,3
            do pass=1,2
                start=MPI_Wtime()
                if(mod(pass+rep,2)==0) then
                    call contract4to1_ref(a(1),a(2),a(3),a(4),ref)
                    old(rep)=MPI_Wtime()-start
                else
                    call try_contract4(a(1),a(2),a(3),a(4),actual,ok)
                    new(rep)=MPI_Wtime()-start
                    if(.not.ok) error stop 'four timed fallback'
                endif
            enddo
        enddo
        time_ref=sum(old)-maxval(old)-minval(old)
        time_fast=sum(new)-maxval(new)-minval(new)
        if(min(time_ref,time_fast)<=0) error stop 'four clock'
        print '(2(i4,1x),4(es14.6,1x),i9)',k,d,time_ref,time_fast,time_ref/time_fast,maxerr,diffs
        flush(6)
    end subroutine
end program
