! Single-rank test. All times include factor allocation and the same TNSP driver.
program test_fuse
    use mpi, only: MPI_Init, MPI_Finalize, MPI_Wtime
    use Tensor_type, only: Tensor,assignment(=)
    use core, only: try_fused_split,check_fused_split
    implicit none
    integer :: ierr,seed(4),a,b,c,h,e
    call MPI_Init(ierr)
    seed=[73,215,331,131]
    do a=1,4
        do b=1,4
            if(b==a) cycle
            do c=1,4
                if(c==a.or.c==b) cycle
                h=10-a-b-c
                call run_one(4,[a,b,c,h],.true.,.false.)
                call run_one(4,[a,b,c,h],.false.,.false.)
            enddo
        enddo
    enddo
    call run_one(4,[1,2,3,4],.true.,.false.,.true.)
    print *, 'side split_A layout_ludr ref_seconds packed_seconds speedup'
    do e=20,32,4
        ! contract4to1 produces l,u,d,r. The even level relabels it u,r,l,d.
        call run_one(e,[1,2,3,4],.true.,.true.)
        call run_one(e,[1,2,3,4],.false.,.true.)
        call run_one(e,[2,4,1,3],.true.,.true.)
        call run_one(e,[2,4,1,3],.false.,.true.)
    enddo
    print *, 'PASS fuse 48 named layouts, 16 high-layer splits and asymmetric rejection'
    call MPI_Finalize(ierr)
contains
    subroutine compare_input(a,ref)
        type(Tensor), intent(in) :: a,ref
        integer :: i
        real(8), pointer :: x(:),y(:)
        if(a%getRank()/=4) error stop 'fuse altered input rank'
        if(any(a%dim()/=ref%dim())) error stop 'fuse altered input dimensions'
        do i=1,4
            if(a%getName(i)/=ref%getName(i)) error stop 'fuse altered input names'
        enddo
        call a%pointer(x)
        call ref%pointer(y)
        do i=1,size(x)
            if(transfer(x(i),0_8)/=transfer(y(i),0_8)) error stop 'fuse altered input values'
        enddo
    end subroutine

    subroutine run_one(side,axes,split_a,timed,irregular)
        integer, intent(in) :: side,axes(4)
        logical, intent(in) :: split_a,timed
        logical, optional, intent(in) :: irregular
        type(Tensor) :: input,saved,ref(3),actual(3)
        real(8), pointer :: x(:)
        integer :: i,rep,pass,shape0(4)
        character(4) :: labels(4)
        character(2) :: name_u,name_v
        logical :: ok
        real(8) :: old(3),new(3),t0,t_ref,t_fused
        if(split_a) then
            labels=['A3.l','A3.u','A1.d','A1.r']
            name_u='A1'
            name_v='A3'
        else
            labels=['A2.l','A4.u','A2.d','A4.r']
            name_u='A2'
            name_v='A4'
        endif
        shape0=side
        if(present(irregular)) shape0(1)=side+1
        call input%allocate(shape0,'real(kind=8)')
        do i=1,4
            call input%setName(i,labels(axes(i)))
        enddo
        call input%pointer(x)
        call dlarnv(3,seed,size(x),x)
        nullify(x)
        saved=input
        call try_fused_split(input,name_u,name_v,side,actual,ok)
        call compare_input(input,saved)
        if(present(irregular)) then
            if(ok) error stop 'fuse asymmetric case accepted'
            return
        endif
        if(.not.ok) error stop 'fuse fixture rejected'
        ref=saved%SVDTensor(name_u,name_v,side)
        call check_fused_split(actual,ref)
        if(.not.timed) return
        do rep=1,3
            do pass=1,2
                t0=MPI_Wtime()
                if(mod(pass+rep,2)==0) then
                    ref=input%SVDTensor(name_u,name_v,side)
                    old(rep)=MPI_Wtime()-t0
                else
                    call try_fused_split(input,name_u,name_v,side,actual,ok)
                    new(rep)=MPI_Wtime()-t0
                    if(.not.ok) error stop 'fuse timed rejection'
                endif
            enddo
            call check_fused_split(actual,ref)
        enddo
        call compare_input(input,saved)
        t_ref=sum(old)-maxval(old)-minval(old)
        t_fused=sum(new)-maxval(new)-minval(new)
        if(min(t_ref,t_fused)<=0d0) error stop 'fuse timer'
        print '(i4,1x,l1,1x,4i1,3(1x,es15.7))',side,split_a,axes,t_ref,t_fused,t_ref/t_fused
        flush(6)
    end subroutine
end program
