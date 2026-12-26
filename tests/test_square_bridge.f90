! TNSP bridge test. Run on a PBS compute node with one MPI rank and D=9.
program test_square_bridge
    use mpi, only: MPI_Init, MPI_Finalize
    use Tensor_type, only: Tensor
    use datas, only: node,D,Dc
    use bond_op, only: init_bond
    use core, only: svdA,svdB,first_plaquette,try_physical_square,verify_physical_square,physical_square
    implicit none
    integer :: ierr,j,seed(4),reason,side,perm
    logical :: ok,split_a
    type(node) :: site(4)
    type(Tensor) :: usv(3)
    real(8), pointer :: val(:)
    call MPI_Init(ierr)
    if(.not.physical_square) error stop 'requires D=9 Dc=24..32'
    seed=[163,307,333,125]
    do j=1,4
        call site(j)%A%allocate([D,D,D,D],'real(kind=8)')
        call site(j)%A%setName(1,'T.l')
        call site(j)%A%setName(2,'T.r')
        call site(j)%A%setName(3,'T.u')
        call site(j)%A%setName(4,'T.d')
        call site(j)%A%pointer(val)
        call dlarnv(3,seed,size(val),val)
        nullify(val)
        call init_bond(site(j)%BR,'B','r',D)
        call init_bond(site(j)%BD,'B','d',D)
        if(mod(j,2)==1) then
            call svdA(site(j))
        else
            call svdB(site(j))
        endif
    enddo
    associate(a1=>site(1)%A1,a2=>site(2)%A2,a3=>site(3)%A3,a4=>site(4)%A4)
        do perm=1,2
            if(perm==2) then
                call a1%permute(['A1.d','A1.r','A1.s'])
                call a2%permute(['A2.d','A2.s','A2.l'])
                call a3%permute(['A3.u','A3.l','A3.s'])
                call a4%permute(['A4.r','A4.u','A4.s'])
            endif
            do side=1,2
                split_a=side==1
                call try_physical_square(a1,a2,a3,a4,split_a,usv,ok,reason)
                if(.not.ok.or.reason/=0) then
                    print *, 'bridge refused side, perm, reason',side,perm,reason
                    error stop 'expected square acceptance'
                endif
                call verify_physical_square(a1,a2,a3,a4,split_a,usv)
                block
                    type(node) :: child
                    call init_bond(child%BR,'BB','r',Dc)
                    call init_bond(child%BD,'BB','d',Dc)
                    call first_plaquette(a1,a2,a3,a4,child,split_a,1)
                    if(child%node_stat/=1.or.child%A%getRank()/=0) error stop 'retained input'
                    if(child%BD%getRank()/=0.or.child%BR%getRank()/=0) error stop 'retained bonds'
                    if(split_a) then
                        if(child%A1%getRank()/=3.or.child%A3%getRank()/=3.or.child%B13%getRank()/=2) error stop 'A split'
                    else
                        if(child%A2%getRank()/=3.or.child%A4%getRank()/=3.or.child%B24%getRank()/=2) error stop 'B split'
                    endif
                end block
            enddo
        enddo
        call a1%pointer(val)
        val=0d0
        nullify(val)
        call try_physical_square(a1,a2,a3,a4,.true.,usv,ok,reason)
        if(ok.or.reason==0) error stop 'zero plaquette accepted'
    end associate
    print *, 'PASS square bridge, both SVD orientations and permuted legs',D,Dc
    call MPI_Finalize(ierr)
end program
