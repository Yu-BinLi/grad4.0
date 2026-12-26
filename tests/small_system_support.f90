! Test-only fixtures and references; no TRG or production energy routines here.
module small_system_support
    use Tensor_type, only: assignment(=)
    use datas, only: Tin,Tin_stat,n,D,Dc,base,spinconfig,j222
    use init, only: spin_init_tensor, spin_destory
    use core, only: get_spin_weight
    implicit none
    private
    public :: initialize_fixture, make_test_spin, direct_amplitude, independent_local_energy
    public :: exact_sz0_energy, tensor_to_vector, vector_to_tensor, block_index, site_index
    public :: full_index, configuration_from_mask, exact_contraction_available
    public :: enumerate_sz0_amplitudes
contains
    integer function block_index(il,ir,iu,id) result(b)
        integer,intent(in) :: il,ir,iu,id
        b=il+D*((ir-1)+D*((iu-1)+D*(id-1)))
    end function

    integer function site_index(i,j) result(s)
        integer,intent(in) :: i,j
        s=i+n*(j-1)
    end function

    integer function full_index(b,p,s) result(k)
        integer,intent(in) :: b,p,s
        k=b+D**4*((p-1)+2*(s-1))
    end function

    logical function exact_contraction_available() result(exact)
        exact=n==2.or.D==1.or.(n==4.and.Dc>=D**4)
    end function

    subroutine initialize_fixture(uniform)
        logical,optional,intent(in) :: uniform
        integer :: i,j,p,il,ir,iu,id,s
        real(8) :: value,phase
        logical :: equal_magnitude
        character(50) :: name
        equal_magnitude=.false.
        if(present(uniform)) equal_magnitude=uniform
        do j=1,n
            do i=1,n
                call Tin(i,j)%deallocate()
                call Tin(i,j)%allocate([2,D,D,D,D],'real(kind=8)')
                write(name,'("T",I0,"_",I0)') i,j
                call Tin(i,j)%setName(1,trim(name)//'.phy')
                call Tin(i,j)%setName(2,trim(name)//'.l')
                call Tin(i,j)%setName(3,trim(name)//'.r')
                call Tin(i,j)%setName(4,trim(name)//'.u')
                call Tin(i,j)%setName(5,trim(name)//'.d')
                s=site_index(i,j)
                do id=1,D
                    do iu=1,D
                        do ir=1,D
                            do il=1,D
                                do p=1,2
                                    phase=1d0
                                    if(p==2.and.mod(i+j,2)==0) phase=-1d0
                                    value=1d0
                                    if(.not.equal_magnitude) value=0.85d0+0.1d0*p &
                                        +0.12d0*(-1)**(i+j+p)+0.04d0*sin(0.7d0*s+1.1d0*p &
                                        +0.31d0*il+0.73d0*ir+0.43d0*iu+0.59d0*id)
                                    call Tin(i,j)%setValue([p,il,ir,iu,id],phase*value/dble(D**2))
                                enddo
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
        Tin_stat=1
    end subroutine

    subroutine make_test_spin(spin,kind)
        type(spinconfig),intent(inout) :: spin
        integer,intent(in) :: kind
        integer :: a(n,n),i,j
        call spin_destory(spin)
        do j=1,n
            do i=1,n
                select case(kind)
                case(1)
                    a(i,j)=(-1)**(i+j)
                case(2)
                    a(i,j)=(-1)**i
                case default
                    a(i,j)=1
                end select
            enddo
        enddo
        spin%s=a
        spin%spin_stat=1
        call spin_init_tensor(spin)
        call get_spin_weight(spin)
    end subroutine

    subroutine configuration_from_mask(mask,a)
        integer,intent(in) :: mask
        integer,intent(out) :: a(n,n)
        integer :: i,j
        do j=1,n
            do i=1,n
                a(i,j)=-1
                if(btest(mask,site_index(i,j)-1)) a(i,j)=1
            enddo
        enddo
    end subroutine

    ! Each row is an independently constructed D**n by D**n transfer matrix.
    ! The two horizontal bonds at n=2 remain distinct, as required by a PBC PEPS.
    real(8) function direct_amplitude(a) result(weight)
        integer,intent(in) :: a(n,n)
        integer :: i,j,p,qu,qd,iu(n),id(n),remu,remd,k,q
        real(8) :: horiz(D,D),product(D,D),network(D**n,D**n),row(D**n,D**n)
        weight=1d0
        if(D==1) then
            do j=1,n
                do i=1,n
                    p=1
                    if(a(i,j)==-1) p=2
                    weight=weight*Tin(i,j)%di([p,1,1,1,1])
                enddo
            enddo
            return
        endif
        network=0d0
        do q=1,D**n
            network(q,q)=1d0
        enddo
        do i=1,n
            do qu=0,D**n-1
                remu=qu
                do j=1,n
                    iu(j)=mod(remu,D)+1
                    remu=remu/D
                enddo
                do qd=0,D**n-1
                    remd=qd
                    do j=1,n
                        id(j)=mod(remd,D)+1
                        remd=remd/D
                    enddo
                    product=0d0
                    do q=1,D
                        product(q,q)=1d0
                    enddo
                    do j=1,n
                        p=1
                        if(a(i,j)==-1) p=2
                        do q=1,D
                            do k=1,D
                                horiz(k,q)=Tin(i,j)%di([p,k,q,iu(j),id(j)])
                            enddo
                        enddo
                        product=matmul(product,horiz)
                    enddo
                    row(qu+1,qd+1)=0d0
                    do q=1,D
                        row(qu+1,qd+1)=row(qu+1,qd+1)+product(q,q)
                    enddo
                enddo
            enddo
            network=matmul(network,row)
        enddo
        weight=0d0
        do q=1,D**n
            weight=weight+network(q,q)
        enddo
    end function

    ! H = sum_i (S_i.S_right + S_i.S_down
    !             + J222*(S_i.S_downright + S_i.S_downleft)).
    ! This explicitly retains directed-bond multiplicities at n=2.
    real(8) function independent_local_energy(a) result(energy)
        integer,intent(in) :: a(n,n)
        integer :: i,j,k,ii,jj,b(n,n),di(4),dj(4)
        real(8) :: w,coupling,bond
        di=[0,1,1,1]
        dj=[1,0,1,-1]
        w=direct_amplitude(a)
        energy=0d0
        do j=1,n
            do i=1,n
                do k=1,4
                    coupling=1d0
                    if(k>2) coupling=j222
                    ii=modulo(i-1+di(k),n)+1
                    jj=modulo(j-1+dj(k),n)+1
                    bond=0.25d0*a(i,j)*a(ii,jj)
                    if(a(i,j)/=a(ii,jj)) then
                        b=a
                        b(i,j)=-b(i,j)
                        b(ii,jj)=-b(ii,jj)
                        bond=bond+0.5d0*direct_amplitude(b)/w
                    endif
                    energy=energy+coupling*bond
                enddo
            enddo
        enddo
        energy=energy/dble(n*n)
    end function

    ! Independently apply the directional Hamiltonian to the complete Sz=0
    ! wavefunction. No production local energy, sampler, or gradient is called.
    subroutine exact_sz0_energy(energy,norm,nstates,reference_error)
        real(8),intent(out) :: energy,norm
        integer,intent(out) :: nstates
        real(8),optional,intent(out) :: reference_error
        real(8),allocatable :: psi(:)
        real(8) :: numerator,bond,coupling,check_error
        integer :: mask,target,i,j,k,ii,jj,a(n,n),di(4),dj(4),np
        np=n*n
        allocate(psi(0:2**np-1))
        call enumerate_sz0_amplitudes(psi,nstates,check_error)
        if(present(reference_error)) reference_error=check_error
        norm=sum(psi*psi)
        numerator=0d0
        di=[0,1,1,1]
        dj=[1,0,1,-1]
        do mask=0,2**np-1
            if(popcnt(mask)/=np/2) cycle
            call configuration_from_mask(mask,a)
            do j=1,n
                do i=1,n
                    do k=1,4
                        coupling=1d0
                        if(k>2) coupling=j222
                        ii=modulo(i-1+di(k),n)+1
                        jj=modulo(j-1+dj(k),n)+1
                        bond=0.25d0*a(i,j)*a(ii,jj)*psi(mask)
                        if(a(i,j)/=a(ii,jj)) then
                            target=ieor(mask,ibset(0,site_index(i,j)-1))
                            target=ieor(target,ibset(0,site_index(ii,jj)-1))
                            bond=bond+0.5d0*psi(target)
                        endif
                        numerator=numerator+coupling*psi(mask)*bond
                    enddo
                enddo
            enddo
        enddo
        energy=numerator/(norm*dble(np))
        deallocate(psi)
    end subroutine

    ! Rebuild all caches from the current Tin at every call. At n=4,D=2,
    ! only 64 distinct physical row transfers and 512 paired-row products are
    ! needed. Each of the 12870 amplitudes then costs one 16x16 Frobenius sum.
    ! This reference never calls TRG, production energy, or production gradients.
    subroutine enumerate_sz0_amplitudes(psi,nstates,reference_error)
        real(8),intent(out) :: psi(0:)
        integer,intent(out) :: nstates
        real(8),intent(out) :: reference_error
        real(8),allocatable :: values(:,:,:,:,:,:,:),rows(:,:,:,:),pair12(:,:,:),pair34(:,:,:)
        real(8) :: horiz(D,D),product(D,D),reference
        integer :: i,j,p,il,ir,iu,id,qu,qd,pattern,other,mask,a(n,n),physical_row(4)
        integer :: up(n),down(n),remu,remd,q,k,index12,index34
        psi=0d0
        nstates=0
        reference_error=0d0
        if(n/=4) then
            do mask=0,2**(n*n)-1
                if(popcnt(mask)/=n*n/2) cycle
                call configuration_from_mask(mask,a)
                psi(mask)=direct_amplitude(a)
                nstates=nstates+1
            enddo
            return
        endif
        allocate(values(2,D,D,D,D,n,n),rows(D**n,D**n,0:2**n-1,n))
        allocate(pair12(D**n,D**n,0:2**(2*n)-1),pair34(D**n,D**n,0:2**(2*n)-1))
        do j=1,n
            do i=1,n
                do id=1,D
                    do iu=1,D
                        do ir=1,D
                            do il=1,D
                                do p=1,2
                                    values(p,il,ir,iu,id,i,j)=Tin(i,j)%di([p,il,ir,iu,id])
                                enddo
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
        do i=1,n
            do pattern=0,2**n-1
                do qu=0,D**n-1
                    remu=qu
                    do j=1,n
                        up(j)=mod(remu,D)+1
                        remu=remu/D
                    enddo
                    do qd=0,D**n-1
                        remd=qd
                        do j=1,n
                            down(j)=mod(remd,D)+1
                            remd=remd/D
                        enddo
                        product=0d0
                        do q=1,D
                            product(q,q)=1d0
                        enddo
                        do j=1,n
                            p=2
                            if(btest(pattern,j-1)) p=1
                            horiz=values(p,:,:,up(j),down(j),i,j)
                            product=matmul(product,horiz)
                        enddo
                        rows(qu+1,qd+1,pattern,i)=0d0
                        do q=1,D
                            rows(qu+1,qd+1,pattern,i)=rows(qu+1,qd+1,pattern,i)+product(q,q)
                        enddo
                    enddo
                enddo
            enddo
        enddo
        do other=0,2**n-1
            do pattern=0,2**n-1
                pair12(:,:,pattern+2**n*other)=matmul(rows(:,:,pattern,1),rows(:,:,other,2))
                pair34(:,:,pattern+2**n*other)=matmul(rows(:,:,pattern,3),rows(:,:,other,4))
            enddo
        enddo
        do mask=0,2**(n*n)-1
            if(popcnt(mask)/=n*n/2) cycle
            physical_row=0
            ! Global bit order is column-major: fixed-row bits are strided.
            do j=1,n
                do i=1,n
                    if(btest(mask,site_index(i,j)-1)) physical_row(i)=ibset(physical_row(i),j-1)
                enddo
            enddo
            index12=physical_row(1)+2**n*physical_row(2)
            index34=physical_row(3)+2**n*physical_row(4)
            do q=1,D**n
                do k=1,D**n
                    psi(mask)=psi(mask)+pair12(q,k,index12)*pair34(k,q,index34)
                enddo
            enddo
            nstates=nstates+1
            ! Nine deterministic spot checks use the separate uncached routine.
            if(mod(nstates,1609)==1.or.nstates==12870) then
                call configuration_from_mask(mask,a)
                reference=direct_amplitude(a)
                reference_error=max(reference_error,abs(psi(mask)-reference)/max(1d0,abs(reference)))
            endif
        enddo
        deallocate(values,rows,pair12,pair34)
    end subroutine

    subroutine tensor_to_vector(x)
        real(8),intent(out) :: x(:)
        integer :: i,j,p,il,ir,iu,id
        do j=1,n
            do i=1,n
                do p=1,2
                    do id=1,D
                        do iu=1,D
                            do ir=1,D
                                do il=1,D
                                    x(full_index(block_index(il,ir,iu,id),p,site_index(i,j))) &
                                        =Tin(i,j)%di([p,il,ir,iu,id])
                                enddo
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
    end subroutine

    subroutine vector_to_tensor(x)
        real(8),intent(in) :: x(:)
        integer :: i,j,p,il,ir,iu,id
        do j=1,n
            do i=1,n
                do p=1,2
                    do id=1,D
                        do iu=1,D
                            do ir=1,D
                                do il=1,D
                                    call Tin(i,j)%setValue([p,il,ir,iu,id], &
                                        x(full_index(block_index(il,ir,iu,id),p,site_index(i,j))))
                                enddo
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
    end subroutine
end module
