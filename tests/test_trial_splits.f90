! Deterministic regression for the 3x3 energy cache and the multi-level sweep.
! Build in an isolated PBS job with D=2, Dc=4.
program test_trial_splits
    use mpi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use Tensor_type, only: assignment(=)
    use datas, only: n,l,D,Dc,base,j222,Tin,Tin_stat,spinconfig,set_seed,set_output_cpu_info,randomnumber
    use init, only: spin_init_random,spin_init_tensor,spin_destory
    use core, only: get_spin_weight
    use energy_compute, only: Heis_energy,Heis_energy_bound
    use grad_op_mc, only: get_gradient
    use sampling, only: mc_step_sz0,mc_sweep_sz0,get_channel
    implicit none
    type(spinconfig) :: chain,ref,trial
    integer :: ierr,rank,i,j,kind,batch,move,seed,bits(n,n)
    real(8) :: next_draw

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    if(n<4.or.n>12.or.D/=2.or.Dc/=4) call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    call set_output_cpu_info(rank,1,ierr)
    call initialize_fixture()
    do kind=1,2
        if(kind==1) then
            do j=1,n
                do i=1,n
                    bits(i,j)=(-1)**(i+j)
                enddo
            enddo
            chain%s=bits
            chain%spin_stat=1
            call spin_init_tensor(chain)
        else
            call set_seed(-6811-rank)
            call spin_init_random(chain)
        endif
        ! Fork before any splits. The reference keeps all raw tensors.
        ref=chain
        ref%compact_sr=.false.
        call get_spin_weight(ref)
        call get_channel(ref)
        chain%compact_sr=.true.
        call get_spin_weight(chain)
        call get_channel(chain)
        call check_value(chain%spin_weight,ref%spin_weight,'initial amplitude')
        call check_storage()
        call check_bonds()
        ! PBC_CHECK_DEFECT_PACK compares each optimized contraction and
        ! five-leg decomposition with the original TNSP expression.
        call check_gradient()
        do batch=1,2
            seed=-6539-73*kind-127*batch-rank
            call set_seed(seed)
            do move=1,batch*n*n
                call mc_step_sz0(ref,trial)
                ref=trial
                call spin_destory(trial)
            enddo
            next_draw=randomnumber()
            call set_seed(seed)
            call mc_sweep_sz0(chain,batch*n*n)
            call check_value(randomnumber(),next_draw,'RNG')
            call check_value(chain%spin_weight,ref%spin_weight,'amplitude')
            if(chain%spin_channel/=ref%spin_channel.or.any(chain%Tensor%num_imp/=0)) &
                call MPI_Abort(MPI_COMM_WORLD,2,ierr)
            do j=1,n
                do i=1,n
                    if(chain%s%ii([i,j])/=ref%s%ii([i,j])) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
                enddo
            enddo
            call check_storage()
            call check_bonds()
            call check_gradient()
        enddo
        call spin_destory(ref)
        call spin_destory(chain)
    enddo
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    if(rank==0) write(*,*) 'PASS bitwise trial splits, RNG, amplitudes, spins and bonds',n,base,D,Dc
    call MPI_Finalize(ierr)
contains
    ! Only fixture generation is needed here. The exact-enumeration helpers
    ! in small_system_support use 2**(n*n), which overflows at the larger sizes.
    subroutine initialize_fixture()
        integer :: x,y,p,il,ir,iu,id,site
        character(50) :: name
        real(8) :: value
        do y=1,n
            do x=1,n
                site=x+(y-1)*n
                call Tin(x,y)%allocate([2,D,D,D,D],'real(kind=8)')
                write(name,'("T",I0,"_",I0)') x,y
                call Tin(x,y)%setName(1,trim(name)//'.phy')
                call Tin(x,y)%setName(2,trim(name)//'.l')
                call Tin(x,y)%setName(3,trim(name)//'.r')
                call Tin(x,y)%setName(4,trim(name)//'.u')
                call Tin(x,y)%setName(5,trim(name)//'.d')
                do id=1,D
                    do iu=1,D
                        do ir=1,D
                            do il=1,D
                                do p=1,2
                                    value=0.85d0+0.1d0*p+0.12d0*(-1)**(x+y+p) &
                                        +0.04d0*sin(0.7d0*site+1.1d0*p+0.31d0*il+0.73d0*ir+0.43d0*iu+0.59d0*id)
                                    if(p==2.and.mod(x+y,2)==0) value=-value
                                    call Tin(x,y)%setValue([p,il,ir,iu,id],value/dble(D**2))
                                enddo
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
        Tin_stat=1
    end subroutine

    subroutine check_storage()
        integer :: lev,x,y
        do lev=1,2*l-1
            do y=1,size(chain%Tensor(lev)%Tt,2)
                do x=1,size(chain%Tensor(lev)%Tt,1)
                    associate(t=>chain%Tensor(lev)%Tt(x,y))
                        if(lev==1.or.lev==2*l-1) then
                            if(t%A%getRank()/=4) call MPI_Abort(MPI_COMM_WORLD,5,ierr)
                        else
                            if(t%node_stat/=1.or.t%A%getRank()/=0.or.t%BR%getRank()/=0.or.t%BD%getRank()/=0) &
                                call MPI_Abort(MPI_COMM_WORLD,6,ierr)
                        endif
                    end associate
                    if(ref%Tensor(lev)%Tt(x,y)%A%getRank()/=4) call MPI_Abort(MPI_COMM_WORLD,7,ierr)
                enddo
            enddo
        enddo
    end subroutine

    subroutine check_gradient()
        integer :: x,y,h
        real(8), pointer :: a(:),b(:)
        call get_gradient(chain)
        call get_gradient(ref)
        do y=1,n
            do x=1,n
                call chain%weight_gradient%Tt(x,y)%A%pointer(a)
                call ref%weight_gradient%Tt(x,y)%A%pointer(b)
                if(size(a)/=D**4.or.size(a)/=size(b)) call MPI_Abort(MPI_COMM_WORLD,8,ierr)
                do h=1,size(a)
                    call check_value(a(h),b(h),'gradient')
                enddo
                nullify(a,b)
            enddo
        enddo
    end subroutine

    subroutine check_bonds()
        integer :: x,y
        real(8) :: e,total
        call Heis_energy(chain)
        total=chain%spin_energy
        do x=1,n
            do y=1,n
                ! Without a workspace this takes the independent spin_flip_pair path.
                call Heis_energy_bound(ref,x,y,'x',e)
                call check_value(chain%spin_eg(x,y)%egx,e,'x')
                call Heis_energy_bound(ref,x,y,'y',e)
                call check_value(chain%spin_eg(x,y)%egy,e,'y')
                call Heis_energy_bound(ref,x,y,'w',e)
                call check_value(chain%spin_eg(x,y)%egz,j222*e,'w')
                call Heis_energy_bound(ref,x,mod(y,n)+1,'z',e)
                call check_value(chain%spin_eg(x,y)%egw,j222*e,'z')
            enddo
        enddo
        call Heis_energy(chain,cache_rows=1)
        call check_value(chain%spin_energy,total,'strip energy')
    end subroutine

    subroutine check_value(actual,expected,label)
        real(8), intent(in) :: actual,expected
        character(*), intent(in) :: label
        if(.not.ieee_is_finite(actual).or.transfer(actual,0_8)/=transfer(expected,0_8)) then
            write(*,*) 'FAIL ',label,rank,kind,actual,expected
            call MPI_Abort(MPI_COMM_WORLD,4,ierr)
        endif
    end subroutine
end program
