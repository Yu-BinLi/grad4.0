! Three real rank-3 nodes with two open indices on the short side.
! Input order is C(a,y,x), P(b,r,x), Q(s,t,y), with f=(s,t).
! The output approximates B(ab,rst) = sum_xy C P Q by U diag(sigma) VT.
! A rejected result is undefined. Inputs are never overwritten.
module pbc_leaf_kernel
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: leaf_svd
contains
    subroutine leaf_svd(na,nb,nr,nf,nx,ny,k,c,p,q,u,sigma,vt,ok)
        integer, intent(in) :: na,nb,nr,nf,nx,ny,k
        real(8), intent(in) :: c(na*ny,nx),p(nb*nr,nx),q(nf,ny)
        real(8), intent(out) :: u(na*nb,k),sigma(k),vt(k*nr,nf)
        logical, intent(out) :: ok
        real(8), allocatable :: qr(:,:),tau(:),upper(:,:),raw(:,:),w(:,:),mat(:,:)
        real(8), allocatable :: gram(:,:),eigen(:),vec(:,:),scratch(:),basis(:,:),res(:,:),orth(:,:)
        integer, allocatable :: iwork(:),support(:)
        integer :: ab,ry,tiny_side,info,found,b,r,y,i,j,offset,reason
        logical :: solved
        real(8) :: mag(3)
        ok=.false.
        if(min(na,nb,nr,nf,nx,ny,k)<=0.or.ny>nf) return
        ab=na*nb
        ry=nr*ny
        tiny_side=min(ab,ry)
        if(k>=tiny_side) return
        if(.not.all(ieee_is_finite(c)).or..not.all(ieee_is_finite(p)).or..not.all(ieee_is_finite(q))) return
        mag=[maxval(abs(c)),maxval(abs(p)),maxval(abs(q))]
        if(any(mag<1d-30).or.any(mag>1d30)) return

        ! Q = Z R. Z has orthonormal columns even when Q is rank deficient.
        ! Only R is needed for the compressed Gram. Form VT from the original Q.
        allocate(qr(nf,ny),tau(ny),upper(ny,ny),scratch(max(64*ny,40*tiny_side)))
        qr=q
        call dgeqrf(nf,ny,qr,nf,tau,scratch,size(scratch),info)
        if(info/=0) return
        upper=0d0
        do y=1,ny
            upper(1:y,y)=qr(1:y,y)
        enddo
        deallocate(qr,tau)

        ! W(ab,r,y) = sum_x C(a,y,x) P(b,r,x). Keep the storage order
        ! (a,b,r,y) so y or (r,y) can be treated as the column index.
        allocate(raw(na*ny,nb*nr),w(ab*nr,ny),mat(ab,ry))
        call dgemm('N','T',na*ny,nb*nr,nx,1d0,c,na*ny,p,nb*nr,0d0,raw,na*ny)
        do r=1,nr
            do b=1,nb
                offset=(r-1)*ab+(b-1)*na
                do y=1,ny
                    w(offset+1:offset+na,y)=raw((y-1)*na+1:y*na,(r-1)*nb+b)
                enddo
            enddo
        enddo
        deallocate(raw)
        call dgemm('N','T',ab*nr,ny,ny,1d0,w,ab*nr,upper,ny,0d0,mat,ab*nr)
        deallocate(upper)
        ! M(ab,r,h)=sum_y W(ab,r,y) R(h,y). B B^T = M M^T.
        ! On the physical layer, M usually has fewer columns than rows.
        ! Compress the five open legs first. The thin solver only
        ! supplies U. Recover the right factor from the uncompressed Q
        ! and check orthogonality and the residual on the original map.
        solved=.false.
        if(ab==ry.and.ab==k*k.and.any(k==[20,24,28,32])) then
            allocate(basis(k,ry))
            call pbc_thin_gram(ab,ry,k,mat,sigma,u,basis,reason)
            deallocate(basis)
            solved=reason==0
        endif
        if(.not.solved) then
        allocate(gram(tiny_side,tiny_side),vec(tiny_side,k+1),eigen(tiny_side))
        allocate(iwork(12*tiny_side),support(2*tiny_side))
        if(ab<=ry) then
            call dsyrk('U','N',ab,ry,1d0,mat,ab,0d0,gram,ab)
        else
            call dsyrk('U','T',ry,ab,1d0,mat,ab,0d0,gram,ry)
        endif
        call dsyevr('V','I','U',tiny_side,gram,tiny_side,0d0,0d0,tiny_side-k,tiny_side,0d0, &
                    found,eigen,vec,tiny_side,support,scratch,size(scratch),iwork,size(iwork),info)
        if(info/=0.or.found/=k+1) return
        deallocate(gram,iwork,support,scratch)
        if(.not.all(ieee_is_finite(eigen(1:found)))) return
        if(eigen(found)<=0d0.or.eigen(2)<=1d-4*eigen(found)) return
        if(eigen(2)-eigen(1)<=1d-5*eigen(found)) return
        if(ab<=ry) then
            u=vec(:,k+1:2:-1)
        else
            ! Reverse into scratch, keeping BLAS inputs contiguous.
            allocate(basis(ry,k))
            basis=vec(:,k+1:2:-1)
            call dgemm('N','N',ab,k,ry,1d0,mat,ab,basis,ry,0d0,u,ab)
            deallocate(basis)
            do j=1,k
                sigma(j)=norm2(u(:,j))
                if(.not.ieee_is_finite(sigma(j)).or.sigma(j)<=0d0) return
                u(:,j)=u(:,j)/sigma(j)
            enddo
        endif
        deallocate(vec)
        endif
        deallocate(mat)

        ! Project and check using the original factors, independently of R.
        ! Each row j in the flattened VT starts at j and has stride k.
        allocate(basis(k*nr,ny),orth(k,k),res(ab,k))
        call dgemm('T','N',k,ry,ab,1d0,u,ab,w,ab,0d0,basis,k)
        call dgemm('N','T',k*nr,nf,ny,1d0,basis,k*nr,q,nf,0d0,vt,k*nr)
        do j=1,k
            sigma(j)=norm2(vt(j::k,:))
            if(.not.ieee_is_finite(sigma(j)).or.sigma(j)<=0d0) return
            vt(j::k,:)=vt(j::k,:)/sigma(j)
        enddo
        if(any(sigma(2:) > sigma(:k-1)+5d-13*sigma(1))) return
        call dgemm('T','N',k,k,ab,1d0,u,ab,u,ab,0d0,orth,k)
        do i=1,k
            orth(i,i)=orth(i,i)-1d0
        enddo
        if(.not.all(ieee_is_finite(orth)).or.maxval(abs(orth))>5d-13) return
        call dgemm('N','T',k,k,nr*nf,1d0,vt,k,vt,k,0d0,orth,k)
        do i=1,k
            orth(i,i)=orth(i,i)-1d0
        enddo
        if(.not.all(ieee_is_finite(orth)).or.maxval(abs(orth))>5d-13) return
        call dgemm('N','N',k*nr,ny,nf,1d0,vt,k*nr,q,nf,0d0,basis,k*nr)
        call dgemm('N','T',ab,k,ry,1d0,w,ab,basis,k,0d0,res,ab)
        do j=1,k
            res(:,j)=res(:,j)-sigma(j)*u(:,j)
        enddo
        if(.not.all(ieee_is_finite(res)).or.norm2(res)>5d-13*sigma(1)) return
        ok=.true.
    end subroutine
end module pbc_leaf_kernel

module grad_op_mc
    use optimizer_timing, only: open_step_timing, checkpoint_finished, close_step_timing, timer_stamp, &
        accumulate_time, sample_finished, chain_setup, sweep, energy_eval, derivative, update
    use run_config, only: env_int, env_real, env_logical, seed_for_rank
    use mc_numerics, only: mc_stats, compute_chain_stats
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use Tensor_type
    use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	use sampling
	use energy_compute
	implicit none
    private :: apply_gradient_update,defect_pack,defect_copy,defect_contract,defect_svd
#ifdef PBC_CHECK_DEFECT_PACK
    private :: check_defect_tensor
#endif
    ! Reuse buffers only while evaluating one gradient. The two five-leg
    ! inputs are dead once their SVDs finish, before the next level starts.
    private :: defect_leaf_try, check_defect_leaf
#ifdef PBC_CHECK_DEFECT_LEAF
    logical, private, parameter :: verify_leaf=.true.
#else
    logical, private, parameter :: verify_leaf=.false.
#endif
#ifdef PBC_LEAF_STATS
    integer(8), private, save :: leaf_calls(8)=0,leaf_hits(8)=0
#endif
    private :: grad4_multiply,grad4_compare,grad4_identity,grad4_lookup
#ifndef PBC_GRAD4_TILE
#define PBC_GRAD4_TILE 4
#endif
    integer, parameter :: grad4_tile=PBC_GRAD4_TILE
    type :: grad4_scratch
        type(Tensor) :: left,mid,right
        real(8), allocatable :: slab(:),columns(:)
    end type
    type, private :: defect_workspace
        type(grad4_scratch) :: pullback
        type(Tensor) :: leaf(3,2)
        type(Tensor) :: cluster(2),packed(2)
    end type
    private :: open_step_timing, checkpoint_finished, close_step_timing, timer_stamp, &
        accumulate_time, sample_finished, chain_setup, sweep, energy_eval, derivative, update
	 
	integer,parameter :: step=15
	
contains
	
!	subroutine gradient_opti_read()
!		implicit none
!	end subroutine


    subroutine gradient_opti()
        implicit none
        integer :: state, steps, rank, numproc, ierr, i, j, ios, uenergy, uerr, udiag, utensor
        integer :: decay_start
        logical :: initialized, owns_mpi
        double precision :: eta, eta0, decay, minimum, tstart, sample_time
        double precision, allocatable :: energies(:)
        type(Tensor) :: delta(n,n), correlation(n,n)
        type(eg_site) :: bonds(n,n)
        type(spinconfig) :: chain_tail
        type(mc_stats) :: stats
        character(32) :: index_string
        call MPI_Initialized(initialized, ierr)
        owns_mpi=.not.initialized
        if (owns_mpi) call MPI_Init(ierr)
        call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
        call MPI_Comm_size(MPI_COMM_WORLD,numproc,ierr)
        call configure_sampling()
        call open_step_timing(rank)
        steps=env_int('PBC_STEPS',step)
        eta0=env_real('PBC_GRAD_STEP',0.003d0)
        decay=env_real('PBC_GRAD_DECAY',0.93d0)
        minimum=env_real('PBC_GRAD_MIN_STEP',0.0001d0)
        decay_start=env_int('PBC_GRAD_DECAY_START',15)
        if (steps<0 .or. eta0<=0 .or. decay<=0 .or. decay>1 .or. minimum<0) call MPI_Abort(MPI_COMM_WORLD,2,ierr)
        call set_output_cpu_info(rank,1,ierr)
        call set_seed(seed_for_rank(rank))
        call set_output_cpu_info(0,numproc,ierr)
        allocate(energies(n_ind))
        if (rank==0) then
            open(newunit=uenergy,file='gradE.txt',status='new',iostat=ios)
            if (ios/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
            open(newunit=uerr,file='var.txt',status='new',iostat=ios)
            if (ios/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
            open(newunit=udiag,file='gradient_diagnostics.dat',status='new',iostat=ios)
            if (ios/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
            write(udiag,'(a)') '# state mean variance sem_naive sem_block ESS tau_int sample_seconds eta seed'
            write(*,'(a)') 'Chain policy: initial thermalization only; reuse terminal spins after each tensor update.'
        endif
        do state=0,steps
            ! Preserve the updated state before sampling; energy follows later.
            if (rank==0) then
                write(index_string,'(i0)') state
                open(newunit=utensor,file='tensor'//trim(index_string)//'.dat',status='new',iostat=ios)
                if (ios/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
                do j=1,n
                    do i=1,n
                        call Tin(i,j)%write(utensor)
                    enddo
                enddo
                close(utensor)
            endif
            call checkpoint_finished(state)
            tstart=MPI_Wtime()
            call sampling_grad_sz0(state,rank,energies,delta,correlation,bonds, &
                spin_in=chain_tail,measure_gradient=state<steps)
            call compute_chain_stats(energies,MPI_COMM_WORLD,stats)
            if (stats%status/=0) call MPI_Abort(MPI_COMM_WORLD,4,ierr)
            sample_time=MPI_Wtime()-tstart
            eta=max(minimum,eta0*decay**max(0,state+1-decay_start))
            if (rank==0) then
                write(uenergy,*) state,stats%mean
                write(uerr,*) state,stats%sem_block
                write(udiag,*) state,stats%mean,stats%variance,stats%sem_naive,stats%sem_block, &
                    stats%ess,stats%tau_int,sample_time,eta,env_int('PBC_SEED',1729)
                flush(uenergy)
                flush(uerr)
                flush(udiag)
            endif
            if (state<steps) then
                tstart=timer_stamp()
                call apply_gradient_update(delta,correlation,stats,eta,rank)
                call accumulate_time(update,tstart)
            endif
            do j=1,n
                do i=1,n
                    call delta(i,j)%deallocate()
                    call correlation(i,j)%deallocate()
                enddo
            enddo
        enddo
        if (rank==0) then
            close(uenergy)
            close(uerr)
            close(udiag)
        endif
        call close_step_timing()
        deallocate(energies)
        call spin_destory(chain_tail)
        if (owns_mpi) call MPI_Finalize(ierr)
    end subroutine
	
    subroutine apply_gradient_update(delta,correlation,stats,eta,rank)
        type(Tensor), intent(inout) :: delta(n,n),correlation(n,n)
        type(mc_stats), intent(in) :: stats
        double precision, intent(in) :: eta
        integer, intent(in) :: rank
        double precision, allocatable :: local(:,:,:),total(:,:,:)
        double precision, pointer :: values(:)
        integer :: i,j,p,ierr,width

        ! All ranks have the same site dimensions and index order from Tin_init.
        ! Send a row of both accumulators together, then broadcast the new values.
        call Tin(1,1)%pointer(values)
        width=size(values)
        allocate(local(width,n,2),total(width,n,2))
        do j=1,n
            do i=1,n
                call delta(i,j)%pointer(values)
                local(:,i,1)=values
                call correlation(i,j)%pointer(values)
                local(:,i,2)=values
            enddo
            call MPI_Reduce(local,total,size(local),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
            if (rank==0) then
                do i=1,n
                    total(:,i,2)=2d0*(total(:,i,2)-stats%mean*total(:,i,1))/dble(stats%count)
                    if (.not.all(ieee_is_finite(total(:,i,2)))) call MPI_Abort(MPI_COMM_WORLD,5,ierr)
                    call Tin(i,j)%pointer(values)
                    do p=1,width
                        if (total(p,i,2)/=0d0) values(p)=values(p)-eta*randomnumber()*sign(1d0,total(p,i,2))
                    enddo
                    local(:,i,1)=values
                enddo
            endif
            call MPI_Bcast(local(1,1,1),width*n,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
            if (rank/=0) then
                do i=1,n
                    call Tin(i,j)%pointer(values)
                    values=local(:,i,1)
                enddo
            endif
        enddo
    end subroutine

	subroutine sampling_grad_sz0(step,rank,e1,delta,cor_delta_en,en_t,spin_in,measure_gradient)
        implicit none
        type(spinconfig) :: spin
        type(spinconfig), optional, intent(inout) :: spin_in
        logical, optional, intent(in) :: measure_gradient
        logical :: derivs, dump_samples, reuse_chain
        integer :: output_status
        real(8) :: stamp
        double precision, pointer :: delta_values(:), cor_values(:), env_values(:)
		!type(spinconfig) :: spin_out
		integer :: i,i0,j,i1,i2,i3,i4,i00,k,l
		integer :: step
		integer,intent(in) :: rank
		integer :: file_id
		type(Tensor) :: delta(n,n)
		type(Tensor) :: cor_delta_en(n,n)
		type(Tensor) :: gradient(n,n)
		double precision :: E
		double precision :: r
		double precision :: dt,dten
		integer :: dims(5)
		type(Tensor) :: w1,w2,w3
		type(eg_site) :: en_t(n,n)
		integer :: x
		double precision,allocatable :: e1(:)
		integer :: ierr
		 
		x=0
        derivs=.true.
        if (present(measure_gradient)) derivs=measure_gradient
        dump_samples=env_logical('PBC_DUMP_SAMPLES',.false.)
		 
		dims=D
		dims(1)=2
		
		do i=1,n
			do j=1,n
				call delta(i,j)%allocate(dims,'real(kind=8)')
				call cor_delta_en(i,j)%allocate(dims,'real(kind=8)')
                call delta(i,j)%pointer(delta_values)
                call cor_delta_en(i,j)%pointer(cor_values)
                delta_values=0d0
                cor_values=0d0
                nullify(delta_values,cor_values)

				en_t(i,j)%egx=0.0d0
				en_t(i,j)%egy=0.0d0
				en_t(i,j)%egz=0.0d0
				en_t(i,j)%egw=0.0d0
				 

			enddo
		enddo
		 
		
		 
		if(.not.(allocated(e1))) then
			allocate(e1(n_ind))
		endif
		e1=0.0d0 
		 
		
		 
				if (dump_samples) then
            open(newunit=file_id,file='step_'+step+'_output_rank'+rank+'.txt',status='new',iostat=output_status)
            if (output_status/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
        endif

		
		 

        stamp=timer_stamp()
        reuse_chain=.false.
        if (present(spin_in)) reuse_chain=spin_in%spin_stat==1
        if (reuse_chain) then
            ! Carry only the spins across a tensor update, never stale contractions.
            spin%s=spin_in%s
            spin%spin_stat=1
            call spin_init_tensor(spin)
            call get_spin_weight(spin)
            call get_channel(spin)
        else
            call thermalize_sz0(spin)
        endif
        call accumulate_time(chain_setup,stamp)
        call sample_finished(0,n_ind)

		call mpi_barrier(MPI_comm_world, ierr)
		 !!!end test


		 
		do i0=1,n_ind
			 
			 
			 
			stamp=timer_stamp()
            call mc_sweep_sz0(spin,n*n)
            call accumulate_time(sweep,stamp)
            call Heis_energy(spin)
            call accumulate_time(energy_eval,stamp)
            if (derivs) then
                call get_gradient(spin)
                call accumulate_time(derivative,stamp)
            endif
			 
			!for test
			!call spin%s%write(1)
			!do k=1,n
			!	do l=1,n
			!		call spin%weight_gradient%Tt(k,l)%A%write(1)
			!		call flush(1)
			!	enddo
			!enddo
			!stop
			!!!!
			 
			do k=1,n
				do l=1,n
					 
					if(spin%s%ii([k,l])==1) then
						i00=1
					else
						i00=2
					endif
                    if (derivs) then
                        if (.not.ieee_is_finite(spin%spin_weight) .or. spin%spin_weight==0d0) &
                            call MPI_Abort(MPI_COMM_WORLD,5,ierr)
                        call delta(k,l)%pointer(delta_values)
                        call cor_delta_en(k,l)%pointer(cor_values)
                        call spin%weight_gradient%Tt(k,l)%A%pointer(env_values)
                        delta_values(i00::2)=delta_values(i00::2)+env_values/spin%spin_weight
                        cor_values(i00::2)=cor_values(i00::2)+spin%spin_energy*(env_values/spin%spin_weight)
                        nullify(delta_values,cor_values,env_values)
                    endif
					
					 
					!!!!!!!!
					en_t(k,l)%egx=en_t(k,l)%egx+spin%spin_eg(k,l)%egx 
					en_t(k,l)%egy=en_t(k,l)%egy+spin%spin_eg(k,l)%egy 
					en_t(k,l)%egz=en_t(k,l)%egz+spin%spin_eg(k,l)%egz 
					en_t(k,l)%egw=en_t(k,l)%egw+spin%spin_eg(k,l)%egw 
					!!!!!!!!
					 
				enddo
			enddo
				 
			e1(i0)=spin%spin_energy
				 

			!call spin_write(spin,file_id) 
			if (dump_samples) call spin%s%write(file_id)
            call sample_finished(i0,n_ind)
			! Buffered sample output; flushing every sample is intentionally avoided.
				 
			 
		enddo
		 
        if (present(spin_in)) then
            spin_in%s=spin%s
            spin_in%spin_stat=1
        endif
		spin_thermal=spin%s
		if(spin_thermal_stat==0) then
			spin_thermal_stat=1
		endif
		
		 
		if (dump_samples) close(file_id)
        call spin_destory(spin)
		
		 
		 
    end subroutine
	 
	 
	 
	 
	!gradient of a TN to a tensor
	 

    ! The defect path uses real tensors of rank 3 to 5. TNSP implements
    ! .pb., .pf. and forward(name) as a series of full-sized permutations.
    ! Compose their index maps and copy once. Storage is Fortran ordered.
    subroutine defect_pack(dst,src,order)
        type(Tensor), intent(inout) :: dst
        type(Tensor), intent(in) :: src
        integer, intent(in) :: order(:)
        integer :: r,idx,shape_in(5),shape_out(5),stride(5),read_step(5)
        real(8), pointer :: a(:),b(:)
        r=size(order)
        shape_in=1
        shape_in(1:r)=src%dim()
        shape_out=1
        shape_out(1:r)=shape_in(order)
        stride(1)=1
        do idx=2,5
            stride(idx)=stride(idx-1)*shape_in(idx-1)
        enddo
        read_step=0
        read_step(1:r)=stride(order)
        call dst%empty()
        call dst%allocate(shape_out(1:r),'real(kind=8)')
        do idx=1,r
            call dst%setName(idx,src%getName(order(idx)))
        enddo
        call src%pointer(a)
        call dst%pointer(b)
        call defect_copy(a,b,shape_out,read_step,minloc(order,dim=1))
    end subroutine

    subroutine defect_copy(a,b,ext,read_step,fast)
        real(8), intent(in) :: a(*)
        real(8), intent(out) :: b(*)
        integer, intent(in) :: ext(5),read_step(5),fast
        integer :: h(5),u(5),v(5),idx,i1,i2,i3,i4,i5,src0,dst0,src1,dst1
        h=ext
        u=read_step
        v(1)=1
        do idx=2,5
            v(idx)=v(idx-1)*h(idx-1)
        enddo
        ! Keep both unit-stride axes in the innermost two loops. Relabel
        ! only the iteration order, leaving the tensor index map intact.
        if(fast>2) then
            h([2,fast])=h([fast,2])
            u([2,fast])=u([fast,2])
            v([2,fast])=v([fast,2])
        endif
        do i5=0,h(5)-1
          do i4=0,h(4)-1
            do i3=0,h(3)-1
              src0=1+i3*u(3)+i4*u(4)+i5*u(5)
              dst0=1+i3*v(3)+i4*v(4)+i5*v(5)
              if(fast==1) then
                do i2=0,h(2)-1
                  src1=src0+i2*u(2)
                  dst1=dst0+i2*v(2)
                  b(dst1:dst1+h(1)-1)=a(src1:src1+h(1)-1)
                enddo
              else
                do i2=0,h(2)-1
                  dst1=dst0+i2*v(2)
                  do i1=0,h(1)-1
                    b(dst1+i1)=a(src0+i2+i1*u(1))
                  enddo
                enddo
              endif
            enddo
          enddo
        enddo
    end subroutine

    ! Preserve the caller's contracted-axis order, including for two-leg
    ! products. Uncontracted legs remain in their original relative order.
    subroutine defect_contract(dst,a,ka,b,kb,buf)
        type(Tensor), intent(inout) :: dst,buf(2)
        type(Tensor), intent(in) :: a,b
        character(*), intent(in) :: ka(:),kb(:)
        integer :: ra,rb,nk,pa(5),pb(5),idx,p
#ifdef PBC_CHECK_DEFECT_PACK
        type(Tensor) :: ref
#endif
        ra=a%getRank()
        rb=b%getRank()
        nk=size(ka)
        if(ra>5.or.rb>5.or.a%getType()/=3.or.b%getType()/=3) then
            dst=contract(a,ka,b,kb)
            return
        endif
        do idx=1,nk
            pa(ra-nk+idx)=a%findOrder(ka(idx))
            pb(idx)=b%findOrder(kb(idx))
        enddo
        p=0
        do idx=1,ra
            if(any(pa(ra-nk+1:ra)==idx)) cycle
            p=p+1
            pa(p)=idx
        enddo
        p=nk
        do idx=1,rb
            if(any(pb(1:nk)==idx)) cycle
            p=p+1
            pb(p)=idx
        enddo
        call defect_pack(buf(1),a,pa(1:ra))
        call defect_pack(buf(2),b,pb(1:rb))
        if(nk>1) then
            call buf(1)%fuse(ra-nk+1,ra)
            call buf(2)%fuse(1,nk)
        endif
        ! Same TNSP matrix product (alpha=1, beta=0), directly into dst.
        call dst%ProductTensorRoutine(buf(1),buf(2),1d0)
#ifdef PBC_CHECK_DEFECT_PACK
        ref=contract(a,ka,b,kb)
        call check_defect_tensor(dst,ref,.true.)
#endif
    end subroutine

! Canonical incoming legs are (a,b,r,s,t), contracted pairs are
    ! (Cx,Px,Cy,Qy). Position tells where C,P,Q occur in the original
    ! left-to-right contraction. TNSP keeps this relative order under fuse.
    subroutine defect_leaf_try(c,p,q,edges,legs,renamed,position,short_left,cut,usv,ok)
        use pbc_leaf_kernel, only: leaf_svd
        type(Tensor), intent(in) :: c,p,q
        character(*), intent(in) :: edges(4),legs(5),renamed(5)
        integer, intent(in) :: position(3),cut
        logical, intent(in) :: short_left
        type(Tensor), intent(inout) :: usv(3)
        logical, intent(out) :: ok
        type(Tensor) :: cp,pp,qp,short_factor,long_factor
        integer :: pc(3),ppos(3),pq(3),dims(5),nx,ny,loc(5),short_order(2),long_order(3),i
        real(8), pointer :: cv(:),pv(:),qv(:),u(:),sigma(:),vt(:)
        ok=.false.
#ifdef PBC_DISABLE_DEFECT_LEAF
        return
#endif
        if(c%getRank()/=3.or.p%getRank()/=3.or.q%getRank()/=3) return
        if(c%getType()/=3.or.p%getType()/=3.or.q%getType()/=3) return
        pc=[c%findOrder(legs(1)),c%findOrder(edges(3)),c%findOrder(edges(1))]
        ppos=[p%findOrder(legs(2)),p%findOrder(legs(3)),p%findOrder(edges(2))]
        pq=[q%findOrder(legs(4)),q%findOrder(legs(5)),q%findOrder(edges(4))]
        dims=[c%dim(pc(1)),p%dim(ppos(1)),p%dim(ppos(2)),q%dim(pq(1)),q%dim(pq(2))]
        nx=c%dim(pc(3))
        ny=c%dim(pc(2))
        if(p%dim(ppos(3))/=nx.or.q%dim(pq(3))/=ny) return
        if(ny>dims(4)*dims(5).or.cut>=min(dims(1)*dims(2),dims(3)*ny)) return
        call defect_pack(cp,c,pc)
        call defect_pack(pp,p,ppos)
        call defect_pack(qp,q,pq)
        call short_factor%allocate([dims(1:2),cut],'real(kind=8)')
        call long_factor%allocate([cut,dims(3:5)],'real(kind=8)')
        call usv(2)%empty()
        call usv(2)%allocate([cut],'real(kind=8)')
        call cp%pointer(cv)
        call pp%pointer(pv)
        call qp%pointer(qv)
        call short_factor%pointer(u)
        call long_factor%pointer(vt)
        call usv(2)%pointer(sigma)
        call leaf_svd(dims(1),dims(2),dims(3),dims(4)*dims(5),nx,ny,cut,cv,pv,qv,u,sigma,vt,ok)
        if(.not.ok) return

        ! Stable filtering of the five external labels into SVD row/column
        ! groups. Never infer the original order from equal leg dimensions.
        loc=[pc(1)+3*position(1),ppos(1:2)+3*position(2),pq(1:2)+3*position(3)]
        short_order=[1,2]
        if(loc(1)>loc(2)) short_order=[2,1]
        do i=3,5
            long_order(1+count(loc(3:5)<loc(i)))=i-1
        enddo
        do i=1,2
            call short_factor%setName(i,trim(renamed(i)))
        enddo
        do i=3,5
            call long_factor%setName(i-1,trim(renamed(i)))
        enddo
        ! scale_svd_factors copies both sides, then the original caller
        ! unconditionally supplies the physical bond names for these modes.
        call short_factor%setName(3,'leaf.s')
        call long_factor%setName(1,'leaf.s')
        if(short_left) then
            call defect_pack(usv(1),short_factor,[short_order,3])
            call defect_pack(usv(3),long_factor,[1,long_order])
        else
            call defect_pack(usv(1),long_factor,[long_order,1])
            call defect_pack(usv(3),short_factor,[3,short_order])
        endif
    end subroutine

    ! Compare the retained matrices, allowing paired signs and orthogonal
    ! rotations inside an exactly repeated retained singular subspace.
    subroutine check_defect_leaf(ref,actual)
        type(Tensor), intent(in) :: ref(3),actual(3)
        integer :: h,i,j,k,rows,cols,last
        real(8), pointer :: xr(:),yr(:),sr(:),xa(:),ya(:),sa(:)
        real(8), pointer :: vr(:,:),va(:,:)
        real(8), allocatable :: ur(:,:),ua(:,:),diff(:,:)
        real(8) :: err2,scale
        do h=1,3
            if(ref(h)%getRank()/=actual(h)%getRank()) error stop 'leaf rank'
            if(any(ref(h)%dim()/=actual(h)%dim())) error stop 'leaf shape'
            if(h==2) cycle
            do i=1,ref(h)%getRank()
                if(h==1.and.i==ref(h)%getRank()) cycle
                if(h==3.and.i==1) cycle
                if(ref(h)%getName(i)/=actual(h)%getName(i)) error stop 'leaf external leg'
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
        if(.not.ieee_is_finite(scale).or.scale<=0d0) error stop 'leaf reference spectrum'
        if(.not.all(ieee_is_finite(sa)).or.norm2(sr-sa)>1d-11*scale) error stop 'leaf spectrum'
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
        if(.not.ieee_is_finite(err2).or.sqrt(err2)>1d-10) error stop 'leaf retained matrix'
    end subroutine

subroutine grad4_compare(actual,ref,reordered)
        logical, optional, intent(in) :: reordered
        type(Tensor), intent(in) :: actual,ref
        real(8), pointer :: a(:),b(:)
        integer :: i
        if(actual%getRank()/=ref%getRank()) error stop 'grad4 rank'
        if(any(actual%dim()/=ref%dim())) error stop 'grad4 shape'
        do i=1,actual%getRank()
            if(actual%getName(i)/=ref%getName(i)) error stop 'grad4 key'
        enddo
        call actual%pointer(a)
        call ref%pointer(b)
#ifdef PBC_GRAD4_BC
        if(present(reordered)) then
            if(reordered) then
                if(.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) error stop 'grad4 pair finite'
                if(maxval(abs(a-b))>5d-13*maxval(abs(b))) error stop 'grad4 pair relative residual'
                return
            endif
        endif
#endif
        do i=1,size(a)
            if(.not.ieee_is_finite(a(i)).or.transfer(a(i),0_8)/=transfer(b(i),0_8)) then
                print *, 'grad4 mismatch element, packed, reference',i,a(i),b(i)
                error stop 'grad4 bits'
            endif
        enddo
    end subroutine

    logical function grad4_identity(bond,e,axis1,axis2) result(valid)
        type(Tensor), intent(in) :: bond
        integer, intent(in) :: e
        character(*), intent(in) :: axis1,axis2
        real(8), pointer :: x(:)
        integer :: i,j
        valid=.false.
        if(bond%getRank()/=2.or.bond%getType()/=3) return
        if(bond%outNameFlag()/=1.or.any(bond%dim()/=e)) return
        if(.not.((bond%getName(1)==axis1.and.bond%getName(2)==axis2).or. &
                 (bond%getName(1)==axis2.and.bond%getName(2)==axis1))) return
        call bond%pointer(x)
        do j=1,e
            do i=1,e
                if(x(i+(j-1)*e)/=merge(1d0,0d0,i==j)) return
            enddo
        enddo
        valid=.true.
    end function

    subroutine grad4_prepare(dst,a,br,bd)
        type(Tensor), intent(inout) :: dst
        type(Tensor), intent(in) :: a,br,bd
        type(Tensor) :: ref
        real(8), pointer :: data0(:)
        logical :: ready
        ready=.false.
#ifndef PBC_DISABLE_GRAD4_PACK
        if(a%getRank()==4.and.a%getType()==3.and.a%outNameFlag()==1) then
            if(all(a%outName()==['nabla.l','nabla.r','nabla.u','nabla.d'])) then
                ready=grad4_identity(br,a%dim(2),'nabla.l','nabla.r').and. &
                      grad4_identity(bd,a%dim(4),'nabla.u','nabla.d')
                if(ready) then
                    call a%pointer(data0)
                    ready=all(ieee_is_finite(data0))
                endif
            endif
        endif
#endif
        if(ready) then
            ! Absorbing the right leg and then the down leg appends r,d.
            call defect_pack(dst,a,[1,3,2,4])
#ifdef PBC_CHECK_GRAD4
            ref=contract(a,['nabla.r'],br,['nabla.l'])
            ref=contract(ref,['nabla.d'],bd,['nabla.u'])
            call grad4_compare(dst,ref)
#endif
        else
            dst=contract(a,['nabla.r'],br,['nabla.l'])
            dst=contract(dst,['nabla.d'],bd,['nabla.u'])
        endif
    end subroutine

    subroutine grad4_finish(dst,raw)
        type(Tensor), intent(inout) :: dst,raw
        character(7), parameter :: keys(4)=['nabla.l','nabla.r','nabla.u','nabla.d']
        integer :: order(4),i
#ifndef PBC_DISABLE_GRAD4_PACK
        if(raw%getRank()==4.and.raw%getType()==3) then
            do i=1,4
                order(i)=raw%findOrder(keys(i))
            enddo
            call defect_pack(dst,raw,order)
#ifdef PBC_CHECK_GRAD4
            call raw%permute(keys)
            call grad4_compare(dst,raw)
#endif
            return
        endif
#endif
        call raw%permute(keys)
        dst=raw
    end subroutine

    subroutine grad4_reference(dst,a,ka,b,kb,b2,a2,c,kc,cluster,packed)
        type(Tensor), intent(in) :: a,b,c
        character(*), intent(in) :: ka,kb,b2,a2,kc(2)
        type(Tensor), intent(inout) :: dst,cluster,packed(2)
        call defect_contract(cluster,a,[ka],b,[kb],packed)
        call cluster%setName(b2,'g4.b')
        call cluster%setName(a2,'g4.a')
        call defect_contract(dst,cluster,['g4.b','g4.a'],c,kc,packed)
    end subroutine

    integer function grad4_lookup(a,key) result(pos)
        type(Tensor), intent(in) :: a
        character(*), intent(in) :: key
        integer :: i
        pos=0
        do i=1,a%getRank()
            if(a%getName(i)/=key) cycle
            if(pos/=0) then
                pos=0
                return
            endif
            pos=i
        enddo
    end function

    ! A(i,j,y,s) B(s,t,x) -> H(i,j,t,x,y), then H C(x,y,u) -> G(i,j,t,u).
    ! Free indices i,j,t,u stay in source order. The default path uses the
    ! defect_contract reduction order. PBC_GRAD4_BC instead sums x first.
    subroutine try_grad4_pair(dst,a,ka,b,kb,b2,a2,c,kc,work,requested,ok)
        type(Tensor), intent(in) :: a,b,c
        character(*), intent(in) :: ka,kb,b2,a2,kc(2)
        type(Tensor), intent(inout) :: dst
        type(grad4_scratch), intent(inout) :: work
        integer, intent(in) :: requested
        logical, intent(out) :: ok
        real(8), pointer :: left(:),middle(:),right(:),output(:)
        integer :: e,pa(4),pb(3),pc(3),i,h,width,need,stat
        ok=.false.
        if(a%getRank()/=4.or.b%getRank()/=3.or.c%getRank()/=3) return
        if(a%getType()/=3.or.b%getType()/=3.or.c%getType()/=3) return
        if(a%outNameFlag()/=1.or.b%outNameFlag()/=1.or.c%outNameFlag()/=1) return
        e=a%dim(1)
        ! Revert to the unmodified pair for unqualified shapes and tile sizes.
        if(.not.(e==4.or.e==20.or.e==24.or.e==32)) return
        if(requested/=2) return
        if(any(a%dim()/=e).or.any(b%dim()/=e).or.any(c%dim()/=e)) return
        pa(4)=grad4_lookup(a,ka)
        pa(3)=grad4_lookup(a,a2)
        pb(1)=grad4_lookup(b,kb)
        pb(3)=grad4_lookup(b,b2)
        pc(1)=grad4_lookup(c,kc(1))
        pc(2)=grad4_lookup(c,kc(2))
        if(min(pa(3),pa(4),pb(1),pb(3),pc(1),pc(2))==0) return
        if(pa(3)==pa(4).or.pb(1)==pb(3).or.pc(1)==pc(2)) return
        h=0
        do i=1,4
            if(i==pa(3).or.i==pa(4)) cycle
            h=h+1
            pa(h)=i
        enddo
        pb(2)=6-pb(1)-pb(3)
        pc(3)=6-pc(1)-pc(2)
        width=merge(4,requested,e==4)
        need=e**4*width
        if(allocated(work%slab)) then
            if(size(work%slab)<need.or.size(work%columns)<e*e*width) deallocate(work%slab,work%columns)
        endif
        if(.not.allocated(work%slab)) then
            allocate(work%slab(need),work%columns(e*e*width),stat=stat)
            if(stat/=0) then
                if(allocated(work%slab)) deallocate(work%slab)
                if(allocated(work%columns)) deallocate(work%columns)
                return
            endif
        endif
        call defect_pack(work%left,a,pa)
        call defect_pack(work%mid,b,pb)
        call defect_pack(work%right,c,pc)
        call dst%empty()
        call dst%allocate([e,e,e,e],'real(kind=8)')
        call dst%setName(1,a%getName(pa(1)))
        call dst%setName(2,a%getName(pa(2)))
        call dst%setName(3,b%getName(pb(2)))
        call dst%setName(4,c%getName(pc(3)))
        call work%left%pointer(left)
        call work%mid%pointer(middle)
        call work%right%pointer(right)
        call dst%pointer(output)
        call grad4_multiply(e,width,left,middle,right,work%columns,work%slab,output)
        ok=.true.
    end subroutine

    subroutine grad4_multiply(e,width,a,b,c,cols,slab,g)
        integer, intent(in) :: e,width
        real(8), intent(in) :: a(e**3,e),b(e,e,e),c(e*e,e)
        real(8), intent(out) :: cols(e*e*width),slab(e**4*width),g(e**3,e)
        integer :: first,nt,m,rows,ld,x,y,offset
        m=e*e
#ifdef PBC_GRAD4_BC
        ! A(ij,ys) [B(st,x) C(x,yu)] -> G(ij,tu).
        ! Scratch is already >=2*e^4 on all selected shapes. Transpose the
        ! m by e slice for each u so ys is the reduction axis in the last GEMM.
        if(width>=2) then
            call dgemm('N','N',m,m,e,1d0,b(1,1,1),m,c(1,1),e,0d0,slab(1),m)
            do x=0,e-1
                offset=x*m*e
                do y=1,e
                    do first=0,m-1
                        slab(m*m+offset+y+first*e)=slab(offset+1+first+(y-1)*m)
                    enddo
                enddo
            enddo
            call dgemm('N','N',m,m,m,1d0,a(1,1),m,slab(1+m*m),m,0d0,g(1,1),m)
            return
        endif
#endif
        ld=m*e
        do first=1,e,width
            nt=min(width,e-first+1)
            rows=m*nt
            ! Pack B(s,t,x) restricted to this free t interval, including
            ! a possible shorter last interval. No reduction is partitioned.
            do x=1,e
                offset=(x-1)*e*nt
                cols(1+offset:offset+e*nt)=reshape(b(:,first:first+nt-1,x),[e*nt])
            enddo
            do y=1,e
                call dgemm('N','N',m,nt*e,e,1d0,a(1+(y-1)*m,1),ld,cols(1),e,0d0,slab(1+(y-1)*rows*e),m)
            enddo
            ! x is faster than y in the packed slab. ldc skips the other
            ! panels in each destination column without an output permute.
            call dgemm('N','N',rows,e,m,1d0,slab(1),rows,c(1,1),m,0d0,g(1+(first-1)*m,1),ld)
        enddo
    end subroutine

    subroutine defect_svd(a,name_u,name_v,cut,usv,buf)
        type(Tensor), intent(in) :: a
        character(*), intent(in) :: name_u,name_v
        integer, intent(in) :: cut
        type(Tensor), intent(inout) :: usv(3),buf
        integer :: idx,nu,nv,order(5)
#ifdef PBC_CHECK_DEFECT_PACK
        type(Tensor) :: ref(3)
#endif
        if(a%getRank()/=5.or.a%getType()/=3) then
            usv=a%SVDTensor(name_u,name_v,cut)
            return
        endif
        nu=0
        nv=0
        do idx=1,5
            if(a%outTensorName(idx)==name_u) then
                nu=nu+1
                order(nu)=idx
            else if(a%outTensorName(idx)==name_v) then
                nv=nv+1
            endif
        enddo
        if(nu+nv/=5.or.min(nu,nv)/=2) then
            usv=a%SVDTensor(name_u,name_v,cut)
            return
        endif
        nv=0
        do idx=1,5
            if(a%outTensorName(idx)/=name_v) cycle
            nv=nv+1
            order(nu+nv)=idx
        enddo
        ! This is SVDcutoff_name's stable forward(name_u) followed by
        ! the same two fuses, the same SVD_TData_routine and two splits.
        call defect_pack(buf,a,order)
        call buf%fuse(1,nu)
        call buf%fuse(2,nv+1)
        call buf%SVDroutine(usv(1),usv(2),usv(3),cut)
        call usv(1)%split()
        call usv(3)%split()
#ifdef PBC_CHECK_DEFECT_PACK
        ref=a%SVDTensor(name_u,name_v,cut)
        do idx=1,3
            call check_defect_tensor(usv(idx),ref(idx),.false.)
        enddo
#endif
    end subroutine

#ifdef PBC_CHECK_DEFECT_PACK
    subroutine check_defect_tensor(actual,reference,check_names)
        type(Tensor), intent(in) :: actual,reference
        logical, intent(in) :: check_names
        real(8), pointer :: a(:),b(:)
        integer :: idx
        if(actual%getRank()/=reference%getRank()) error stop 'defect rank mismatch'
        if(any(actual%dim()/=reference%dim())) error stop 'defect dimensions mismatch'
        if(check_names) then
            do idx=1,actual%getRank()
                if(actual%getName(idx)/=reference%getName(idx)) error stop 'defect axis mismatch'
            enddo
        endif
        call actual%pointer(a)
        call reference%pointer(b)
        do idx=1,size(a)
            if(transfer(a(idx),0_8)/=transfer(b(idx),0_8)) error stop 'defect bits mismatch'
        enddo
    end subroutine
#endif

	subroutine get_gradient(spin1)
		implicit none
		type(spinconfig) :: spin1
        type(terminal_factors), allocatable :: factors
        type(defect_workspace) :: scratch
		integer :: i,j
		 
		if(spin1%spin_stat==0 .or. spin1%Tensor(1)%tn_stat==0) then
			write(*,*) spin1%spin_stat, spin1%Tensor(1)%tn_stat
			stop 'error at gradient'
		endif
		 
		 
		if(spin1%weight_gradient%tn_stat==0) then
            if(base==3) allocate(factors)
#ifdef PBC_LEAF_STATS
            leaf_calls=0
            leaf_hits=0
#endif
			 
			if(.not. allocated(spin1%weight_gradient%Tt)) then
				allocate(spin1%weight_gradient%Tt(n,n))
			else
				deallocate(spin1%weight_gradient%Tt)
				allocate(spin1%weight_gradient%Tt(n,n))
			endif
			 
			do i=1,n
				do j=1,n
					!call spin1%Tensor(1)%Tt(i,j)%A%write(555)
					spin1%weight_gradient%Tt(i,j)=contract_with_defect(spin1%Tensor,i,j,l,factors,scratch)
				enddo
			enddo
		
			spin1%weight_gradient%tn_stat=1
#ifdef PBC_LEAF_STATS
            write(*,'(a,16(1x,i0))') 'PBC_LEAF_CALLS_HITS',leaf_calls,leaf_hits
#endif
		else
		endif
	end subroutine
	
	 
	 
	recursive function contract_with_defect(tn1,i,j,l1,factors,scratch) result(nabla)
		implicit none
		integer,intent(in) :: l1
        type(terminal_factors), optional, intent(inout) :: factors
        type(defect_workspace), optional, target, intent(inout) :: scratch
        type(defect_workspace), target :: local_scratch
        type(defect_workspace), pointer :: work
		!type(tn),allocatable :: tn1(:),tn2(:)
		type(tn) :: tn1(2*l1-1)
		type(node) :: nabla
		type(node) :: nd1
		integer,intent(in) :: i,j
		type(tn) :: tn3,tn4
		type(Tensor) :: w1,w2,w3
		type(Tensor) :: BBRR,BBDD,BBUU,BBLL
		integer :: n1,n2,lth
		integer :: i1,j1,i2,j2,i3
		character(len=30) :: name1(5),name2(5)
		type(Tensor) :: USV(3)
		double precision :: temp
		integer :: d0,d1,d2
		integer :: next(2,2)
		type(Tensor) :: A11,A22,A33,A44
		integer :: a1i,a2i,a3i,a4i
        integer :: i0,j0,k,jj,n_imp,n_imp1
        logical :: leaf_ok(2),grad4_ok
        type(Tensor) :: grad4_raw
		 

		if(present(scratch)) then
            work=>scratch
        else
            work=>local_scratch
        endif

        !if(.not. allocated(tn1)) then
		!	stop 'error at def_cont: tn1 not allocated'
		!else
			n1=size(tn1)
			if(.not.(n1==2*l1-1)) then
				stop 'error at def_cont: tn1 length error'
			endif
			 
		!endif
			 
			
		
		 
		if(any(tn1%tn_stat==0)) then
			stop 'error at defect_cont'
		endif
		
		n1=size(tn1(1)%Tt,1)
		n2=size(tn1(1)%Tt,2)
		if((.not.(n1==2**(l1-1)*base)).or.(.not.(n1==n2))) then
			stop 'error at defect_cont: tn size error' 
		endif
		
		
		if(n1==2) then
			nabla%A=contract_2x2(tn1(1),0,i,j)
		elseif(n1==3) then
			nabla%A=contract_3x3(tn1(1),0,i,j,factors)
			 
		else
			  
			do i1=2,2*l1-1                               !Only 1st layer can have imp!!
			
				if(allocated(tn1(i1)%imp)) then
					stop 'error at def_cont: imp already allocated'
				endif
			enddo

			call inh_imp_pos(i,j,next,'o',n1)
			
			if(allocated(tn1(1)%imp)) then
				lth=tn1(1)%num_imp
			else
				lth=0
			endif
			 
			allocate(tn1(2)%imp(min(n1*n1/2,2+2*lth)))
			
			if(lth>0) then
				 
				do i1=1,lth                           !first SVD all the impurities, suppose all other tensors are SVDed.
				 
					if((tn1(1)%imp(i1)%imp_stat==1).and.(tn1(1)%imp(i1)%nd%node_stat==0)) then
						if(mod(tn1(1)%imp(i1)%pos(1)+tn1(1)%imp(i1)%pos(2),2)==0) then
							call svdA(tn1(1)%imp(i1)%nd)
						else
							call svdB(tn1(1)%imp(i1)%nd)
						endif
					 
					 
		            endif
                
				enddo
			 
			endif
			
			if((mod(i,2)==0) .and. (mod(j,2)==0)) then
				
				 
				i1=i-1
				if(i1<1) i1=n1
				j1=j-1
				if(j1<1) j1=n1
				
				 
							
				a1i=0
				a2i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j) then

						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j1) then
						
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(1)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif
							 
		
				if(a1i==0) then
					A11=tn1(1)%Tt(i1,j1)%A1
				endif
				if(a2i==0) then
					A22=tn1(1)%Tt(i1,j)%A2
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i,j1)%A4
					tn1(2)%imp(1)%nd%BD=tn1(1)%Tt(i,j1)%B24
				endif
								 
				call set_bond_name(tn1(2)%imp(1)%nd%BD,'BB','u')
							 
                call defect_leaf_try(A11,A44,A22,['A1.d','A4.u','A1.r','A2.l'], &
                    ['A1.s','A4.s','A4.r','A2.s','A2.d'],[character(5) :: 'A2.l','A2.d','de1.l','de1.r','de1.u'], &
                    [1,3,2],.true.,Dc,work%leaf(:,1),leaf_ok(1))
#ifdef PBC_LEAF_STATS
                leaf_calls(1)=leaf_calls(1)+1
                if(leaf_ok(1)) leaf_hits(1)=leaf_hits(1)+1
#endif
                if(verify_leaf.or..not.leaf_ok(1)) then
				w1=contract(A11,['A1.r'],A22,['A2.l'])
                endif
                if(verify_leaf.or..not.leaf_ok(1)) then
				call defect_contract(work%cluster(1),w1,['A1.d'],A44,['A4.u'],work%packed)
                endif
				 
				tn1(2)%imp(1)%pos=next(1,:)
				tn1(2)%imp(1)%imp_stat=2
				
				i2=i+1
				if(i2>n1) i2=1
				j2=j+1
				if(j2>n1) j2=1
				 
				a2i=0
				a3i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j2) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(2)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and. tn1(1)%imp(k)%pos(2)==j) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(2)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif
							 
		
				if(a2i==0) then
					A22=tn1(1)%Tt(i,j2)%A2
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i2,j2)%A3
					tn1(2)%imp(2)%nd%BR=tn1(1)%Tt(i2,j2)%B13
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i2,j)%A4
					tn1(2)%imp(2)%nd%BD=tn1(1)%Tt(i2,j)%B24
				endif
								 
				call set_bond_name(tn1(2)%imp(2)%nd%BD,'BB','u')
				call set_bond_name(tn1(2)%imp(2)%nd%BR,'BB','l')
				 
                call defect_leaf_try(A33,A44,A22,['A3.l','A4.r','A3.u','A2.d'], &
                    ['A3.s','A4.s','A4.u','A2.s','A2.l'],[character(5) :: 'A1.r','A1.d','de2.d','de2.u','de2.r'], &
                    [2,1,3],.true.,Dc,work%leaf(:,2),leaf_ok(2))
#ifdef PBC_LEAF_STATS
                leaf_calls(2)=leaf_calls(2)+1
                if(leaf_ok(2)) leaf_hits(2)=leaf_hits(2)+1
#endif
                if(verify_leaf.or..not.leaf_ok(2)) then
				w1=contract(A44,['A4.r'],A33,['A3.l'])
                endif
                if(verify_leaf.or..not.leaf_ok(2)) then
				call defect_contract(work%cluster(2),w1,['A3.u'],A22,['A2.d'],work%packed)
                endif

				tn1(2)%imp(2)%pos=next(2,:)
				tn1(2)%imp(2)%imp_stat=2
				
                n_imp=2
                 
				if(lth>0) then
					
					  
                    do i0=1,lth
						 
						if(tn1(1)%imp(i0)%imp_stat==1) then
				 
				 
							call inh_imp_pos(tn1(1)%imp(i0)%pos(1),tn1(1)%imp(i0)%pos(2),next,'o',n1)
				 
                            
							do j0=1,2
					 
								if(.not. any(tn1(2)%imp%pos(1)==next(j0,1).and.tn1(2)%imp%pos(2)==next(j0,2))) then
									n_imp=n_imp+1
						 
									!if(n_imp>lth+4) then
									!	stop 'error at inh_imp: seg fault'
									!endif
							 
									tn1(2)%imp(n_imp)%pos=next(j0,:) 
						 
							 
									i1=next(j0,1)
									if(mod(i1,2)==0) then
										j1=2*next(j0,2)
									else
										j1=2*next(j0,2)-1
									endif
									 
									i2=i1+1
									if(i2>n1) i2=1
									j2=j1+1
									if(j2>n1) j2=1
								
									a1i=0
									a2i=0
									a3i=0
									a4i=0
							
									do k=1,lth
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
											A11=tn1(1)%imp(k)%nd%A1
											
											a1i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i1.and. tn1(1)%imp(k)%pos(2)==j2) then
											A22=tn1(1)%imp(k)%nd%A2
											
											a2i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
											A33=tn1(1)%imp(k)%nd%A3
											tn1(2)%imp(n_imp)%nd%BR=tn1(1)%imp(k)%nd%B13
											a3i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j1) then
											A44=tn1(1)%imp(k)%nd%A4
											tn1(2)%imp(n_imp)%nd%BD=tn1(1)%imp(k)%nd%B24
											
											a4i=1
										endif
								 
								 
										if(k==lth) then
											if(a1i==0) then
												A11=tn1(1)%Tt(i1,j1)%A1
											endif
											if(a2i==0) then
												A22=tn1(1)%Tt(i1,j2)%A2
											endif
											if(a3i==0) then
												A33=tn1(1)%Tt(i2,j2)%A3
												tn1(2)%imp(n_imp)%nd%BR=tn1(1)%Tt(i2,j2)%B13
											endif
											if(a4i==0) then
												A44=tn1(1)%Tt(i2,j1)%A4
												tn1(2)%imp(n_imp)%nd%BD=tn1(1)%Tt(i2,j1)%B24
												
											endif
										endif
										 
									enddo
							 
									call contract4to1(A11,A22,A33,A44,tn1(2)%imp(n_imp)%nd)
								
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BD,'BB','u')
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BR,'BB','l')
						 
									tn1(2)%imp(n_imp)%imp_stat=1
									 
								endif
						  
							enddo
							  
                        endif
                    enddo
                endif
                 
                tn1(2)%num_imp=n_imp
                    
				    
				    
                if(verify_leaf.or..not.leaf_ok(1)) then
				name1=work%cluster(1)%outName() 
				 
				call work%cluster(1)%setName('A2.s','de1.r')
				call work%cluster(1)%setName('A4.r','de1.l')
				call work%cluster(1)%setName('A2.d','de1.u')
				call work%cluster(1)%setName('A1.s','A2.l')
				call work%cluster(1)%setName('A4.s','A2.d')
				 
				d1=work%cluster(1)%dim('de1.r')*work%cluster(1)%dim('de1.l')*work%cluster(1)%dim('de1.u')
				d2=work%cluster(1)%dim('A2.l')*work%cluster(1)%dim('A2.d')
				d0=min(d1,d2,Dc)
				 
				call defect_svd(work%cluster(1),'A2','de1',d0,USV,work%packed(1))
                endif
                if(leaf_ok(1)) then
                    if(verify_leaf) call check_defect_leaf(USV,work%leaf(:,1))
                    USV=work%leaf(:,1)
                    d0=USV(2)%dim(1)
                endif
				 
				call tn1(2)%imp(1)%nd%B24%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(1)%nd%B24%eye()
				 
				do i1=1,d0
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(1)%nd%B24%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
					 
				enddo
				call scale_svd_factors(USV,tn1(2)%imp(1)%nd%A2,tn1(2)%imp(1)%nd%A4)
				call tn1(2)%imp(1)%nd%A2%setName(tn1(2)%imp(1)%nd%A2%getRank(),'A2.s')
				call tn1(2)%imp(1)%nd%A4%setName(1,'de1.s')
                if(verify_leaf.or..not.leaf_ok(1)) then
				do i1=1,5
					call work%cluster(1)%setName(i1,name1(i1))
				enddo
                endif
				 
				!write(1,*) 'ok1'
				!call tn1(2)%imp(1)%nd%A2%write(1)
				!call flush(1)
				tn1(2)%imp(1)%nd%A2=absorb_bond_rank3(tn1(2)%imp(1)%nd%A2,tn1(2)%imp(1)%nd%BD,'d')
				call tn1(2)%imp(1)%nd%A2%setName('A2')
				 
				!write(1,*) 'ok2'
				!call tn1(2)%imp(1)%nd%A2%write(1)
				!call flush(1)
				    
                if(verify_leaf.or..not.leaf_ok(2)) then
				name2=work%cluster(2)%outName() 
				 
				call work%cluster(2)%setName('A2.s','de2.u')
				call work%cluster(2)%setName('A4.u','de2.d')
				call work%cluster(2)%setName('A2.l','de2.r')
				call work%cluster(2)%setName('A3.s','A1.r')
				call work%cluster(2)%setName('A4.s','A1.d')
				 
				d1=work%cluster(2)%dim('de2.r')*work%cluster(2)%dim('de2.u')*work%cluster(2)%dim('de2.d')
				d2=work%cluster(2)%dim('A1.r')*work%cluster(2)%dim('A1.d')
				d0=min(d1,d2,Dc)
				 
				call defect_svd(work%cluster(2),'A1','de2',d0,USV,work%packed(1))
                endif
                if(leaf_ok(2)) then
                    if(verify_leaf) call check_defect_leaf(USV,work%leaf(:,2))
                    USV=work%leaf(:,2)
                    d0=USV(2)%dim(1)
                endif
				 
				call tn1(2)%imp(2)%nd%B13%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(2)%nd%B13%eye()
					 
				do i1=1,d0
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(2)%nd%B13%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
					 
				enddo
				call scale_svd_factors(USV,tn1(2)%imp(2)%nd%A1,tn1(2)%imp(2)%nd%A3)
				call tn1(2)%imp(2)%nd%A1%setName(tn1(2)%imp(2)%nd%A1%getRank(),'A1.s')
				call tn1(2)%imp(2)%nd%A3%setName(1,'de2.s')
				
				!write(1,*) 'ok3'
				!call tn1(2)%imp(2)%nd%A1%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A1=absorb_bond_rank3(tn1(2)%imp(2)%nd%A1,tn1(2)%imp(2)%nd%BR,'r')
				tn1(2)%imp(2)%nd%A1=absorb_bond_rank3(tn1(2)%imp(2)%nd%A1,tn1(2)%imp(2)%nd%BD,'d')
				call tn1(2)%imp(2)%nd%A1%setName('A1')
				!write(1,*) 'ok4'
				!call tn1(2)%imp(2)%nd%A1%write(1)
				!call flush(1)
				 
                if(verify_leaf.or..not.leaf_ok(2)) then
				do i1=1,5
					call work%cluster(2)%setName(i1,name2(i1))
                enddo
                endif
				 
                if(n_imp>2) then
                     
                	do i0=3,n_imp
                    	if(mod(tn1(2)%imp(i0)%pos(1),2)==0) then
                        	call svdA(tn1(2)%imp(i0)%nd)
	                    else
    	                    call svdB(tn1(2)%imp(i0)%nd)
        	            endif
                    
            	    enddo
                 
                endif
                 
                
                
                allocate(tn1(3)%imp(min(n1*n1/4,2*n_imp)))
                
                n_imp1=0
                 
                do i0=1,n_imp
                 
                    call inh_imp_pos(tn1(2)%imp(i0)%pos(1),tn1(2)%imp(i0)%pos(2),next,'e',n1)
                  
                    do j0=1,2
                         
                        if((.not. any(tn1(3)%imp%pos(1)==next(j0,1).and.tn1(3)%imp%pos(2)==next(j0,2))).and.&
                        & (.not. (next(j0,1)==i/2.and. next(j0,2)==j/2))) then
                             
                            n_imp1=n_imp1+1
                        
                            tn1(3)%imp(n_imp1)%pos=next(j0,:) 
						 
                            i1=2*next(j0,1)-1
                            j1=next(j0,2)
									 
                            i2=i1-1  
                			if(i2==0) i2=n1
                             
						    j2=j1+1
                            if(j2>n1/2) j2=1
								
                			a1i=0
			    			a2i=0
                            a3i=0
            		    	a4i=0
							
						    do k=1,n_imp
                                if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                				    A11=tn1(2)%imp(k)%nd%A1
        							a1i=1
                                endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
    		    					A22=tn1(2)%imp(k)%nd%A2
									tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%imp(k)%nd%B24
                                    a2i=1
            					endif
    							if(tn1(2)%imp(k)%pos(1)==i1+1.and. tn1(2)%imp(k)%pos(2)==j1) then
                                    A33=tn1(2)%imp(k)%nd%A3
									tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%imp(k)%nd%B13
                                    a3i=1
                            	endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
            						A44=tn1(2)%imp(k)%nd%A4
    								a4i=1
                                endif
								 
								 
                        		if(k==n_imp) then
                					if(a1i==0) then
        								A11=tn1(2)%Tt(i2,j1)%A1
                                    endif
                                    if(a2i==0) then
                            			A22=tn1(2)%Tt(i1,j2)%A2
										tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%Tt(i1,j2)%B24
                    				endif
            						if(a3i==0) then
    									A33=tn1(2)%Tt(i1+1,j1)%A3
										tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%Tt(i1+1,j1)%B13
                                    endif
                            		if(a4i==0) then
                    					A44=tn1(2)%Tt(i1,j1)%A4
            						endif
                                endif
										 
                            enddo
							
							 
                			call contract4to1(A11,A22,A33,A44,tn1(3)%imp(n_imp1)%nd)
								 
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.u','T'+next(j0,1)+'_'+next(j0,2)+'.r')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.l','T'+next(j0,1)+'_'+next(j0,2)+'.u')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.d','T'+next(j0,1)+'_'+next(j0,2)+'.l')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.r','T'+next(j0,1)+'_'+next(j0,2)+'.d')
						 
								
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BD,'T'+next(j0,1)+'_'+next(j0,2),'u')
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BR,'T'+next(j0,1)+'_'+next(j0,2),'l')
							 
        					tn1(3)%imp(n_imp1)%imp_stat=1
							 
                        endif
						  
                    enddo

                enddo
                
                tn1(3)%num_imp=n_imp1
                
                nd1=contract_with_defect(tn1(3:2*l1-1),i/2,j/2,l1-1,factors,work)
                
                
                i1=i-1
                j1=j/2
									 
                i2=i1-1  
    			if(i2==0) i2=n1
                             
                j2=j1+1
                if(j2>n1/2) j2=1
								
                a1i=0
    			a2i=0
							
                do k=1,n_imp
                    if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
        			    A11=tn1(2)%imp(k)%nd%A1
                        a1i=1
                    endif
        			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
                        A22=tn1(2)%imp(k)%nd%A2
						BBRR=tn1(2)%imp(k)%nd%B24
                        a2i=1
					endif		 
								 
                    if(k==n_imp) then
        				if(a1i==0) then
                            A11=tn1(2)%Tt(i2,j1)%A1
                        endif
                        if(a2i==0) then
                            A22=tn1(2)%Tt(i1,j2)%A2
							BBRR=tn1(2)%Tt(i1,j2)%B24
                		endif

                    endif
            					 
                enddo
				 
				call set_bond_name(BBRR,'nabla','l')
				BBDD=tn1(2)%imp(2)%nd%B13
				call set_bond_name(BBDD,'nabla','u')
                
				call grad4_prepare(w1,nd1%A,BBRR,BBDD)
                grad4_ok=.false.
#ifndef PBC_DISABLE_GRAD4_PANEL
                call try_grad4_pair(w2,w1,'nabla.r',A22,'A2.s','A2.l','nabla.u', &
                    A11,['A1.r','A1.s'],work%pullback,grad4_tile,grad4_ok)
#endif
                if(.not.grad4_ok) then
                    call defect_contract(work%cluster(1),w1,['nabla.r'],A22,['A2.s'],work%packed)
				 
				call work%cluster(1)%setName('A2.l','w1.l1')
				call work%cluster(1)%setName('nabla.u','w1.u2')
				
				call defect_contract(w2,work%cluster(1),['w1.l1','w1.u2'],A11,['A1.r','A1.s'],work%packed)
                endif
#ifdef PBC_CHECK_GRAD4
                if(grad4_ok) then
                    call grad4_reference(grad4_raw,w1,'nabla.r',A22,'A2.s','A2.l','nabla.u', &
                        A11,['A1.r','A1.s'],work%cluster(1),work%packed)
                    call grad4_compare(w2,grad4_raw,.true.)
                endif
#endif
				 
				call w2%setName('A1.d','w2.d1')
				call w2%setName('nabla.l','w2.l2')
				call defect_contract(work%cluster(1),w2,['w2.d1','w2.l2'],tn1(2)%imp(1)%nd%A4,['de1.r','de1.s'],work%packed)
				 
				call work%cluster(1)%setName('A2.d','w3.d1')
				call work%cluster(1)%setName('nabla.d','w3.d2')
				call defect_contract(grad4_raw,work%cluster(1),['w3.d1','w3.d2'],tn1(2)%imp(2)%nd%A3,['de2.u','de2.s'],work%packed)
				
				call grad4_raw%setName('de2.r','nabla.r') 
				call grad4_raw%setName('de1.l','nabla.l') 
				call grad4_raw%setName('de2.d','nabla.d') 
				call grad4_raw%setName('de1.u','nabla.u') 
                
                
                
                
                !end of part (mod(i,2)==0) .and. (mod(j,2)==0)
				!!!!!!!
            else if((mod(i,2)==1) .and. (mod(j,2)==1)) then
                
                
                				
				i1=i-1
				if(i1<1) i1=n1
				j1=j-1
                if(j1<1) j1=n1
				
				
				 
							
				a1i=0
				a2i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j1) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(1)%nd%BD=tn1(1)%imp(k)%nd%B24
						
						a4i=1
					endif
								  
				enddo
				 
				endif
							 
		
				if(a1i==0) then
					A11=tn1(1)%Tt(i1,j1)%A1
				endif
				if(a2i==0) then
					A22=tn1(1)%Tt(i1,j)%A2
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i,j1)%A4
					tn1(2)%imp(1)%nd%BD=tn1(1)%Tt(i,j1)%B24
					
				endif
						
				
				call set_bond_name(tn1(2)%imp(1)%nd%BD,'BB','u')
							 
                call defect_leaf_try(A11,A22,A44,['A1.r','A2.l','A1.d','A4.u'], &
                    ['A1.s','A2.s','A2.d','A4.s','A4.r'],[character(5) :: 'A3.l','A3.u','de1.u','de1.d','de1.l'], &
                    [1,2,3],.false.,Dc,work%leaf(:,1),leaf_ok(1))
#ifdef PBC_LEAF_STATS
                leaf_calls(3)=leaf_calls(3)+1
                if(leaf_ok(1)) leaf_hits(3)=leaf_hits(3)+1
#endif
                if(verify_leaf.or..not.leaf_ok(1)) then
				w1=contract(A11,['A1.r'],A22,['A2.l'])
                endif
                if(verify_leaf.or..not.leaf_ok(1)) then
				call defect_contract(work%cluster(1),w1,['A1.d'],A44,['A4.u'],work%packed)
                endif
				 
				tn1(2)%imp(1)%pos=next(1,:)
				
				tn1(2)%imp(1)%imp_stat=2
				
				i2=i+1
				if(i2>n1) i2=1
				j2=j+1
				if(j2>n1) j2=1
				 
				a2i=0
				a3i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j2) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(2)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(2)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif

				if(a2i==0) then
					A22=tn1(1)%Tt(i,j2)%A2
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i2,j2)%A3
					tn1(2)%imp(2)%nd%BR=tn1(1)%Tt(i2,j2)%B13
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i2,j)%A4
					tn1(2)%imp(2)%nd%BD=tn1(1)%Tt(i2,j)%B24
				endif

				call set_bond_name(tn1(2)%imp(2)%nd%BD,'BB','u')
				call set_bond_name(tn1(2)%imp(2)%nd%BR,'BB','l')
								 
				 
                call defect_leaf_try(A33,A22,A44,['A3.u','A2.d','A3.l','A4.r'], &
                    ['A3.s','A2.s','A2.l','A4.s','A4.u'],[character(5) :: 'A4.r','A4.u','de2.r','de2.l','de2.d'], &
                    [2,3,1],.false.,Dc,work%leaf(:,2),leaf_ok(2))
#ifdef PBC_LEAF_STATS
                leaf_calls(4)=leaf_calls(4)+1
                if(leaf_ok(2)) leaf_hits(4)=leaf_hits(4)+1
#endif
                if(verify_leaf.or..not.leaf_ok(2)) then
				w1=contract(A44,['A4.r'],A33,['A3.l'])
                endif
                if(verify_leaf.or..not.leaf_ok(2)) then
				call defect_contract(work%cluster(2),w1,['A3.u'],A22,['A2.d'],work%packed)
                endif
				 
				tn1(2)%imp(2)%pos=next(2,:)
				
				tn1(2)%imp(2)%imp_stat=2
			
				 
				 
				 
                n_imp=2
                 
				if(lth>0) then
					
					  
                    do i0=1,lth
						 
						if(tn1(1)%imp(i0)%imp_stat==1) then
				 
				 
							call inh_imp_pos(tn1(1)%imp(i0)%pos(1),tn1(1)%imp(i0)%pos(2),next,'o',n1)
				 
                            
							do j0=1,2
					 
								if(.not. any(tn1(2)%imp%pos(1)==next(j0,1).and.tn1(2)%imp%pos(2)==next(j0,2))) then
									n_imp=n_imp+1
						 
									!if(n_imp>lth+4) then
									!	stop 'error at inh_imp: seg fault'
									!endif
							 
									tn1(2)%imp(n_imp)%pos=next(j0,:) 
						 
							 
									i1=next(j0,1)
									if(mod(i1,2)==0) then
										j1=2*next(j0,2)
									else
										j1=2*next(j0,2)-1
									endif
									 
									i2=i1+1
									if(i2>n1) i2=1
									j2=j1+1
									if(j2>n1) j2=1
								
									a1i=0
									a2i=0
									a3i=0
									a4i=0
							
									do k=1,lth
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
											A11=tn1(1)%imp(k)%nd%A1
											a1i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j2) then
											A22=tn1(1)%imp(k)%nd%A2
											a2i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
											A33=tn1(1)%imp(k)%nd%A3
											tn1(2)%imp(n_imp)%nd%BR=tn1(1)%imp(k)%nd%B13
											a3i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j1) then
											A44=tn1(1)%imp(k)%nd%A4
											tn1(2)%imp(n_imp)%nd%BD=tn1(1)%imp(k)%nd%B24
											a4i=1
										endif
								 
								 
										if(k==lth) then
											if(a1i==0) then
												A11=tn1(1)%Tt(i1,j1)%A1
											endif
											if(a2i==0) then
												A22=tn1(1)%Tt(i1,j2)%A2
											endif
											if(a3i==0) then
												A33=tn1(1)%Tt(i2,j2)%A3
												tn1(2)%imp(n_imp)%nd%BR=tn1(1)%Tt(i2,j2)%B13
											endif
											if(a4i==0) then
												A44=tn1(1)%Tt(i2,j1)%A4
												tn1(2)%imp(n_imp)%nd%BD=tn1(1)%Tt(i2,j1)%B24
											endif
										endif

										 
									enddo
							 
									call contract4to1(A11,A22,A33,A44,tn1(2)%imp(n_imp)%nd)
									 
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BD,'BB','u')
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BR,'BB','l')
								 
						 
									tn1(2)%imp(n_imp)%imp_stat=1
									 
								endif
						  
							enddo
							  
                        endif
                    enddo
                endif
                 
                tn1(2)%num_imp=n_imp
                    
				    
                if(verify_leaf.or..not.leaf_ok(1)) then
				name1=work%cluster(1)%outName()
				 
				call work%cluster(1)%setName('A2.s','A3.u')
				call work%cluster(1)%setName('A4.r','de1.l')
				call work%cluster(1)%setName('A2.d','de1.u')
				call work%cluster(1)%setName('A1.s','A3.l')
				call work%cluster(1)%setName('A4.s','de1.d')
			 
				 
				 
				d1=work%cluster(1)%dim('de1.d')*work%cluster(1)%dim('de1.l')*work%cluster(1)%dim('de1.u')
				d2=work%cluster(1)%dim('A3.l')*work%cluster(1)%dim('A3.u')
				d0=min(d1,d2,Dc)
				 
				 
				call defect_svd(work%cluster(1),'de1','A3',d0,USV,work%packed(1))
                endif
                if(leaf_ok(1)) then
                    if(verify_leaf) call check_defect_leaf(USV,work%leaf(:,1))
                    USV=work%leaf(:,1)
                    d0=USV(2)%dim(1)
                endif
				  
				call tn1(2)%imp(1)%nd%B13%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(1)%nd%B13%eye()
				 
				do i1=1,d0
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(1)%nd%B13%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				call scale_svd_factors(USV,tn1(2)%imp(1)%nd%A1,tn1(2)%imp(1)%nd%A3)
				call tn1(2)%imp(1)%nd%A1%setName(tn1(2)%imp(1)%nd%A1%getRank(),'de1.s')
				call tn1(2)%imp(1)%nd%A3%setName(1,'A3.s')
				
				
				!write(1,*) 'ok13'
				!call tn1(2)%imp(1)%nd%A1%write(1)
				!call flush(1)
				tn1(2)%imp(1)%nd%A1=contract(tn1(2)%imp(1)%nd%A1,'de1.d',tn1(2)%imp(1)%nd%BD,tn1(2)%imp(1)%nd%BD%getName('u'))
				call tn1(2)%imp(1)%nd%A1%setName('de1')
				!write(1,*) 'ok14'
				!call tn1(2)%imp(1)%nd%A1%write(1)
				!call flush(1)
				 
                if(verify_leaf.or..not.leaf_ok(1)) then
				do i1=1,5
					call work%cluster(1)%setName(i1,name1(i1))
				enddo
                endif
				 
				 
				    
                if(verify_leaf.or..not.leaf_ok(2)) then
				name2=work%cluster(2)%outName()
				 
				call work%cluster(2)%setName('A4.s','de2.l')
				call work%cluster(2)%setName('A2.l','de2.r')
				call work%cluster(2)%setName('A4.u','de2.d')
				call work%cluster(2)%setName('A2.s','A4.u')
				call work%cluster(2)%setName('A3.s','A4.r')
				
				 
				d1=work%cluster(2)%dim('de2.r')*work%cluster(2)%dim('de2.l')*work%cluster(2)%dim('de2.d')
				d2=work%cluster(2)%dim('A4.r')*work%cluster(2)%dim('A4.u')
				d0=min(d1,d2,Dc)
				 
				call defect_svd(work%cluster(2),'de2','A4',d0,USV,work%packed(1))
                endif
                if(leaf_ok(2)) then
                    if(verify_leaf) call check_defect_leaf(USV,work%leaf(:,2))
                    USV=work%leaf(:,2)
                    d0=USV(2)%dim(1)
                endif
				 
				call tn1(2)%imp(2)%nd%B24%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(2)%nd%B24%eye()
				 
				do i1=1,d0
					
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(2)%nd%B24%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				call scale_svd_factors(USV,tn1(2)%imp(2)%nd%A2,tn1(2)%imp(2)%nd%A4)
				call tn1(2)%imp(2)%nd%A2%setName(tn1(2)%imp(2)%nd%A2%getRank(),'de2.s')
				call tn1(2)%imp(2)%nd%A4%setName(1,'A4.s')
				
				!write(1,*) 'ok15'
				!call tn1(2)%imp(2)%nd%A2%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A2=contract(tn1(2)%imp(2)%nd%A2,'de2.l',tn1(2)%imp(2)%nd%BD,tn1(2)%imp(2)%nd%BD%getName('d'))
				call tn1(2)%imp(2)%nd%A2%setName(tn1(2)%imp(2)%nd%A2%getName('u'),'de2.l')
				!write(1,*) 'ok16'
				!call tn1(2)%imp(2)%nd%A2%write(1)
				!call flush(1)
				 
				!write(1,*) 'ok5'
				!call tn1(2)%imp(2)%nd%A4%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A4=absorb_bond_rank3(tn1(2)%imp(2)%nd%A4,tn1(2)%imp(2)%nd%BR,'r')
				call tn1(2)%imp(2)%nd%A4%setName('A4')
				!write(1,*) 'ok6'
				!call tn1(2)%imp(2)%nd%A4%write(1)
				!call flush(1)
				 
                if(verify_leaf.or..not.leaf_ok(2)) then
				do i1=1,5
					call work%cluster(2)%setName(i1,name2(i1))
                enddo
                endif
				 
				 
                if(n_imp>2) then
                     
                	do i0=3,n_imp
                	    if(mod(tn1(2)%imp(i0)%pos(1),2)==0) then
                    	    call svdA(tn1(2)%imp(i0)%nd)
	                    else
    	                    call svdB(tn1(2)%imp(i0)%nd)
        	            endif
                    
            	    enddo
                 
                endif
                 
                
                
                allocate(tn1(3)%imp(min(n1*n1/4,2*n_imp)))
                
                n_imp1=0
                 
                
                jj=j-1
                if(j==1) jj=n1
            
                do i0=1,n_imp
                 
                    call inh_imp_pos(tn1(2)%imp(i0)%pos(1),tn1(2)%imp(i0)%pos(2),next,'e',n1)
                  
                    do j0=1,2
                         
                        if((.not. any(tn1(3)%imp%pos(1)==next(j0,1).and.tn1(3)%imp%pos(2)==next(j0,2))).and.&
                        & (.not. (next(j0,1)==(i+1)/2.and. next(j0,2)==jj/2))) then
                             
                            n_imp1=n_imp1+1
                        
                            tn1(3)%imp(n_imp1)%pos=next(j0,:) 
						 
                            i1=2*next(j0,1)-1
                            j1=next(j0,2)
									 
                            i2=i1-1  
                			if(i2==0) i2=n1
                             
						    j2=j1+1
                            if(j2>n1/2) j2=1
								
                			a1i=0
			    			a2i=0
                            a3i=0
            		    	a4i=0
							
						    do k=1,n_imp
                                if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                				    A11=tn1(2)%imp(k)%nd%A1
        							a1i=1
                                endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
    		    					A22=tn1(2)%imp(k)%nd%A2
									tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%imp(k)%nd%B24
                                    a2i=1
            					endif
    							if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                                    A33=tn1(2)%imp(k)%nd%A3
									tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%imp(k)%nd%B13
                                    a3i=1
                            	endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
            						A44=tn1(2)%imp(k)%nd%A4
    								a4i=1
                                endif
								 
								 
                        		if(k==n_imp) then
                					if(a1i==0) then
        								A11=tn1(2)%Tt(i2,j1)%A1
                                    endif
                                    if(a2i==0) then
                            			A22=tn1(2)%Tt(i1,j2)%A2
										tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%Tt(i1,j2)%B24
                    				endif
            						if(a3i==0) then
    									A33=tn1(2)%Tt(i1+1,j1)%A3
										tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%Tt(i1+1,j1)%B13
                                    endif
                            		if(a4i==0) then
                    					A44=tn1(2)%Tt(i1,j1)%A4
            						endif
                                endif
										 
                            enddo
                         
                			call contract4to1(A11,A22,A33,A44,tn1(3)%imp(n_imp1)%nd)
								
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.u','T'+next(j0,1)+'_'+next(j0,2)+'.r')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.l','T'+next(j0,1)+'_'+next(j0,2)+'.u')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.d','T'+next(j0,1)+'_'+next(j0,2)+'.l')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.r','T'+next(j0,1)+'_'+next(j0,2)+'.d')
						 
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BD,'T'+next(j0,1)+'_'+next(j0,2),'u')
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BR,'T'+next(j0,1)+'_'+next(j0,2),'l')
						 
        					tn1(3)%imp(n_imp1)%imp_stat=1
									 
                        endif
						  
                    enddo

                enddo
                
                tn1(3)%num_imp=n_imp1
                
                
                
                nd1=contract_with_defect(tn1(3:2*l1-1),(i+1)/2,jj/2,l1-1,factors,work)
                
                i1=i
                j1=jj/2
									 
                i2=i1-1  
    			if(i2==0) i2=n1
                         
                j2=j1+1
                if(j2>n1/2) j2=1
								

                a3i=0
    	    	a4i=0
                        
                do k=1,n_imp

                    if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                        A33=tn1(2)%imp(k)%nd%A3
						BBDD=tn1(2)%imp(k)%nd%B13
                        a3i=1
                	endif
        			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
                        A44=tn1(2)%imp(k)%nd%A4
            			a4i=1
                    endif
								 
								 
                    if(k==n_imp) then

        				if(a3i==0) then
                            A33=tn1(2)%Tt(i1+1,j1)%A3
							BBDD=tn1(2)%Tt(i1+1,j1)%B13
                        endif
                		if(a4i==0) then

                            A44=tn1(2)%Tt(i1,j1)%A4
                		endif
                    endif
										 
                enddo
				 
				call set_bond_name(BBDD,'nabla','u')
				BBRR=tn1(2)%imp(2)%nd%B24
				call set_bond_name(BBRR,'nabla','l')
				 
                
                call grad4_prepare(w1,nd1%A,BBRR,BBDD)
                grad4_ok=.false.
#ifndef PBC_DISABLE_GRAD4_PANEL
                call try_grad4_pair(w2,w1,'nabla.l',A44,'A4.s','A4.r','nabla.d', &
                    A33,['A3.l','A3.s'],work%pullback,grad4_tile,grad4_ok)
#endif
                if(.not.grad4_ok) then
                    call defect_contract(work%cluster(1),w1,['nabla.l'],A44,['A4.s'],work%packed)
				 
				call work%cluster(1)%setName('A4.r','w1.r1')
				call work%cluster(1)%setName('nabla.d','w1.d2')

				call defect_contract(w2,work%cluster(1),['w1.r1','w1.d2'],A33,['A3.l','A3.s'],work%packed)
                endif
#ifdef PBC_CHECK_GRAD4
                if(grad4_ok) then
                    call grad4_reference(grad4_raw,w1,'nabla.l',A44,'A4.s','A4.r','nabla.d', &
                        A33,['A3.l','A3.s'],work%cluster(1),work%packed)
                    call grad4_compare(w2,grad4_raw,.true.)
                endif
#endif
				 
				call w2%setName('A4.u','w2.u1')
				call w2%setName('nabla.u','w2.u2')
				call defect_contract(work%cluster(1),w2,['w2.u1','w2.u2'],tn1(2)%imp(1)%nd%A1,['de1.d','de1.s'],work%packed)
				 
				call work%cluster(1)%setName('A3.u','w3.u1')
				call work%cluster(1)%setName('nabla.r','w3.r2')
				call defect_contract(grad4_raw,work%cluster(1),['w3.u1','w3.r2'],tn1(2)%imp(2)%nd%A2,['de2.l','de2.s'],work%packed)
				
				call grad4_raw%setName('de2.r','nabla.r') 
				call grad4_raw%setName('de1.l','nabla.l') 
				call grad4_raw%setName('de2.d','nabla.d') 
				call grad4_raw%setName('de1.u','nabla.u') 
			
				 
				 
                 
				!end of (mod(i,2)==1).and. (mod(j,2)==1)
				!!!!!!!
            elseif((mod(i,2)==0).and. (mod(j,2)==1)) then
                !write(1,*)'ok22'
				!call flush(1)
                
                				
				i1=i-1
				
				j1=j+1

				
				 
							
				a1i=0
				a2i=0
				a3i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j1) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(1)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
								 
				enddo
				 
				endif
							 

				if(a1i==0) then
					A11=tn1(1)%Tt(i1,j)%A1
				endif
				if(a2i==0) then
					A22=tn1(1)%Tt(i1,j1)%A2
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i,j1)%A3
					tn1(2)%imp(1)%nd%BR=tn1(1)%Tt(i,j1)%B13

				endif
								
				
				call set_bond_name(tn1(2)%imp(1)%nd%BR,'BB','l')
							 
                call defect_leaf_try(A22,A33,A11,['A2.d','A3.u','A2.l','A1.r'], &
                    ['A2.s','A3.s','A3.l','A1.s','A1.d'],[character(5) :: 'A4.u','A4.r','de1.r','de1.l','de1.u'], &
                    [2,3,1],.false.,Dc,work%leaf(:,1),leaf_ok(1))
#ifdef PBC_LEAF_STATS
                leaf_calls(5)=leaf_calls(5)+1
                if(leaf_ok(1)) leaf_hits(5)=leaf_hits(5)+1
#endif
                if(verify_leaf.or..not.leaf_ok(1)) then
				w1=contract(A11,['A1.r'],A22,['A2.l'])
                endif
                if(verify_leaf.or..not.leaf_ok(1)) then
				call defect_contract(work%cluster(1),w1,['A2.d'],A33,['A3.u'],work%packed)
                endif
				 
				tn1(2)%imp(1)%pos=next(1,:)
				tn1(2)%imp(1)%imp_stat=2
				
				 
				i2=i+1
				if(i2>n1) i2=1
				j2=j-1
				if(j2<1) j2=n1
				 
				a1i=0
				a3i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j2) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(2)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(2)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif
							 
		
				if(a1i==0) then
					A11=tn1(1)%Tt(i,j2)%A1
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i2,j)%A3
					tn1(2)%imp(2)%nd%BR=tn1(1)%Tt(i2,j)%B13
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i2,j2)%A4
					tn1(2)%imp(2)%nd%BD=tn1(1)%Tt(i2,j2)%B24
				endif


				call set_bond_name(tn1(2)%imp(2)%nd%BR,'BB','l')
				call set_bond_name(tn1(2)%imp(2)%nd%BD,'BB','u')
								 
				 
                call defect_leaf_try(A44,A33,A11,['A4.r','A3.l','A4.u','A1.d'], &
                    ['A4.s','A3.s','A3.u','A1.s','A1.r'],[character(5) :: 'A1.d','A1.r','de2.d','de2.u','de2.l'], &
                    [1,2,3],.true.,Dc,work%leaf(:,2),leaf_ok(2))
#ifdef PBC_LEAF_STATS
                leaf_calls(6)=leaf_calls(6)+1
                if(leaf_ok(2)) leaf_hits(6)=leaf_hits(6)+1
#endif
                if(verify_leaf.or..not.leaf_ok(2)) then
				w1=contract(A44,['A4.r'],A33,['A3.l'])
                endif
				tn1(2)%imp(2)%pos=next(2,:)
                if(verify_leaf.or..not.leaf_ok(2)) then
				call defect_contract(work%cluster(2),w1,['A4.u'],A11,['A1.d'],work%packed)
                endif
				tn1(2)%imp(2)%imp_stat=2
				
                n_imp=2
                 
				if(lth>0) then
					
					  
                    do i0=1,lth
						 
						if(tn1(1)%imp(i0)%imp_stat==1) then
				 
				 
							call inh_imp_pos(tn1(1)%imp(i0)%pos(1),tn1(1)%imp(i0)%pos(2),next,'o',n1)
				 
                            
							do j0=1,2
					 
								if(.not. any(tn1(2)%imp%pos(1)==next(j0,1).and.tn1(2)%imp%pos(2)==next(j0,2))) then
									n_imp=n_imp+1
						 
									!if(n_imp>lth+4) then
									!	stop 'error at inh_imp: seg fault'
									!endif
							 
									tn1(2)%imp(n_imp)%pos=next(j0,:) 
						 
							 
									i1=next(j0,1)
									if(mod(i1,2)==0) then
										j1=2*next(j0,2)
									else
										j1=2*next(j0,2)-1
									endif
									 
									i2=i1+1
									if(i2>n1) i2=1
									j2=j1+1
									if(j2>n1) j2=1
								
									a1i=0
									a2i=0
									a3i=0
									a4i=0
							
									do k=1,lth
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
											A11=tn1(1)%imp(k)%nd%A1
											a1i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j2) then
											A22=tn1(1)%imp(k)%nd%A2
											a2i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
											A33=tn1(1)%imp(k)%nd%A3
											tn1(2)%imp(n_imp)%nd%BR=tn1(1)%imp(k)%nd%B13
											a3i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j1) then
											A44=tn1(1)%imp(k)%nd%A4
											tn1(2)%imp(n_imp)%nd%BD=tn1(1)%imp(k)%nd%B24
											a4i=1
										endif
								 
								 
										if(k==lth) then
											if(a1i==0) then
												A11=tn1(1)%Tt(i1,j1)%A1
											endif
											if(a2i==0) then
												A22=tn1(1)%Tt(i1,j2)%A2
											endif
											if(a3i==0) then
												A33=tn1(1)%Tt(i2,j2)%A3
												tn1(2)%imp(n_imp)%nd%BR=tn1(1)%Tt(i2,j2)%B13
											endif
											if(a4i==0) then
												A44=tn1(1)%Tt(i2,j1)%A4
												tn1(2)%imp(n_imp)%nd%BD=tn1(1)%Tt(i2,j1)%B24
											endif
										endif
										
										 
									enddo
							 
									call contract4to1(A11,A22,A33,A44,tn1(2)%imp(n_imp)%nd)
									 
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BD,'BB','d')
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BR,'BB','r')
								
						 
									tn1(2)%imp(n_imp)%imp_stat=1
									 
								endif
						  
							enddo
							  
                        endif
                    enddo
                endif
                 
                tn1(2)%num_imp=n_imp
                    
				    
				    
                if(verify_leaf.or..not.leaf_ok(1)) then
				name1=work%cluster(1)%outName() 
				 
				call work%cluster(1)%setName('A1.s','de1.l')
				call work%cluster(1)%setName('A3.l','de1.r')
				call work%cluster(1)%setName('A1.d','de1.u')
				call work%cluster(1)%setName('A2.s','A4.u')
				call work%cluster(1)%setName('A3.s','A4.r')
				 
				d1=work%cluster(1)%dim('de1.r')*work%cluster(1)%dim('de1.l')*work%cluster(1)%dim('de1.u')
				d2=work%cluster(1)%dim('A4.u')*work%cluster(1)%dim('A4.r')
				d0=min(d1,d2,Dc)
				 
				call defect_svd(work%cluster(1),'de1','A4',d0,USV,work%packed(1))
                endif
                if(leaf_ok(1)) then
                    if(verify_leaf) call check_defect_leaf(USV,work%leaf(:,1))
                    USV=work%leaf(:,1)
                    d0=USV(2)%dim(1)
                endif
				 
				call tn1(2)%imp(1)%nd%B24%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(1)%nd%B24%eye()
				 
				do i1=1,d0
					
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(1)%nd%B24%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				call scale_svd_factors(USV,tn1(2)%imp(1)%nd%A2,tn1(2)%imp(1)%nd%A4)
				call tn1(2)%imp(1)%nd%A2%setName(tn1(2)%imp(1)%nd%A2%getRank(),'de1.s')
				call tn1(2)%imp(1)%nd%A4%setName(1,'A4.s')
                if(verify_leaf.or..not.leaf_ok(1)) then
				do i1=1,5
					call work%cluster(1)%setName(i1,name1(i1))
				enddo
                endif
				 
				!write(1,*) 'ok7'
				!call tn1(2)%imp(1)%nd%A4%write(1)
				!call flush(1)
				tn1(2)%imp(1)%nd%A4=absorb_bond_rank3(tn1(2)%imp(1)%nd%A4,tn1(2)%imp(1)%nd%BR,'r')
				call tn1(2)%imp(1)%nd%A4%setName('A4')
				!write(1,*) 'ok8'
				!call tn1(2)%imp(1)%nd%A4%write(1)
				!call flush(1)
				 
                if(verify_leaf.or..not.leaf_ok(1)) then
				do i1=1,5
					call work%cluster(1)%setName(i1,name1(i1))
				enddo
                endif

				    
                if(verify_leaf.or..not.leaf_ok(2)) then
				name2=work%cluster(2)%outName() 
				 
                call work%cluster(2)%setName('A1.r','de2.l')
				call work%cluster(2)%setName('A3.u','de2.d')
				call work%cluster(2)%setName('A1.s','de2.u')
				call work%cluster(2)%setName('A4.s','A1.d')
                call work%cluster(2)%setName('A3.s','A1.r')

				 
				d1=work%cluster(2)%dim('de2.u')*work%cluster(2)%dim('de2.l')*work%cluster(2)%dim('de2.d')
				d2=work%cluster(2)%dim('A1.r')*work%cluster(2)%dim('A1.d')
				d0=min(d1,d2,Dc)
				 
				call defect_svd(work%cluster(2),'A1','de2',d0,USV,work%packed(1))
                endif
                if(leaf_ok(2)) then
                    if(verify_leaf) call check_defect_leaf(USV,work%leaf(:,2))
                    USV=work%leaf(:,2)
                    d0=USV(2)%dim(1)
                endif
				 
				call tn1(2)%imp(2)%nd%B13%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(2)%nd%B13%eye()
				 
				do i1=1,d0
					
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(2)%nd%B13%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				call scale_svd_factors(USV,tn1(2)%imp(2)%nd%A1,tn1(2)%imp(2)%nd%A3)
				call tn1(2)%imp(2)%nd%A1%setName(tn1(2)%imp(2)%nd%A1%getRank(),'A1.s')
				call tn1(2)%imp(2)%nd%A3%setName(1,'de2.s')
				
				!write(1,*) 'ok9'
				!call tn1(2)%imp(2)%nd%A1%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A1=absorb_bond_rank3(tn1(2)%imp(2)%nd%A1,tn1(2)%imp(2)%nd%BR,'r')
				call tn1(2)%imp(2)%nd%A1%setName('A1') 
				!write(1,*) 'ok10'
				!call tn1(2)%imp(2)%nd%A1%write(1)
				!call flush(1)
				 
                if(verify_leaf.or..not.leaf_ok(2)) then
				do i1=1,5
					call work%cluster(2)%setName(i1,name2(i1))
                enddo
                endif
                 
				 
                if(n_imp>2) then
                     
 	                do i0=3,n_imp
    	                if(mod(tn1(2)%imp(i0)%pos(1),2)==0) then
        	                call svdA(tn1(2)%imp(i0)%nd)
            	        else
                	        call svdB(tn1(2)%imp(i0)%nd)
                    	endif
                    
                	enddo
                 
                endif
                 
                
                
                allocate(tn1(3)%imp(min(n1*n1/4,2*n_imp)))
                
                n_imp1=0
                 
                
                jj=j-1
                if(j==1) jj=n1
                 
                do i0=1,n_imp
                 
                    call inh_imp_pos(tn1(2)%imp(i0)%pos(1),tn1(2)%imp(i0)%pos(2),next,'e',n1)
                  
                    do j0=1,2
                         
                        if((.not. any(tn1(3)%imp%pos(1)==next(j0,1).and.tn1(3)%imp%pos(2)==next(j0,2))).and.&
                        & (.not. (next(j0,1)==i/2.and. next(j0,2)==jj/2))) then
                             
                            n_imp1=n_imp1+1
                        
                            tn1(3)%imp(n_imp1)%pos=next(j0,:) 
						 
                            i1=2*next(j0,1)-1
                            j1=next(j0,2)
									 
                            i2=i1-1  
                			if(i2==0) i2=n1
                             
						    j2=j1+1
                            if(j2>n1/2) j2=1
								
                			a1i=0
			    			a2i=0
                            a3i=0
            		    	a4i=0
							
						    do k=1,n_imp
                                if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                				    A11=tn1(2)%imp(k)%nd%A1
        							a1i=1
                                endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
    		    					A22=tn1(2)%imp(k)%nd%A2
									tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%imp(k)%nd%B24
                                    a2i=1
            					endif
    							if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                                    A33=tn1(2)%imp(k)%nd%A3
									tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%imp(k)%nd%B13
                                    a3i=1
                            	endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
            						A44=tn1(2)%imp(k)%nd%A4
    								a4i=1
                                endif
								 
								 
                        		if(k==n_imp) then
                					if(a1i==0) then
        								A11=tn1(2)%Tt(i2,j1)%A1
                                    endif
                                    if(a2i==0) then
                            			A22=tn1(2)%Tt(i1,j2)%A2
										tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%Tt(i1,j2)%B24
                    				endif
            						if(a3i==0) then
    									A33=tn1(2)%Tt(i1+1,j1)%A3
										tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%Tt(i1+1,j1)%B13
                                    endif
                            		if(a4i==0) then
                    					A44=tn1(2)%Tt(i1,j1)%A4
            						endif
                                endif
										 
                            enddo
                         
                			call contract4to1(A11,A22,A33,A44,tn1(3)%imp(n_imp1)%nd)
								
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.u','T'+next(j0,1)+'_'+next(j0,2)+'.r')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.l','T'+next(j0,1)+'_'+next(j0,2)+'.u')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.d','T'+next(j0,1)+'_'+next(j0,2)+'.l')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.r','T'+next(j0,1)+'_'+next(j0,2)+'.d')
						 
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BD,'T'+next(j0,1)+'_'+next(j0,2),'u')
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BR,'T'+next(j0,1)+'_'+next(j0,2),'l')
						 
        					tn1(3)%imp(n_imp1)%imp_stat=1
									 
                        endif
						  
                    enddo

                enddo
                
                tn1(3)%num_imp=n_imp1
                 

                nd1=contract_with_defect(tn1(3:2*l1-1),i/2,jj/2,l1-1,factors,work)
                
                
                i1=i-1
                j1=jj/2
									 
                i2=i1-1  
    			if(i2==0) i2=n1
                             
                j2=j1+1
                if(j2>n1/2) j2=1
								
                a1i=0
    	    	a4i=0
							
                do k=1,n_imp
                    if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                        A11=tn1(2)%imp(k)%nd%A1
            			a1i=1
                    endif

                    if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
        				A44=tn1(2)%imp(k)%nd%A4
                        a4i=1
                    endif
        					 
								 
                    if(k==n_imp) then
        				if(a1i==0) then
                            A11=tn1(2)%Tt(i2,j1)%A1
                        endif

                		if(a4i==0) then
                            A44=tn1(2)%Tt(i1,j1)%A4
                		endif
                    endif
										 
                enddo
                         
				BBRR=tn1(2)%imp(1)%nd%B24
				call set_bond_name(BBRR,'nabla','r')
				BBDD=tn1(2)%imp(2)%nd%B13
				call set_bond_name(BBDD,'nabla','d')
				 

                call grad4_prepare(w1,nd1%A,BBRR,BBDD)
                grad4_ok=.false.
#ifndef PBC_DISABLE_GRAD4_PANEL
                call try_grad4_pair(w2,w1,'nabla.l',A44,'A4.s','A4.u','nabla.u', &
                    A11,['A1.d','A1.s'],work%pullback,grad4_tile,grad4_ok)
#endif
                if(.not.grad4_ok) then
                    call defect_contract(work%cluster(1),w1,['nabla.l'],A44,['A4.s'],work%packed)
				 
				call work%cluster(1)%setName('A4.u','w1.u1')
				call work%cluster(1)%setName('nabla.u','w1.u2')

				call defect_contract(w2,work%cluster(1),['w1.u1','w1.u2'],A11,['A1.d','A1.s'],work%packed)
                endif
#ifdef PBC_CHECK_GRAD4
                if(grad4_ok) then
                    call grad4_reference(grad4_raw,w1,'nabla.l',A44,'A4.s','A4.u','nabla.u', &
                        A11,['A1.d','A1.s'],work%cluster(1),work%packed)
                    call grad4_compare(w2,grad4_raw,.true.)
                endif
#endif
				 
				call w2%setName('A4.r','w2.r1')
				call w2%setName('nabla.d','w2.d2')

				call defect_contract(work%cluster(1),w2,['w2.r1','w2.d2'],tn1(2)%imp(2)%nd%A3,['de2.u','de2.s'],work%packed)
				 
				call work%cluster(1)%setName('A1.r','w3.r1')
				call work%cluster(1)%setName('nabla.r','w3.r2')

				call defect_contract(grad4_raw,work%cluster(1),['w3.r1','w3.r2'],tn1(2)%imp(1)%nd%A2,['de1.l','de1.s'],work%packed)
				
				call grad4_raw%setName('de1.r','nabla.r') 
				call grad4_raw%setName('de2.l','nabla.l') 
				call grad4_raw%setName('de2.d','nabla.d') 
				call grad4_raw%setName('de1.u','nabla.u') 
                
                
				 
                !end of (mod(i,2)==0) .and. (mod(j,2)==1)
				 
            else                                               
				!The case (mod(i,2)==1) .and. mod(j,2)==0) 
				!write(1,*) 'ok23'
				!call flush(1)
    			i1=i-1
				if(i1==0) i1=n1
				j1=j+1
                if(j1>n1) j1=1

				
				 
							
				a1i=0
				a2i=0
				a3i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
						A22=tn1(1)%imp(k)%nd%A2
						a2i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j1) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(1)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
								 
				enddo
				 
				endif
							 

				if(a1i==0) then
					A11=tn1(1)%Tt(i1,j)%A1
				endif
				if(a2i==0) then
					A22=tn1(1)%Tt(i1,j1)%A2
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i,j1)%A3
					tn1(2)%imp(1)%nd%BR=tn1(1)%Tt(i,j1)%B13
				endif
				 
				call set_bond_name(tn1(2)%imp(1)%nd%BR,'BB','l')
								 
							 
                call defect_leaf_try(A22,A11,A33,['A2.l','A1.r','A2.d','A3.u'], &
                    ['A2.s','A1.s','A1.d','A3.s','A3.l'],[character(5) :: 'A3.u','A3.l','de1.u','de1.d','de1.r'], &
                    [2,1,3],.false.,Dc,work%leaf(:,1),leaf_ok(1))
#ifdef PBC_LEAF_STATS
                leaf_calls(7)=leaf_calls(7)+1
                if(leaf_ok(1)) leaf_hits(7)=leaf_hits(7)+1
#endif
                if(verify_leaf.or..not.leaf_ok(1)) then
				w1=contract(A11,['A1.r'],A22,['A2.l'])
                endif
				tn1(2)%imp(1)%pos=next(1,:)
                if(verify_leaf.or..not.leaf_ok(1)) then
				call defect_contract(work%cluster(1),w1,['A2.d'],A33,['A3.u'],work%packed)
                endif
				tn1(2)%imp(1)%imp_stat=2
				
				i2=i+1
				if(i2>n1) i2=1
				j2=j-1
				if(j2<1) j2=n1
				 
				a1i=0
				a3i=0
				a4i=0
						 
				if(lth>0) then
					 
				do k=1,lth
					if(tn1(1)%imp(k)%pos(1)==i.and.tn1(1)%imp(k)%pos(2)==j2) then
						A11=tn1(1)%imp(k)%nd%A1
						a1i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j) then
						A33=tn1(1)%imp(k)%nd%A3
						tn1(2)%imp(2)%nd%BR=tn1(1)%imp(k)%nd%B13
						a3i=1
					endif
					if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
						A44=tn1(1)%imp(k)%nd%A4
						tn1(2)%imp(2)%nd%BD=tn1(1)%imp(k)%nd%B24
						a4i=1
					endif
								 
				enddo
				 
				endif
							 
		
				if(a1i==0) then
					A11=tn1(1)%Tt(i,j2)%A1
				endif
				if(a3i==0) then
					A33=tn1(1)%Tt(i2,j)%A3
					tn1(2)%imp(2)%nd%BR=tn1(1)%Tt(i2,j)%B13
				endif
				if(a4i==0) then
					A44=tn1(1)%Tt(i2,j2)%A4
					tn1(2)%imp(2)%nd%BD=tn1(1)%Tt(i2,j2)%B24
				endif

				call set_bond_name(tn1(2)%imp(2)%nd%BD,'BB','u')
				call set_bond_name(tn1(2)%imp(2)%nd%BR,'BB','l')
								 
				 
                call defect_leaf_try(A44,A11,A33,['A4.u','A1.d','A4.r','A3.l'], &
                    ['A4.s','A1.s','A1.r','A3.s','A3.u'],[character(5) :: 'A2.d','A2.l','de2.l','de2.r','de2.d'], &
                    [1,3,2],.true.,Dc,work%leaf(:,2),leaf_ok(2))
#ifdef PBC_LEAF_STATS
                leaf_calls(8)=leaf_calls(8)+1
                if(leaf_ok(2)) leaf_hits(8)=leaf_hits(8)+1
#endif
                if(verify_leaf.or..not.leaf_ok(2)) then
				w1=contract(A44,['A4.r'],A33,['A3.l'])
                endif
				tn1(2)%imp(2)%pos=next(2,:)
                if(verify_leaf.or..not.leaf_ok(2)) then
				call defect_contract(work%cluster(2),w1,['A4.u'],A11,['A1.d'],work%packed)
                endif
				tn1(2)%imp(2)%imp_stat=2
				
                n_imp=2
                 
				if(lth>0) then
					
					  
                    do i0=1,lth
						 
						if(tn1(1)%imp(i0)%imp_stat==1) then
				 
							call inh_imp_pos(tn1(1)%imp(i0)%pos(1),tn1(1)%imp(i0)%pos(2),next,'o',n1)
				 
                            
							do j0=1,2
					 
								if(.not. any(tn1(2)%imp%pos(1)==next(j0,1).and.tn1(2)%imp%pos(2)==next(j0,2))) then
									n_imp=n_imp+1
						 
									!if(n_imp>lth+4) then
									!	stop 'error at inh_imp: seg fault'
									!endif
							 
									tn1(2)%imp(n_imp)%pos=next(j0,:) 
						 
							 
									i1=next(j0,1)
									if(mod(i1,2)==0) then
										j1=2*next(j0,2)
									else
										j1=2*next(j0,2)-1
									endif
									 
									i2=i1+1
									if(i2>n1) i2=1
									j2=j1+1
									if(j2>n1) j2=1
								
									a1i=0
									a2i=0
									a3i=0
									a4i=0
							
									do k=1,lth
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j1) then
											A11=tn1(1)%imp(k)%nd%A1
											a1i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i1.and.tn1(1)%imp(k)%pos(2)==j2) then
											A22=tn1(1)%imp(k)%nd%A2
											a2i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j2) then
											A33=tn1(1)%imp(k)%nd%A3
											tn1(2)%imp(n_imp)%nd%BR=tn1(1)%imp(k)%nd%B13
											a3i=1
										endif
										if(tn1(1)%imp(k)%pos(1)==i2.and.tn1(1)%imp(k)%pos(2)==j1) then
											A44=tn1(1)%imp(k)%nd%A4
											tn1(2)%imp(n_imp)%nd%BD=tn1(1)%imp(k)%nd%B24
											a4i=1
										endif
								 
								 
										if(k==lth) then
											if(a1i==0) then
												A11=tn1(1)%Tt(i1,j1)%A1
											endif
											if(a2i==0) then
												A22=tn1(1)%Tt(i1,j2)%A2
											endif
											if(a3i==0) then
												A33=tn1(1)%Tt(i2,j2)%A3
												tn1(2)%imp(n_imp)%nd%BR=tn1(1)%Tt(i2,j2)%B13
											endif
											if(a4i==0) then
												A44=tn1(1)%Tt(i2,j1)%A4
												tn1(2)%imp(n_imp)%nd%BD=tn1(1)%Tt(i2,j1)%B24
											endif
										endif
										 
										 
									enddo
							 
									call contract4to1(A11,A22,A33,A44,tn1(2)%imp(n_imp)%nd)
									 
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BD,'BB','u')
									call set_bond_name(tn1(2)%imp(n_imp)%nd%BR,'BB','l')
								 
						 
									tn1(2)%imp(n_imp)%imp_stat=1
									 
								endif
						  
							enddo
							  
                        endif
                    enddo
                endif
                 
                tn1(2)%num_imp=n_imp
                    
				    
				    
                if(verify_leaf.or..not.leaf_ok(1)) then
				name1=work%cluster(1)%outName() 
				 
				call work%cluster(1)%setName('A3.l','de1.r')
				call work%cluster(1)%setName('A1.d','de1.u')
				call work%cluster(1)%setName('A3.s','de1.d')
				call work%cluster(1)%setName('A1.s','A3.l')
				call work%cluster(1)%setName('A2.s','A3.u')
				 
				d1=work%cluster(1)%dim('de1.r')*work%cluster(1)%dim('de1.d')*work%cluster(1)%dim('de1.u')
				d2=work%cluster(1)%dim('A3.u')*work%cluster(1)%dim('A3.l')
				d0=min(d1,d2,Dc)
				 
				call defect_svd(work%cluster(1),'de1','A3',d0,USV,work%packed(1))
                endif
                if(leaf_ok(1)) then
                    if(verify_leaf) call check_defect_leaf(USV,work%leaf(:,1))
                    USV=work%leaf(:,1)
                    d0=USV(2)%dim(1)
                endif
				 
				call tn1(2)%imp(1)%nd%B13%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(1)%nd%B13%eye()
				do i1=1,d0
					 
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(1)%nd%B13%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				call scale_svd_factors(USV,tn1(2)%imp(1)%nd%A1,tn1(2)%imp(1)%nd%A3)
				call tn1(2)%imp(1)%nd%A1%setName(tn1(2)%imp(1)%nd%A1%getRank(),'de1.s')
				call tn1(2)%imp(1)%nd%A3%setName(1,'A3.s')
				
				!write(1,*) 'ok17'
				!call tn1(2)%imp(1)%nd%A1%write(1)
				!call flush(1)
				tn1(2)%imp(1)%nd%A1=contract(tn1(2)%imp(1)%nd%A1,'de1.d',tn1(2)%imp(1)%nd%BR,tn1(2)%imp(1)%nd%BR%getName('r'))
				call tn1(2)%imp(1)%nd%A1%setName(tn1(2)%imp(1)%nd%BR%getName('l'),'de1.d')
				!write(1,*) 'ok18'
				!call tn1(2)%imp(1)%nd%A1%write(1)
				!call flush(1)
				 
                if(verify_leaf.or..not.leaf_ok(1)) then
				do i1=1,5
					call work%cluster(1)%setName(i1,name1(i1))
				enddo
                endif
				    
				 
				 
                if(verify_leaf.or..not.leaf_ok(2)) then
				name2=work%cluster(2)%outName() 
				 
                call work%cluster(2)%setName('A3.s','de2.r')
                call work%cluster(2)%setName('A1.r','de2.l')
				call work%cluster(2)%setName('A3.u','de2.d')
				call work%cluster(2)%setName('A1.s','A2.l')
				call work%cluster(2)%setName('A4.s','A2.d')

				 
				d1=work%cluster(2)%dim('de2.l')*work%cluster(2)%dim('de2.r')*work%cluster(2)%dim('de2.d')
				d2=work%cluster(2)%dim('A2.l')*work%cluster(2)%dim('A2.d')
				d0=min(d1,d2,Dc)
				 
				call defect_svd(work%cluster(2),'A2','de2',d0,USV,work%packed(1))
                endif
                if(leaf_ok(2)) then
                    if(verify_leaf) call check_defect_leaf(USV,work%leaf(:,2))
                    USV=work%leaf(:,2)
                    d0=USV(2)%dim(1)
                endif
				 
				call tn1(2)%imp(2)%nd%B24%allocate([d0,d0],'real(kind=8)')
				call tn1(2)%imp(2)%nd%B24%eye()
				 
				do i1=1,d0
					
					temp=(USV(2)%di([i1]))**bond_index
					call tn1(2)%imp(2)%nd%B24%setValue([i1,i1],temp)
			  
					temp=(USV(2)%di([i1]))**((1.0d0-bond_index)/2.0d0)
            		call USV(2)%setValue([i1],temp)
				enddo
				call scale_svd_factors(USV,tn1(2)%imp(2)%nd%A2,tn1(2)%imp(2)%nd%A4)
				call tn1(2)%imp(2)%nd%A2%setName(tn1(2)%imp(2)%nd%A2%getRank(),'A2.s')
				call tn1(2)%imp(2)%nd%A4%setName(1,'de2.s')
				
                
				tn1(2)%imp(2)%nd%A4=contract(tn1(2)%imp(2)%nd%A4,'de2.r',tn1(2)%imp(2)%nd%BR,tn1(2)%imp(2)%nd%BR%getName('l'))
				call tn1(2)%imp(2)%nd%A4%setName('de2')
				 
				!write(1,*) 'ok11'
				!call tn1(2)%imp(2)%nd%A2%write(1)
				!call flush(1)
				tn1(2)%imp(2)%nd%A2=absorb_bond_rank3(tn1(2)%imp(2)%nd%A2,tn1(2)%imp(2)%nd%BD,'d')
				call tn1(2)%imp(2)%nd%A2%setName('A2')

				!write(1,*) 'ok12'
				!call tn1(2)%imp(2)%nd%A2%write(1)
				!call flush(1)
				 
                if(verify_leaf.or..not.leaf_ok(2)) then
				do i1=1,5 
					call work%cluster(2)%setName(i1,name2(i1))
                enddo
                endif
				 
				 
				 
                if(n_imp>2) then
                     
                	do i0=3,n_imp
	                    if(mod(tn1(2)%imp(i0)%pos(1),2)==0) then
	                        call svdA(tn1(2)%imp(i0)%nd)
    	                else
        	                call svdB(tn1(2)%imp(i0)%nd)
            	        endif
                    
                	enddo
                 
                endif
                 
                
                
                allocate(tn1(3)%imp(min(n1*n1/4,2*n_imp)))
                
                n_imp1=0
                 
                
                do i0=1,n_imp
                 
                    call inh_imp_pos(tn1(2)%imp(i0)%pos(1),tn1(2)%imp(i0)%pos(2),next,'e',n1)
                  
                    do j0=1,2
                         
                        if((.not. any(tn1(3)%imp%pos(1)==next(j0,1).and.tn1(3)%imp%pos(2)==next(j0,2))).and.&
                        & (.not. (next(j0,1)==(i+1)/2.and. next(j0,2)==j/2))) then
                             
                            n_imp1=n_imp1+1
                        
                            tn1(3)%imp(n_imp1)%pos=next(j0,:) 
						 
                            i1=2*next(j0,1)-1
                            j1=next(j0,2)
									 
                            i2=i1-1  
							if(i2==0) i2=n1
                             
						    j2=j1+1
                            if(j2>n1/2) j2=1
								
                			a1i=0
			    			a2i=0
                            a3i=0
            		    	a4i=0
							
						    do k=1,n_imp
                                if(tn1(2)%imp(k)%pos(1)==i2.and.tn1(2)%imp(k)%pos(2)==j1) then
                				    A11=tn1(2)%imp(k)%nd%A1
        							a1i=1
                                endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
    		    					A22=tn1(2)%imp(k)%nd%A2
									tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%imp(k)%nd%B24
                                    a2i=1
            					endif
    							if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                                    A33=tn1(2)%imp(k)%nd%A3
									tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%imp(k)%nd%B13
                                    a3i=1
                            	endif
                    			if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j1) then
            						A44=tn1(2)%imp(k)%nd%A4
    								a4i=1
                                endif
								 
								 
                        		if(k==n_imp) then
                					if(a1i==0) then
        								A11=tn1(2)%Tt(i2,j1)%A1
                                    endif
                                    if(a2i==0) then
                            			A22=tn1(2)%Tt(i1,j2)%A2
										tn1(3)%imp(n_imp1)%nd%BR=tn1(2)%Tt(i1,j2)%B24
                    				endif
            						if(a3i==0) then
    									A33=tn1(2)%Tt(i1+1,j1)%A3
										tn1(3)%imp(n_imp1)%nd%BD=tn1(2)%Tt(i1+1,j1)%B13
                                    endif
                            		if(a4i==0) then
                    					A44=tn1(2)%Tt(i1,j1)%A4
            						endif
                                endif
										 
                            enddo
                         
                			call contract4to1(A11,A22,A33,A44,tn1(3)%imp(n_imp1)%nd)
								
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.u','T'+next(j0,1)+'_'+next(j0,2)+'.r')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.l','T'+next(j0,1)+'_'+next(j0,2)+'.u')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.d','T'+next(j0,1)+'_'+next(j0,2)+'.l')
                            call tn1(3)%imp(n_imp1)%nd%A%setName('A.r','T'+next(j0,1)+'_'+next(j0,2)+'.d') 
							 
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BD,'T'+next(j0,1)+'_'+next(j0,2),'u')
							call set_bond_name(tn1(3)%imp(n_imp1)%nd%BR,'T'+next(j0,1)+'_'+next(j0,2),'l')
							 
						 
						 
        					tn1(3)%imp(n_imp1)%imp_stat=1
									 
                        endif
						  
                    enddo

                enddo
                
                tn1(3)%num_imp=n_imp1
                 
                
                nd1=contract_with_defect(tn1(3:2*l1-1),(i+1)/2,j/2,l1-1,factors,work)
                
                i1=i
                j1=j/2
									 
                i2=i1-1  
    			if(i2==0) i2=n1
                             
                j2=j1+1
                if(j2>n1/2) j2=1
								
                a2i=0
                a3i=0

							
                do k=1,n_imp

                    if(tn1(2)%imp(k)%pos(1)==i1.and.tn1(2)%imp(k)%pos(2)==j2) then
        				A22=tn1(2)%imp(k)%nd%A2
						BBRR=tn1(2)%imp(k)%nd%B24
                        a2i=1
            		endif
					if(tn1(2)%imp(k)%pos(1)==i1+1.and.tn1(2)%imp(k)%pos(2)==j1) then
                        A33=tn1(2)%imp(k)%nd%A3
						BBDD=tn1(2)%imp(k)%nd%B13
                        a3i=1
                	endif

								 
                    if(k==n_imp) then

                        if(a2i==0) then
                			A22=tn1(2)%Tt(i1,j2)%A2
							BBRR=tn1(2)%Tt(i1,j2)%B24
                        endif
                        if(a3i==0) then
            				A33=tn1(2)%Tt(i1+1,j1)%A3
							BBDD=tn1(2)%Tt(i1+1,j1)%B13
                        endif

                    endif
										 
                enddo
				 
				call set_bond_name(BBRR,'nabla','r')
				call set_bond_name(BBDD,'nabla','d')


                call grad4_prepare(w1,nd1%A,BBRR,BBDD)
                grad4_ok=.false.
#ifndef PBC_DISABLE_GRAD4_PANEL
                call try_grad4_pair(w2,w1,'nabla.r',A22,'A2.s','A2.d','nabla.d', &
                    A33,['A3.u','A3.s'],work%pullback,grad4_tile,grad4_ok)
#endif
                if(.not.grad4_ok) then
                    call defect_contract(work%cluster(1),w1,['nabla.r'],A22,['A2.s'],work%packed)
				 
				call work%cluster(1)%setName('A2.d','w1.d1')
				call work%cluster(1)%setName('nabla.d','w1.d2')

				call defect_contract(w2,work%cluster(1),['w1.d1','w1.d2'],A33,['A3.u','A3.s'],work%packed)
                endif
#ifdef PBC_CHECK_GRAD4
                if(grad4_ok) then
                    call grad4_reference(grad4_raw,w1,'nabla.r',A22,'A2.s','A2.d','nabla.d', &
                        A33,['A3.u','A3.s'],work%cluster(1),work%packed)
                    call grad4_compare(w2,grad4_raw,.true.)
                endif
#endif
				 
				call w2%setName('A3.l','w2.l1')
				call w2%setName('nabla.l','w2.l2')

				call defect_contract(work%cluster(1),w2,['w2.l1','w2.l2'],tn1(2)%imp(2)%nd%A4,['de2.r','de2.s'],work%packed)
				 
				call work%cluster(1)%setName('A2.l','w3.l1')
				call work%cluster(1)%setName('nabla.u','w3.u2')

				call defect_contract(grad4_raw,work%cluster(1),['w3.l1','w3.u2'],tn1(2)%imp(1)%nd%A1,['de1.d','de1.s'],work%packed)
				
				call grad4_raw%setName('de1.r','nabla.r') 
				call grad4_raw%setName('de2.l','nabla.l') 
				call grad4_raw%setName('de2.d','nabla.d') 
				call grad4_raw%setName('de1.u','nabla.u') 
                
                

            endif
            
			call grad4_finish(nabla%A,grad4_raw) 
			 
            do i1=2,2*l1-1
                if(allocated(tn1(i1)%imp)) then
                    deallocate(tn1(i1)%imp)
                endif
                ! Removed-site environments are temporary; later contractions
                ! must not follow impurity metadata after its storage is freed.
                tn1(i1)%num_imp=0
            enddo
            

		endif
		 

	end function
	  

	 
	subroutine move_tn(tn1,tn2,i,j)
	!move a tensor or a defect at given position to (2,2) and do the same to others
		type(tn) :: tn1,tn2
		integer :: n1,n2
		integer,intent(in) :: i,j
		integer :: i1,j1,i2,j2,i3,j3
		 
		if(tn1%tn_stat==0) then
			stop 'error at move!'
		endif
		 
		n1=size(tn1%Tt,1)
		n2=size(tn1%Tt,2)
		if(.not. (n1==n2)) then
			stop 'error in size(tn1%Tt) at move'
		endif
		 
		if(allocated(tn2%Tt)) then
			deallocate(tn2%Tt)
		endif
		 
		allocate(tn2%Tt(n1,n1))
		
		do i1=1,n1
			do j1=1,n1
				 
				i3=i+i1-2 
				if(i3>n1) i3=mod(i3,n1)
				if(i3==0) i3=n1
				 
				j3=j+j1-2 
				if(j3>n1) j3=mod(j3,n1)
				if(j3==0) j3=n1
				
				
				if(.not.((i1==2).and.(j1==2))) then
					tn2%Tt(i1,j1)=tn1%Tt(i3,j3)
					 
					call tn2%Tt(i1,j1)%A%setName(tn1%Tt(i3,j3)%A%getName('r'),'T'+i1+'_'+j1+'.r')
					call tn2%Tt(i1,j1)%A%setName(tn1%Tt(i3,j3)%A%getName('u'),'T'+i1+'_'+j1+'.u')
					call tn2%Tt(i1,j1)%A%setName(tn1%Tt(i3,j3)%A%getName('l'),'T'+i1+'_'+j1+'.l')
					call tn2%Tt(i1,j1)%A%setName(tn1%Tt(i3,j3)%A%getName('d'),'T'+i1+'_'+j1+'.d')
				endif
			enddo
		enddo
		tn2%tn_stat=1
	end subroutine
	 
	!end gradient part
	 
	 
	 
	 




end module
