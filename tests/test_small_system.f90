program test_small_system
    use, intrinsic :: iso_fortran_env, only: output_unit
    use Tensor_type, only: assignment(=)
    use mpi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use datas, only: n,D,Dc,base,spinconfig,Tin,j222
    use init, only: spin_init_tensor, spin_flip_pair, spin_destory
    use core, only: get_spin_weight
    use energy_compute, only: Heis_energy, Heis_energy_bound
    use grad_op_mc, only: get_gradient
    use stochastic_reconf, only: store_sr_sample, apply_sr_update
    use sr_solver, only: sr_context, sr_allocate, SR_SUCCESS
    use small_system_support
    implicit none
    type(spinconfig) :: spin,flipped,fresh,plus,minus,bond_workspace
    type(sr_context) :: ctx
    integer :: ierr,rank,failures,total_failures,kind,i,j,ch,a(n,n),p,il,ir,iu,id,mask,nstates
    integer :: status,b,s,k
    real(8),allocatable :: original(:),direction(:),updated(:)
    real(8) :: reference,err,max_amplitude,max_flip,max_energy,max_gradient,old,h,fd,analytic,gauge_dot
    real(8) :: exact_energy,norm,known_energy,numerator,denominator,saved_j2,enumeration_reference_error
    logical :: exact
    character(1),parameter :: channels(4)=['x','y','w','z']
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    failures=0
    if((n/=2.and.n/=4).or.(D/=1.and.D/=2).or.base/=2) then
        if(rank==0) write(*,*) 'FAIL test supports n=2/4,D=1/2,base=2 only'
        call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    exact=exact_contraction_available()
    call initialize_fixture()
    max_amplitude=0d0
    max_flip=0d0
    max_energy=0d0
    do kind=1,3
        call make_test_spin(spin,kind)
        call spin_array(spin,a)
        reference=direct_amplitude(a)
        err=abs(spin%spin_weight-reference)/max(1d0,abs(reference))
        max_amplitude=max(max_amplitude,err)
        if(exact) call require(err<2d-8,'Tensor amplitude vs independent transfer contraction')
        call require(ieee_is_finite(spin%spin_weight),'finite Tensor amplitude')
        do i=1,n
            do j=1,n
                do ch=1,4
                    call Heis_energy_bound(spin,i,j,channels(ch),old)
                    call Heis_energy_bound(spin,i,j,channels(ch),reference,bond_workspace)
                    call require(abs(reference-old)<1d-12*max(1d0,abs(old)), &
                        'shared workspace vs independent bond proposal')
                enddo
            enddo
        enddo
        call spin_destory(bond_workspace)
        do ch=1,4
            ! Boundary origin exercises wrapping and duplicate n=2 bonds.
            call spin_flip_pair(spin,flipped,n,n,channels(ch))
            fresh%s=flipped%s
            fresh%spin_stat=1
            call spin_init_tensor(fresh)
            call get_spin_weight(fresh)
            err=abs(flipped%spin_weight-fresh%spin_weight)/max(1d0,abs(fresh%spin_weight))
            max_flip=max(max_flip,err)
            if(exact) call require(err<2d-8,'cached pair flip vs complete recomputation')
            call require(ieee_is_finite(flipped%spin_weight),'finite pair flip amplitude')
            call require(ieee_is_finite(fresh%spin_weight),'finite complete recomputation amplitude')
            call spin_destory(flipped)
            call spin_destory(fresh)
        enddo
        call Heis_energy(spin)
        call require(ieee_is_finite(spin%spin_energy),'finite production local energy')
        old=spin%spin_energy
        call Heis_energy(spin,cache_rows=1)
        call require(spin%spin_energy==old,'row-limited energy cache preserves every bond sum')
        reference=independent_local_energy(a)
        err=abs(spin%spin_energy-reference)
        max_energy=max(max_energy,err)
        if(exact) call require(err<2d-8,'local energy vs independent directional Hamiltonian')
        if(kind==3) call require(abs(spin%spin_energy-(0.5d0+0.5d0*j222))<1d-12, &
            'all-up energy is (1+J222)/2 per site')
        call spin_destory(spin)
    enddo
    saved_j2=j222
    call check_j2_branch(0d0)
    call check_j2_branch(-0.3d0)
    j222=saved_j2
    ! Exercise the real sampling/update adapters against the independently
    ! indexed Tensor elements, including both physical slices at every site.
    call sr_allocate(ctx,D**4,n*n,1,MPI_COMM_WORLD,status)
    call require(status==SR_SUCCESS,'allocate compact adapter context')
    call make_test_spin(spin,1)
    call Heis_energy(spin)
    old=spin%spin_weight
    call get_gradient(spin)
    ! Even an approximate environment derivative must leave the sampled state's
    ! already computed contraction unchanged, including all impurity metadata.
    call get_spin_weight(spin)
    call require(abs(spin%spin_weight-old)<2d-8*max(1d0,abs(old)), &
        'gradient preserves same-state cached amplitude at every truncation')
    ! The retained chain cache must also support the next proposal after a
    ! gradient measurement, as required by the production SR sampling loop.
    do ch=1,4
        call spin_flip_pair(spin,flipped,n,n,channels(ch))
        fresh%s=flipped%s
        fresh%spin_stat=1
        call spin_init_tensor(fresh)
        call get_spin_weight(fresh)
        call require(ieee_is_finite(flipped%spin_weight),'finite proposal after gradient extraction')
        if(exact) call require(abs(flipped%spin_weight-fresh%spin_weight)<2d-8*max(1d0,abs(fresh%spin_weight)), &
            'retained chain proposal after gradient vs fresh contraction')
        call spin_destory(flipped)
        call spin_destory(fresh)
    enddo
    call store_sr_sample(ctx,1,spin,status)
    call require(status==SR_SUCCESS,'store real Tensor sample in compact adapter')
    call require(abs(ctx%energy(1)-spin%spin_energy)<1d-14,'adapter preserves per-site energy')
    do j=1,n
        do i=1,n
            s=site_index(i,j)
            p=1
            if(spin%s%ii([i,j])==-1) p=2
            call require(ctx%state(s,1)==p,'adapter physical-index mapping')
            gauge_dot=0d0
            do id=1,D
                do iu=1,D
                    do ir=1,D
                        do il=1,D
                            b=block_index(il,ir,iu,id)
                            reference=spin%weight_gradient%Tt(i,j)%A%di([il,ir,iu,id])/spin%spin_weight
                            call require(abs(ctx%jac(b,1,s)-reference)<1d-13*max(1d0,abs(reference)), &
                                'adapter compact parameter ordering')
                            gauge_dot=gauge_dot+ctx%jac(b,1,s)*Tin(i,j)%di([p,il,ir,iu,id])
                        enddo
                    enddo
                enddo
            enddo
            if(n==2.or.D==1) call require(abs(gauge_dot-1d0)<2d-8, &
                'exact per-site tensor scaling has unit logarithmic derivative')
        enddo
    enddo
    call spin_destory(spin)
    allocate(original(2*n*n*D**4),direction(2*n*n*D**4),updated(2*n*n*D**4))
    call tensor_to_vector(original)
    do k=1,size(direction)
        direction(k)=0.01d0*sin(dble(k))
    enddo
    call apply_sr_update(direction,0.03d0,status)
    call require(status==SR_SUCCESS,'apply real Tensor SR update')
    call tensor_to_vector(updated)
    call require(maxval(abs(updated-(original-0.03d0*direction)))<1d-14,'SR update full physical-parameter ordering')
    call vector_to_tensor(original)
    deallocate(original,direction,updated)
    max_gradient=0d0
    ! No SVD/environment approximation enters n=2; D=1 is exact at all sizes.
    ! The n=4,D=2 derivative is intentionally not asserted against finite differences.
    if(n==2.or.D==1) then
        call make_test_spin(spin,1)
        call spin_array(spin,a)
        call get_gradient(spin)
        ! The gradient operation must leave a valid cached network. This catches
        ! stale impurity counts rather than rebuilding the state in the test.
        call get_spin_weight(spin)
        call require(abs(spin%spin_weight-direct_amplitude(a))<2d-8*max(1d0,abs(spin%spin_weight)), &
            'gradient leaves valid contraction caches')
        call store_sr_sample(ctx,1,spin,status)
        call require(status==SR_SUCCESS,'store finite-difference reference sample')
        do j=1,n
            do i=1,n
                p=1
                if(a(i,j)==-1) p=2
                do id=1,D
                    do iu=1,D
                        do ir=1,D
                            do il=1,D
                                old=Tin(i,j)%di([p,il,ir,iu,id])
                                h=1d-5*max(1d0,abs(old))
                                call Tin(i,j)%setValue([p,il,ir,iu,id],old+h)
                                plus%s=spin%s
                                plus%spin_stat=1
                                call spin_init_tensor(plus)
                                call get_spin_weight(plus)
                                call Tin(i,j)%setValue([p,il,ir,iu,id],old-h)
                                minus%s=spin%s
                                minus%spin_stat=1
                                call spin_init_tensor(minus)
                                call get_spin_weight(minus)
                                call Tin(i,j)%setValue([p,il,ir,iu,id],old)
                                fd=(plus%spin_weight-minus%spin_weight)/(2d0*h)
                                analytic=spin%weight_gradient%Tt(i,j)%A%di([il,ir,iu,id])
                                err=abs(fd-analytic)/max(1d0,abs(fd),abs(analytic))
                                max_gradient=max(max_gradient,err)
                                call require(err<2d-6,'get_gradient vs central finite difference without truncation')
                                err=abs(ctx%jac(block_index(il,ir,iu,id),1,site_index(i,j))-fd/spin%spin_weight) &
                                    /max(1d0,abs(fd/spin%spin_weight))
                                call require(err<2d-6,'production compact adapter vs finite-difference log derivative')
                                call spin_destory(plus)
                                call spin_destory(minus)
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
        call spin_destory(spin)
    endif
    if(n==4.and.D==2) then
        call diagnose_environment_gradient()
        call exact_sz0_energy(exact_energy,norm,nstates,enumeration_reference_error)
        call require(nstates==12870,'generic n4D2 exact enumeration contains 12870 states')
        call require(ieee_is_finite(exact_energy).and.ieee_is_finite(norm).and.norm>0d0, &
            'finite generic n4D2 exact energy and positive norm')
        call require(enumeration_reference_error<2d-10,'generic cached enumeration vs uncached amplitude reference')
        if(rank==0) write(*,'(A,ES22.14,A,ES15.7)') 'fixture_exact_energy_per_site=',exact_energy, &
            ' cached_reference_error=',enumeration_reference_error
    endif
    ! All six n=2 Sz=0 states independently validate the weighted energy.
    if(n==2) then
        numerator=0d0
        denominator=0d0
        do mask=0,2**(n*n)-1
            if(popcnt(mask)/=n*n/2) cycle
            call configuration_from_mask(mask,a)
            spin%s=a
            spin%spin_stat=1
            call spin_init_tensor(spin)
            call get_spin_weight(spin)
            call Heis_energy(spin)
            numerator=numerator+spin%spin_weight**2*spin%spin_energy
            denominator=denominator+spin%spin_weight**2
            call spin_destory(spin)
        enddo
        call exact_sz0_energy(exact_energy,norm,nstates)
        call require(nstates==6,'complete n=2 Sz=0 enumeration contains six states')
        call require(abs(exact_energy-numerator/denominator)<2d-10,'weighted production energy vs exact enumeration')
    endif
    ! Uniform Marshall amplitudes have an analytic projected-state energy:
    ! nearest-neighbour <Si.Sj>=-(N+1)/(4*(N-1)); same-sublattice = 1/4.
    if(n==2.or.n==4) then
        call initialize_fixture(.true.)
        call exact_sz0_energy(exact_energy,norm,nstates,enumeration_reference_error)
        call require(enumeration_reference_error<2d-10,'cached exact enumeration vs uncached amplitude reference')
        known_energy=-dble(n*n+1)/(2d0*(n*n-1))+j222/2d0
        call require(abs(exact_energy-known_energy)<2d-11,'complete enumeration vs analytic Marshall-state energy')
        if(n==4) call require(nstates==12870,'complete n=4 Sz=0 enumeration contains 12870 states')
        if(rank==0) write(*,'(A,I0,A,ES22.14)') 'exact_sz0_states=',nstates,' known_energy_per_site=',exact_energy
    endif
    call MPI_Allreduce(failures,total_failures,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    if(rank==0) then
        write(*,'(A,I0,A,I0,A,I0,A,L1)') 'small_system n=',n,' D=',D,' Dc=',Dc,' exact_contraction=',exact
        write(*,'(A,4ES15.6)') 'max_errors amplitude,flip,energy,gradient=', &
            max_amplitude,max_flip,max_energy,max_gradient
        if(n==4.and.D==2) write(*,'(A,L1,A)') 'gradient_fd_probe_accuracy_gate=',exact, &
            ' (12 tested active parameters; truncated cases remain diagnostic)'
        write(*,'(A,I0)') 'small_system_failures=',total_failures
    endif
    if(total_failures/=0) call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    call MPI_Finalize(ierr)
contains
    subroutine require(ok,label)
        logical,intent(in) :: ok
        character(*),intent(in) :: label
        if(.not.ok) then
            failures=failures+1
            write(*,'(A,I0,2A)') 'FAIL rank=',rank,' ',label
            flush(output_unit)
        endif
    end subroutine
    subroutine spin_array(s,a)
        type(spinconfig),intent(in) :: s
        integer,intent(out) :: a(n,n)
        integer :: i,j
        do j=1,n
            do i=1,n
                a(i,j)=s%s%ii([i,j])
            enddo
        enddo
    end subroutine
    subroutine check_j2_branch(coupling)
        real(8),intent(in) :: coupling
        type(spinconfig) :: trial
        integer :: kind,i,j,bits(n,n)
        real(8) :: reference
        j222=coupling
        if(rank==0) then
            write(*,'(A,F6.2)') 'checking_J222=',coupling
            flush(output_unit)
        endif
        do kind=1,3
            call make_test_spin(trial,kind)
            call Heis_energy(trial)
            call require(ieee_is_finite(trial%spin_energy),'finite local energy for zero/negative J222')
            call spin_array(trial,bits)
            reference=independent_local_energy(bits)
            if(exact) call require(abs(trial%spin_energy-reference)<2d-8, &
                'zero/negative J222 energy vs independent directional Hamiltonian')
            do j=1,n
                do i=1,n
                    call require(ieee_is_finite(trial%spin_eg(i,j)%egx),'finite x bond for zero/negative J222')
                    call require(ieee_is_finite(trial%spin_eg(i,j)%egy),'finite y bond for zero/negative J222')
                    call require(ieee_is_finite(trial%spin_eg(i,j)%egz),'finite z bond for zero/negative J222')
                    call require(ieee_is_finite(trial%spin_eg(i,j)%egw),'finite w bond for zero/negative J222')
                    if(coupling==0d0) then
                        call require(trial%spin_eg(i,j)%egz==0d0,'zero J222 has zero z bond energy')
                        call require(trial%spin_eg(i,j)%egw==0d0,'zero J222 has zero w bond energy')
                    endif
                    if(kind==3) then
                        call require(abs(trial%spin_eg(i,j)%egz-coupling/4d0)<1d-14, &
                            'all-up z bond energy retains signed J222')
                        call require(abs(trial%spin_eg(i,j)%egw-coupling/4d0)<1d-14, &
                            'all-up w bond energy retains signed J222')
                    endif
                enddo
            enddo
            if(kind==3) call require(abs(trial%spin_energy-(0.5d0+coupling/2d0))<1d-12, &
                'all-up local energy retains signed J222')
            call spin_destory(trial)
        enddo
    end subroutine
    subroutine diagnose_environment_gradient()
        type(spinconfig) :: trial
        integer :: bits(n,n),i,j,p,il,ir,iu,id,site,block,probe,remainder
        real(8) :: exact_weight,original,h,wplus,wminus,fd,analytic,error,log_error,max_log_error
        real(8) :: dot,max_homogeneity_error
        call make_test_spin(trial,1)
        call spin_array(trial,bits)
        call get_gradient(trial)
        exact_weight=direct_amplitude(bits)
        max_gradient=0d0
        max_log_error=0d0
        max_homogeneity_error=0d0
        do j=1,n
            do i=1,n
                p=1
                if(bits(i,j)==-1) p=2
                dot=0d0
                do id=1,D
                    do iu=1,D
                        do ir=1,D
                            do il=1,D
                                dot=dot+trial%weight_gradient%Tt(i,j)%A%di([il,ir,iu,id]) &
                                    *Tin(i,j)%di([p,il,ir,iu,id])/trial%spin_weight
                            enddo
                        enddo
                    enddo
                enddo
                max_homogeneity_error=max(max_homogeneity_error,abs(dot-1d0))
            enddo
        enddo
        if(rank==0) write(*,*) 'environment_gradient_probe: site,block,analytic,independent_fd,scaled_error'
        do probe=1,12
            site=1+mod(5*(probe-1),n*n)
            i=mod(site-1,n)+1
            j=(site-1)/n+1
            block=1+mod(7*(probe-1),D**4)
            remainder=block-1
            il=mod(remainder,D)+1
            remainder=remainder/D
            ir=mod(remainder,D)+1
            remainder=remainder/D
            iu=mod(remainder,D)+1
            remainder=remainder/D
            id=mod(remainder,D)+1
            p=1
            if(bits(i,j)==-1) p=2
            original=Tin(i,j)%di([p,il,ir,iu,id])
            h=1d-5*max(1d0,abs(original))
            call Tin(i,j)%setValue([p,il,ir,iu,id],original+h)
            wplus=direct_amplitude(bits)
            call Tin(i,j)%setValue([p,il,ir,iu,id],original-h)
            wminus=direct_amplitude(bits)
            call Tin(i,j)%setValue([p,il,ir,iu,id],original)
            fd=(wplus-wminus)/(2d0*h)
            analytic=trial%weight_gradient%Tt(i,j)%A%di([il,ir,iu,id])
            call require(ieee_is_finite(analytic),'finite n4D2 environment derivative diagnostic')
            error=abs(analytic-fd)/max(1d0,abs(analytic),abs(fd))
            log_error=abs(analytic/trial%spin_weight-fd/exact_weight) &
                /max(1d0,abs(analytic/trial%spin_weight),abs(fd/exact_weight))
            max_gradient=max(max_gradient,error)
            max_log_error=max(max_log_error,log_error)
            if(rank==0) write(*,'(A,I0,A,I0,3(A,ES15.7))') 'environment_gradient_probe site=',site, &
                ' block=',block,' analytic=',analytic,' independent_fd=',fd,' scaled_error=',error
        enddo
        if(exact_contraction_available()) then
            call require(max_gradient<2d-6,'12 tested untruncated n4D2 derivative probes vs independent amplitude FD')
            call require(max_log_error<2d-6,'12 tested untruncated n4D2 log-derivative probes vs independent amplitude FD')
            call require(max_homogeneity_error<2d-8,'untruncated n4D2 homogeneity at all 16 tested sites')
        endif
        if(rank==0) then
            write(*,'(A,ES15.7,A,ES15.7,A,ES15.7)') 'environment_gradient_diagnostic derivative_error=',max_gradient, &
                ' log_derivative_error=',max_log_error,' homogeneity_error=',max_homogeneity_error
            write(*,'(A,L1,A)') 'environment_gradient_probe_accuracy_asserted=',exact_contraction_available(), &
                ' (12 active parameters; environment-derivative algorithm preserved)'
        endif
        call spin_destory(trial)
    end subroutine
end program
