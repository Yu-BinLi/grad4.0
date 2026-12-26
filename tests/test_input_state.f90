! Physical validation of an externally supplied native PEPS, without sign,
! Marshall-state, or nonzero-amplitude assumptions about individual bit strings.
program test_input_state
    use mpi
    use Tensor_type, only: assignment(=)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use datas, only: n,D,Dc,base,j222,Tin,spinconfig
    use init, only: Tin_init,spin_init_tensor,spin_flip_pair,spin_destory
    use core, only: get_spin_weight
    use energy_compute, only: Heis_energy
    use grad_op_mc, only: get_gradient
    use stochastic_reconf, only: store_sr_sample
    use sr_solver, only: sr_context,sr_allocate,SR_SUCCESS
    use run_config, only: env_string,env_real
    use small_system_support
    implicit none
    type(spinconfig) :: spin,flipped,fresh
    type(sr_context) :: ctx
    real(8),allocatable :: psi(:),scores(:),parameters(:)
    real(8) :: scale,reference_error,energy,norm,reference,old,h,site_scale,fd,analytic,wplus,wminus
    real(8) :: raw_error,log_error,gauge_dot,metrics(7),global_metrics(7),weight_before,strongest
    integer :: ierr,rank,failures,total_failures,status,nstates,nselected,chosen(3),c,mask,bits(n,n)
    integer :: ordinal,i,j,p,il,ir,iu,id,ch,probe,site,block,remainder,probe_count,positive_count,negative_count
    integer :: candidate,meaningful_probes
    character(:),allocatable :: input_path
    character(1),parameter :: channels(4)=['x','y','w','z']
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    failures=0
    metrics=0d0
    if(n/=4.or.D/=2.or.base/=2.or..not.exact_contraction_available()) then
        if(rank==0) write(*,*) 'FAIL external physical input test requires n=4,D=2,Dc>=16'
        call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    input_path=env_string('PBC_INPUT','')
    if(len_trim(input_path)==0) then
        if(rank==0) write(*,*) 'FAIL test_input_state requires explicit PBC_INPUT'
        call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    j222=env_real('PBC_J2',0.5d0)
    if(abs(j222-0.5d0)>1d-14) then
        if(rank==0) write(*,*) 'FAIL requested external-state validation uses J2/J1=0.5'
        call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    call Tin_init()
    allocate(parameters(2*n*n*D**4),psi(0:2**(n*n)-1),scores(0:2**(n*n)-1))
    call tensor_to_vector(parameters)
    call require(all(ieee_is_finite(parameters)),'finite native input tensor entries')
    call enumerate_sz0_amplitudes(psi,nstates,reference_error)
    call require(nstates==12870,'complete external-state Sz0 sector has 12870 states')
    call require(all(ieee_is_finite(psi)),'finite independently enumerated amplitudes')
    scale=maxval(abs(psi))
    if(.not.ieee_is_finite(scale).or.scale<=0d0) then
        if(rank==0) write(*,*) 'FAIL external PEPS has no finite nonzero Sz0 support'
        call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    ! A global wavefunction scale, rather than max(1,abs(amplitude)), makes
    ! this check informative for arbitrarily normalized and near-node CU data.
    ordinal=0
    do mask=0,size(psi)-1
        if(popcnt(mask)/=n*n/2) cycle
        ordinal=ordinal+1
        if(mod(ordinal,1609)/=1.and.ordinal/=12870) cycle
        call configuration_from_mask(mask,bits)
        reference=direct_amplitude(bits)
        metrics(1)=max(metrics(1),abs(psi(mask)-reference)/scale)
    enddo
    call require(metrics(1)<2d-8,'cached vs uncached amplitudes relative to full-state scale')
    call exact_sz0_energy(energy,norm,nstates,reference_error)
    call require(ieee_is_finite(energy).and.ieee_is_finite(norm).and.norm>0d0, &
        'finite exact external-state energy and positive raw norm')
    positive_count=count(psi>0d0)
    negative_count=count(psi<0d0)
    if(rank==0) then
        write(*,'(2A)') 'external_input=',input_path
        write(*,'(A,I0,A,I0,A,I0,A,F6.3)') 'external_physical n=',n,' D=',D,' Dc=',Dc,' J2=',j222
        write(*,'(A,I0,A,ES22.14,A,ES22.14,A,ES22.14)') 'exact_sz0_states=',nstates, &
            ' exact_energy_per_site=',energy,' raw_norm=',norm,' max_amplitude=',scale
        write(*,'(A,I0,A,I0,A,I0)') 'sector_positive_amplitudes=',positive_count, &
            ' negative_amplitudes=',negative_count,' exact_zero_amplitudes=',nstates-positive_count-negative_count
    endif
    scores=abs(psi)
    nselected=0
    do c=1,3
        mask=maxloc(scores,dim=1)-1
        ! Include the strongest opposite-sign state when one is sufficiently
        ! supported; an input is never required to have any particular signs.
        if(c==2) then
            if(psi(chosen(1))>0d0) then
                mask=maxloc(scores,dim=1,mask=psi<0d0)-1
            else
                mask=maxloc(scores,dim=1,mask=psi>0d0)-1
            endif
            if(mask<0) mask=maxloc(scores,dim=1)-1
            if(scores(mask)<=1d-8*scale) mask=maxloc(scores,dim=1)-1
        endif
        if(scores(mask)<=1d-8*scale) exit
        nselected=nselected+1
        chosen(nselected)=mask
        scores(mask)=0d0
    enddo
    call require(nselected>0,'at least one well-conditioned supported configuration')
    call sr_allocate(ctx,D**4,n*n,1,MPI_COMM_WORLD,status)
    call require(status==SR_SUCCESS,'allocate external-state compact adapter context')
    probe_count=0
    meaningful_probes=0
    do c=1,nselected
        mask=chosen(c)
        call configuration_from_mask(mask,bits)
        spin%s=bits
        spin%spin_stat=1
        call spin_init_tensor(spin)
        call get_spin_weight(spin)
        reference=direct_amplitude(bits)
        metrics(1)=max(metrics(1),abs(psi(mask)-reference)/scale)
        metrics(2)=max(metrics(2),abs(spin%spin_weight-reference)/scale)
        call require(ieee_is_finite(spin%spin_weight).and.spin%spin_weight/=0d0,'finite nonzero selected-state weight')
        call Heis_energy(spin)
        reference=independent_local_energy(bits)
        metrics(3)=max(metrics(3),abs(spin%spin_energy-reference)/max(1d0,abs(reference)))
        weight_before=spin%spin_weight
        call get_gradient(spin)
        call get_spin_weight(spin)
        metrics(4)=max(metrics(4),abs(spin%spin_weight-weight_before)/scale)
        call store_sr_sample(ctx,1,spin,status)
        call require(status==SR_SUCCESS,'store signed external-state log derivatives')
        do j=1,n
            do i=1,n
                site=site_index(i,j)
                p=1
                if(bits(i,j)==-1) p=2
                call require(ctx%state(site,1)==p,'external-state compact physical-index mapping')
                gauge_dot=0d0
                do id=1,D
                    do iu=1,D
                        do ir=1,D
                            do il=1,D
                                block=block_index(il,ir,iu,id)
                                gauge_dot=gauge_dot+ctx%jac(block,1,site)*Tin(i,j)%di([p,il,ir,iu,id])
                            enddo
                        enddo
                    enddo
                enddo
                metrics(7)=max(metrics(7),abs(gauge_dot-1d0))
            enddo
        enddo
        do ch=1,4
            call spin_flip_pair(spin,flipped,n,n,channels(ch))
            fresh%s=flipped%s
            fresh%spin_stat=1
            call spin_init_tensor(fresh)
            call get_spin_weight(fresh)
            call require(ieee_is_finite(flipped%spin_weight).and.ieee_is_finite(fresh%spin_weight), &
                'finite pair-flip amplitudes including zero targets')
            metrics(4)=max(metrics(4),abs(flipped%spin_weight-fresh%spin_weight)/scale)
            call spin_destory(flipped)
            call spin_destory(fresh)
        enddo
        do probe=1,12
            if(mod(probe-1,nselected)+1/=c) cycle
            site=1+mod(5*(probe-1),n*n)
            i=mod(site-1,n)+1
            j=(site-1)/n+1
            block=1+mod(7*(probe-1),D**4)
            ! Sparse/symmetric CU tensors may have many exactly zero partials.
            ! Half the probes deliberately use a supported derivative; the other
            ! half retain fixed generic blocks, including possible exact zeros.
            if(mod(probe,2)==1) then
                strongest=-1d0
                do candidate=1,D**4
                    if(abs(ctx%jac(candidate,1,site))>strongest) then
                        strongest=abs(ctx%jac(candidate,1,site))
                        block=candidate
                    endif
                enddo
            endif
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
            site_scale=0d0
            do ordinal=1,2*D**4
                site_scale=max(site_scale,abs(parameters((site-1)*2*D**4+ordinal)))
            enddo
            old=Tin(i,j)%di([p,il,ir,iu,id])
            h=1d-5*site_scale
            call Tin(i,j)%setValue([p,il,ir,iu,id],old+h)
            wplus=direct_amplitude(bits)
            call Tin(i,j)%setValue([p,il,ir,iu,id],old-h)
            wminus=direct_amplitude(bits)
            call Tin(i,j)%setValue([p,il,ir,iu,id],old)
            fd=(wplus-wminus)/(2d0*h)
            analytic=spin%weight_gradient%Tt(i,j)%A%di([il,ir,iu,id])
            raw_error=abs(analytic-fd)*site_scale/max(scale,abs(fd)*site_scale,abs(analytic)*site_scale)
            reference=psi(mask)
            log_error=abs(ctx%jac(block,1,site)-fd/reference)*site_scale &
                /max(1d0,abs(fd/reference)*site_scale,abs(ctx%jac(block,1,site))*site_scale)
            metrics(5)=max(metrics(5),raw_error)
            metrics(6)=max(metrics(6),log_error)
            call require(ieee_is_finite(raw_error).and.ieee_is_finite(log_error),'finite external-state FD probe errors')
            probe_count=probe_count+1
            if(abs(fd/reference)*site_scale>1d-8) meaningful_probes=meaningful_probes+1
            if(rank==0) write(*,'(A,I0,A,I0,A,I0,A,I0,4(A,ES15.7))') 'external_probe=',probe, &
                ' mask=',mask,' site=',site,' block=',block,' analytic=',analytic,' independent_fd=',fd, &
                ' derivative_error=',raw_error,' log_error=',log_error
        enddo
        if(rank==0) write(*,'(A,I0,A,ES22.14,A,ES22.14)') 'selected_mask=',mask, &
            ' amplitude=',psi(mask),' local_energy_per_site=',spin%spin_energy
        call spin_destory(spin)
    enddo
    call require(probe_count==12,'exactly 12 external-state finite-difference probes')
    call require(meaningful_probes>0,'external-state FD probes include nonzero derivative information')
    call require(metrics(1)<2d-8,'cached vs uncached amplitudes including all selected states')
    call require(metrics(2)<2d-8,'external-state production amplitudes vs independent contraction')
    call require(metrics(3)<2d-8,'external-state local energies vs independent directional Hamiltonian')
    call require(metrics(4)<2d-8,'external-state post-gradient contraction/proposal caches')
    call require(metrics(5)<2d-6,'12 external-state raw derivative probes vs independent amplitude FD')
    call require(metrics(6)<2d-6,'12 external-state compact log-derivative probes vs independent amplitude FD')
    call require(metrics(7)<2d-8,'external-state tensor scaling identities on selected configurations')
    call MPI_Allreduce(metrics,global_metrics,size(metrics),MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
    call MPI_Allreduce(failures,total_failures,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    if(rank==0) then
        write(*,'(A,I0,A,I0,A,I0)') 'selected_nonzero_configurations=',nselected, &
            ' total_FD_probes=',probe_count,' nonzero_FD_probes=',meaningful_probes
        write(*,'(A,7ES15.7)') 'max_errors cached_reference,amplitude,energy,cache,raw_FD,log_FD,homogeneity=',global_metrics
        write(*,'(A,I0)') 'external_input_failures=',total_failures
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
        endif
    end subroutine
end program
