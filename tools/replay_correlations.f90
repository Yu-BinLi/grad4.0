program replay_correlations
    use iso_fortran_env, only: real64,error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use mpi
    use Tensor_type, only: assignment(=)
    use datas, only: n,l,base,spinconfig,trial_cache,plaquette_pool,set_output_cpu_info,j222
    use energy_compute, only: bond_trial_weight,start_trial_cache
    use correlation_compute, only: spin_1pair_cor
    use init, only: Tin_init,spin_init_tensor,spin_destory
    use core, only: get_spin_weight
    use mc_numerics, only: scaled_weight_ratio
    use run_config, only: env_int,env_string,env_logical
    implicit none
    integer :: rank,nrank,ierr,idx,chain,first,chains,nsample,inp,outp,sample,seq,bits(n,n),ios
    real(real64) :: result(n,n,2:n/2),weight,energy,t0,worst
    character(64) :: name
    character(:),allocatable :: folder
    logical :: verify
    type(plaquette_pool), target :: pool

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,nrank,ierr)
    call set_output_cpu_info(0,nrank,ierr)
    j222=0.5d0
    call Tin_init()
    first=env_int('CORR_FIRST',0)
    chains=env_int('CORR_CHAINS',nrank)
    nsample=env_int('CORR_SAMPLES',30)
    folder=env_string('CORR_INPUT','.')
    verify=env_logical('CORR_CHECK',.false.)
    if(mod(chains,nrank)/=0.or.chains<nrank) error stop 'invalid chain assignment'
    worst=0.0d0
    do idx=rank,chains-1,nrank
        chain=first+idx
        write(name,'("state0_chain_",i5.5,".dat")') chain
        open(newunit=inp,file=folder//'/'//trim(name),status='old',action='read')
        write(name,'("spin_",i5.5,".bin")') chain
        open(newunit=outp,file=trim(name),status='new',form='unformatted',access='stream',action='write')
        do sample=1,nsample
            t0=MPI_Wtime()
            read(inp,'(i8,2es27.17e3,1x,*(i1))',iostat=ios) seq,weight,energy,bits
            if(ios/=0) error stop 'incomplete snapshot'
            if(seq/=sample.or.any(bits<0).or.any(bits>1).or.2*sum(bits)/=n*n) error stop 'invalid snapshot'
            if(.not.ieee_is_finite(energy).or..not.ieee_is_finite(weight).or.weight==0) error stop 'nonfinite input'
            bits=2*bits-1
            call measure(bits,weight,result)
            if(.not.all(ieee_is_finite(result))) error stop 'nonfinite sample'
            ! One complete observation, stored in Fortran order (i,j,r).
            write(outp) result
            flush(outp)
            if(rank==0) then
                write(*,*) 'CORR_SAMPLE',chain,sample,MPI_Wtime()-t0,worst
                flush(6)
            endif
        enddo
        read(inp,*,iostat=ios) seq
        if(ios>=0) error stop 'unexpected extra snapshot'
        close(inp)
        close(outp)
    enddo
    if(verify) write(*,*) 'CORR_CHECK_PASS',rank,worst
    call MPI_Finalize(ierr)
contains
    subroutine measure(s,stored,values)
        integer,intent(in) :: s(n,n)
        real(real64),intent(in) :: stored
        real(real64),intent(out) :: values(n,n,2:n/2)
        type(spinconfig) :: spin,workspace,ref,flipped
        type(trial_cache) :: cache
        integer :: i,j,r,ip,flips(n,n)
        real(real64) :: val,w,refval,full
        logical :: good
        spin%compact_sr=.true.
        spin%s=s
        spin%spin_stat=1
        call spin_init_tensor(spin)
        call get_spin_weight(spin)
        if(.not.ieee_is_finite(spin%spin_weight).or.spin%spin_weight==0) error stop 'bad replay weight'
        if(.not.(verify.and.env_logical('CORR_FIXTURE',.false.))) call check(spin%spin_weight,stored,1d-7,0d0)
        if(verify) then
            ref%s=s
            ref%spin_stat=1
            call spin_init_tensor(ref)
            call get_spin_weight(ref)
        endif
        do j=1,n
            ! Only two adjacent columns share trial factors. The shared pool is keyed
            ! by physical spins and is valid only for this fixed input tensor.
            if(mod(j-1,2)==0) then
                call start_trial_cache(cache,spin%s,pool)
                cache%compact_sr=.true.
                if(l>=2.and.base==3) then
                    allocate(cache%coarse(2:2*l-2))
                else if(l>=3) then
                    allocate(cache%coarse(2:2*l-3))
                endif
            endif
            do i=1,n
                do r=2,n/2
                    ip=1+modulo(i+r-1,n)
                    ! r=L/2 has two origins per unordered pair. Keep BOTH in the output.
                    if(r==n/2.and.ip<i) then
                        val=values(ip,j,r)
                    else if(s(i,j)==s(ip,j)) then
                        val=0.25d0
                    else
                        w=bond_trial_weight(spin,workspace,i,j,ip,j,cache)
                        val=scaled_weight_ratio(w,spin%spin_weight,0.5d0,good)-0.25d0
                        if(.not.good) error stop 'invalid spin-flip ratio'
                    endif
                    values(i,j,r)=val
                    if(verify.and.(n<=6.or.(j==1.or.j==n).and.(i==1.or.i==n.or.i==n/2+1))) then
                        refval=spin_1pair_cor(ref,i,j,ip-i,0)/4d0
                        call check(val,refval,1d-8,1d-10)
                        if(s(i,j)/=s(ip,j)) then
                            flips=s
                            flips(i,j)=-s(i,j)
                            flips(ip,j)=-s(ip,j)
                            flipped%s=flips
                            flipped%spin_stat=1
                            call spin_init_tensor(flipped)
                            call get_spin_weight(flipped)
                            full=-0.25d0+0.5d0*flipped%spin_weight/ref%spin_weight
                            call check(val,full,1d-8,1d-10)
                            call spin_destory(flipped)
                        endif
                    endif
                enddo
            enddo
        enddo
        if(verify) call spin_destory(ref)
        call spin_destory(spin)
    end subroutine
    subroutine check(a,b,rel,abs0)
        real(real64),intent(in) :: a,b,rel,abs0
        if(.not.ieee_is_finite(b).or..not.ieee_is_finite(a).or.abs(a-b)>abs0+rel*max(abs(a),abs(b))) then
            write(error_unit,*) 'CORR_MISMATCH',chain,sample,a,b
            error stop 'correlation consistency failure'
        endif
        worst=max(worst,abs(a-b)/max(1d0,abs(a),abs(b)))
    end subroutine
end program
