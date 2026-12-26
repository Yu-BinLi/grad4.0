! Paired deterministic contraction checks, not a Monte Carlo energy estimate.
program benchmark_contractions
    use mpi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use Tensor_type, only: assignment(=)
    use datas, only: n,D,Dc,base,j222,spinconfig,set_seed,set_output_cpu_info
    use init, only: Tin_init,spin_init_random,spin_init_tensor,spin_destory
    use core, only: get_spin_weight
    use energy_compute, only: Heis_energy
    use grad_op_mc, only: get_gradient
    use run_config, only: env_int
    implicit none
    type(spinconfig) :: spin
    real(8), pointer :: values(:)
    real(8) :: started,amplitude_seconds,energy_seconds,gradient_seconds
    integer :: ierr,rank,ranks,kind,unit,i,j,bits(n,n)
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,ranks,ierr)
    if(ranks/=1.or.n/=6.or.D/=8.or.(Dc/=12.and.Dc/=20).or.base/=3) &
        call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    j222=.5d0
    call Tin_init()
    kind=env_int('PBC_BENCH_CASE',1)
    started=MPI_Wtime()
    if(kind==1) then
        do j=1,n
            do i=1,n
                bits(i,j)=(-1)**(i+j)
            enddo
        enddo
        spin%s=bits
        spin%spin_stat=1
        call spin_init_tensor(spin)
        call get_spin_weight(spin)
    else
        call set_output_cpu_info(0,1,ierr)
        call set_seed(-8819)
        call spin_init_random(spin)
        call get_spin_weight(spin)
    endif
    amplitude_seconds=MPI_Wtime()-started
    if(.not.ieee_is_finite(spin%spin_weight).or.spin%spin_weight==0d0) &
        call MPI_Abort(MPI_COMM_WORLD,2,ierr)
    started=MPI_Wtime()
    call Heis_energy(spin)
    energy_seconds=MPI_Wtime()-started
    started=MPI_Wtime()
    call get_gradient(spin)
    gradient_seconds=MPI_Wtime()-started
    open(newunit=unit,file='gradient.dat',status='new',action='write')
    do j=1,n
        do i=1,n
            call spin%weight_gradient%Tt(i,j)%A%pointer(values)
            if(.not.all(ieee_is_finite(values))) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
            write(unit,'(ES25.16)') values/spin%spin_weight
        enddo
    enddo
    close(unit)
    open(newunit=unit,file='metrics.dat',status='new',action='write')
    write(unit,'(A)') '# amplitude energy_per_site amplitude_seconds energy_seconds gradient_seconds'
    write(unit,*) spin%spin_weight,spin%spin_energy,amplitude_seconds,energy_seconds,gradient_seconds
    close(unit)
    open(newunit=unit,file='spin.dat',status='new',action='write')
    do j=1,n
        write(unit,*) (spin%s%ii([i,j]),i=1,n)
    enddo
    close(unit)
    write(*,*) 'PASS contraction benchmark case=',kind,' n=',n,' D=',D,' Dc=',Dc
    call spin_destory(spin)
    call MPI_Finalize(ierr)
end program
