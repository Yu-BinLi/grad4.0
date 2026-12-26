program main
    use mpi
    use datas, only: j222,n,D,Dc
    use init, only: Tin_init
    use sampling, only: configure_sampling
    use grad_op_mc, only: gradient_opti
    use stochastic_reconf, only: SR
    use energy_compute, only: compute_energy
    use run_config, only: env_string,env_real
    implicit none
    integer :: ierr,rank
    character(:), allocatable :: method
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call configure_sampling()
    j222=env_real('PBC_J2',0.5d0)
    method=env_string('PBC_METHOD','sr')
    if (rank==0) write(*,*) 'PBC run method=',method,' L=',n,' D=',D,' Dc=',Dc,' J2=',j222
    call Tin_init()
    select case(method)
    case('sr')
        call SR()
    case('gradient')
        call gradient_opti()
    case('energy')
        call compute_energy()
    case default
        if (rank==0) write(*,*) 'PBC_METHOD must be sr, gradient or energy'
        call MPI_Abort(MPI_COMM_WORLD,2,ierr)
    end select
    call MPI_Finalize(ierr)
end program
