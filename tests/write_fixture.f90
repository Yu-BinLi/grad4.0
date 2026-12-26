program write_fixture
    use mpi
    use datas, only: Tin,n
    use small_system_support, only: initialize_fixture
    implicit none
    integer :: ierr,rank,i,j,u
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call initialize_fixture()
    if (rank==0) then
        open(newunit=u,file='fixture.dat',status='new')
        do j=1,n
            do i=1,n
                call Tin(i,j)%write(u)
            enddo
        enddo
        close(u)
    endif
    call MPI_Finalize(ierr)
end program
