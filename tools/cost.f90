! One process owns each probe directory. Time each TData SVD once, including all fallbacks.
subroutine pbc_cost(m,n,k,reason,elapsed,attempt)
    implicit none
    integer,intent(in) :: m,n,k,reason
    real(8),intent(in) :: elapsed,attempt
    integer,parameter :: capacity=256
    integer,save :: used=0,keys(4,capacity)=0
    integer(8),save :: calls(capacity)=0
    real(8),save :: seconds(capacity)=0d0,trial(capacity)=0d0
    integer :: i,unit,key(4)
    if(m==-1) then
        call krylov_hist(-1,n)
        open(newunit=unit,file='svd_times.dat',status='unknown',position='append',action='write')
        do i=1,used
            write(unit,*) n,keys(:,i),calls(i),seconds(i),trial(i)
        enddo
        close(unit)
        calls=0
        seconds=0
        trial=0
        used=0
        return
    endif
    key=[m,n,k,reason]
    do i=1,used
        if(all(keys(:,i)==key)) exit
    enddo
    if(i>used) then
        if(i>capacity) error stop 'Too many SVD shapes in this probe'
        used=i
        keys(:,i)=key
    endif
    calls(i)=calls(i)+1
    seconds(i)=seconds(i)+elapsed
    trial(i)=trial(i)+attempt
end subroutine
