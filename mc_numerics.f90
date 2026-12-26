module mc_numerics
    use iso_fortran_env, only: real64,real128,int64
    use, intrinsic :: ieee_arithmetic
    use mpi
    implicit none
    private
    integer, parameter, public :: MC_STATS_OK=0, MC_STATS_EMPTY=1, MC_STATS_NONFINITE=2, MC_STATS_OVERFLOW=3
    type, public :: mc_stats
        integer(int64) :: count=0, block_count=0
        real(real64) :: mean=0, variance=0, sem_naive=0, sem_block=0, ess=0, tau_int=0
        integer :: block_size=1, status=MC_STATS_OK
    end type
    public :: metropolis_probability, scaled_weight_ratio, compute_local_stats, compute_chain_stats
contains
    function metropolis_probability(current_weight,proposed_weight,current_channel,proposed_channel,valid) result(p)
        real(real64), intent(in) :: current_weight,proposed_weight
        integer, intent(in) :: current_channel,proposed_channel
        logical, optional, intent(out) :: valid
        real(real64) :: p,logp
        p=0
        if (present(valid)) valid=.false.
        if (.not.ieee_is_finite(current_weight).or..not.ieee_is_finite(proposed_weight)) return
        if (current_channel<=0.or.proposed_channel<=0) return
        if (current_weight==0.and.proposed_weight==0) return
        if (present(valid)) valid=.true.
        if (proposed_weight==0) return
        if (current_weight==0) then
            p=1
            return
        endif
        ! Hastings correction is q(new->old)/q(old->new)=channels(old)/channels(new).
        logp=2*(log(abs(proposed_weight))-log(abs(current_weight))) &
            +log(real(current_channel,real64))-log(real(proposed_channel,real64))
        if (logp>=0) then
            p=1
        else
            p=exp(logp)
        endif
    end function

    function scaled_weight_ratio(numerator,denominator,factor,valid) result(r)
        real(real64), intent(in) :: numerator,denominator,factor
        logical, optional, intent(out) :: valid
        real(real64) :: r
        real(real128) :: wide_ratio
        r=0
        if (present(valid)) valid=.false.
        if (.not.ieee_is_finite(numerator).or..not.ieee_is_finite(denominator) &
            .or..not.ieee_is_finite(factor)) return
        if (denominator==0) return
        if (present(valid)) valid=.true.
        if (numerator==0.or.factor==0) return
        ! GNU real128 has enough exponent range for every product/quotient of three finite
        ! real64 values. The guard also retains representable results at the real64 boundary.
        wide_ratio=real(numerator,real128)*real(factor,real128)/real(denominator,real128)
        if (abs(wide_ratio)>real(huge(r),real128)) then
            if (present(valid)) valid=.false.
            return
        endif
        r=real(wide_ratio,real64)
    end function

    subroutine compute_local_stats(samples,stats)
        real(real64), intent(in) :: samples(:)
        type(mc_stats), intent(out) :: stats
        call compute_chain_stats(samples,MPI_COMM_SELF,stats)
    end subroutine

    subroutine compute_chain_stats(samples,comm,stats)
        real(real64), intent(in) :: samples(:)
        integer, intent(in) :: comm
        type(mc_stats), intent(out) :: stats
        integer(int64) :: local_count,global_count,local_blocks,global_blocks
        integer :: ierr,rank,first_rank,owner,bad,any_bad,i,b,bs,best_bs,max_bs
        real(real64) :: local_scale,global_scale,anchor,delta_local,delta,correction,t,term
        real(real64) :: shifted_mean,normalized_mean,vlocal,vnorm,local_best,block_variance
        real(real64) :: local_mean_variance,global_mean_variance,naive_norm,block_norm,ratio
        real(real128) :: wide_variance
        real(real64), allocatable :: work(:)
        logical :: shift_valid
        stats=mc_stats()
        local_count=int(size(samples),int64)
        call MPI_Allreduce(local_count,global_count,1,MPI_INTEGER8,MPI_SUM,comm,ierr)
        stats%count=global_count
        if (global_count==0) then
            stats%status=MC_STATS_EMPTY
            return
        endif
        bad=0
        local_scale=0
        do i=1,size(samples)
            if (.not.ieee_is_finite(samples(i))) then
                bad=1
            else
                local_scale=max(local_scale,abs(samples(i)))
            endif
        enddo
        call MPI_Allreduce(bad,any_bad,1,MPI_INTEGER,MPI_MAX,comm,ierr)
        if (any_bad/=0) then
            stats%status=MC_STATS_NONFINITE
            return
        endif
        call MPI_Allreduce(local_scale,global_scale,1,MPI_DOUBLE_PRECISION,MPI_MAX,comm,ierr)
        stats%ess=real(global_count,real64)
        stats%tau_int=0.5_real64
        stats%block_count=global_count
        if (global_scale==0) then
            call record_energy_chains(samples,comm,stats)
            return
        endif
        call MPI_Comm_rank(comm,rank,ierr)
        first_rank=huge(rank)
        if (local_count>0) first_rank=rank
        call MPI_Allreduce(first_rank,owner,1,MPI_INTEGER,MPI_MIN,comm,ierr)
        anchor=0
        if (rank==owner) anchor=samples(1)
        call MPI_Bcast(anchor,1,MPI_DOUBLE_PRECISION,owner,comm,ierr)

        ! Center at an actual observation first: small variations on a large offset survive.
        delta_local=0; correction=0
        do i=1,size(samples)
            term=scaled_difference(samples(i),anchor,global_scale)/real(global_count,real64)-correction
            t=delta_local+term
            correction=(t-delta_local)-term
            delta_local=t
        enddo
        call MPI_Allreduce(delta_local,delta,1,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
        normalized_mean=anchor/global_scale+delta
        shifted_mean=scaled_weight_ratio(delta,1.0_real64,global_scale,shift_valid)
        if (shift_valid) then
            if ((anchor>0.and.shifted_mean>0).or.(anchor<0.and.shifted_mean<0)) then
                if (abs(anchor)>huge(anchor)-abs(shifted_mean)) then
                    stats%mean=normalized_mean*global_scale
                else
                    stats%mean=anchor+shifted_mean
                endif
            else
                stats%mean=anchor+shifted_mean
            endif
        else
            stats%mean=normalized_mean*global_scale
        endif
        if (abs(stats%mean)<0.5_real64*global_scale) &
            call cancelling_mean(samples,global_count,comm,stats%mean)
        if (global_count==1) then
            call record_energy_chains(samples,comm,stats)
            return
        endif
        allocate(work(size(samples)))
        vlocal=0; correction=0
        do i=1,size(samples)
            work(i)=scaled_difference(samples(i),stats%mean,global_scale)
            term=work(i)**2/real(global_count-1_int64,real64)-correction
            t=vlocal+term
            correction=(t-vlocal)-term
            vlocal=t
        enddo
        call MPI_Allreduce(vlocal,vnorm,1,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
        naive_norm=sqrt(max(0.0_real64,vnorm)/real(global_count,real64))
        stats%sem_naive=global_scale*naive_norm
        if (vnorm>0) then
            wide_variance=real(global_scale,real128)**2*real(vnorm,real128)
            if (wide_variance>real(huge(vnorm),real128)) then
                stats%variance=ieee_value(vnorm,ieee_positive_inf)
                stats%status=MC_STATS_OVERFLOW
            else
                stats%variance=real(wide_variance,real64)
            endif
        endif

        ! Dyadic blocking is done within each rank, never across independent-chain boundaries.
        ! The maximum SEM over levels with >=16 blocks is a conservative diagnostic, not a
        ! convergence proof or a reliable error estimate for chains shorter than correlation time.
        b=size(work); bs=1; best_bs=1
        local_best=block_mean_variance(work,b)
        local_blocks=int(b,int64)
        do while (b>=32)
            do i=1,b/2
                work(i)=0.5_real64*(work(2*i-1)+work(2*i))
            enddo
            b=b/2
            bs=2*bs
            block_variance=block_mean_variance(work,b)
            if (block_variance>local_best) then
                local_best=block_variance
                best_bs=bs
                local_blocks=int(b,int64)
            endif
        enddo
        local_mean_variance=(real(local_count,real64)/real(global_count,real64))**2*local_best
        call MPI_Allreduce(local_mean_variance,global_mean_variance,1,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
        call MPI_Allreduce(best_bs,max_bs,1,MPI_INTEGER,MPI_MAX,comm,ierr)
        call MPI_Allreduce(local_blocks,global_blocks,1,MPI_INTEGER8,MPI_SUM,comm,ierr)
        block_norm=max(naive_norm,sqrt(max(0.0_real64,global_mean_variance)))
        stats%sem_block=global_scale*block_norm
        stats%block_size=max_bs
        stats%block_count=global_blocks
        if (block_norm>0.and.naive_norm>0) then
            ratio=naive_norm/block_norm
            stats%ess=min(real(global_count,real64),max(1.0_real64,real(global_count,real64)*ratio**2))
            stats%tau_int=0.5_real64*real(global_count,real64)/stats%ess
        endif
        call record_energy_chains(samples,comm,stats)
    end subroutine

    ! Optional file-only diagnostics for a completed energy series.  No change to
    ! the legacy estimator or solver inputs. Each column is one MPI rank.
    subroutine record_energy_chains(samples,comm,stats)
        real(real64),intent(in) :: samples(:)
        integer,intent(in) :: comm
        type(mc_stats),intent(in) :: stats
        real(real64),allocatable :: all_e(:,:)
        integer :: me,nr,ierr,m,on,rc
        integer,save :: series=0
        character(32) :: method,opt
        if(comm/=MPI_COMM_WORLD) return
        call MPI_Comm_rank(comm,me,ierr)
        call MPI_Comm_size(comm,nr,ierr)
        on=0
        if(me==0) then
            call get_environment_variable('PBC_METHOD',method)
            call get_environment_variable('PBC_RHO',opt)
            select case(trim(method))
            case('sr','gradient','energy')
                on=1
            end select
            if(trim(opt)=='false'.or.trim(opt)=='0') on=0
            if(trim(opt)=='true'.or.trim(opt)=='1') on=1
        endif
        call MPI_Bcast(on,1,MPI_INTEGER,0,comm,ierr)
        if(on==0) return
        ! The physical driver uses equal-length chains. Do not silently pad,
        ! truncate, or pool chains of unequal length.
        call MPI_Allreduce(size(samples),m,1,MPI_INTEGER,MPI_MIN,comm,ierr)
        if(m<1.or.int(m,int64)*nr/=stats%count.or.stats%count>10000000_int64) then
            if(me==0) write(*,*) 'MC rho skipped: unequal, empty or oversized chains',series
            series=series+1
            return
        endif
        allocate(all_e(merge(m,1,me==0),merge(nr,1,me==0)),stat=rc)
        call MPI_Allreduce(merge(1,0,rc/=0),on,1,MPI_INTEGER,MPI_MAX,comm,ierr)
        if(on==0) then
            call MPI_Gather(samples,m,MPI_DOUBLE_PRECISION,all_e,m,MPI_DOUBLE_PRECISION,0,comm,ierr)
            if(me==0) call energy_acf(all_e,stats,series)
        else
            if(me==0) write(*,*) 'MC rho allocation failed',series
        endif
        series=series+1
    end subroutine

    subroutine energy_acf(e,stats,series)
        real(real64),intent(inout) :: e(:,:)
        type(mc_stats),intent(in) :: stats
        integer,intent(in) :: series
        integer :: r,m,nr,t,k,lim,pairs,w,ios,fd,flag
        real(real64) :: scale,g0,g,rho,tau,win_tau,chain_sem,tau_chain,sem,neff
        character(32) :: num
        m=size(e,1)
        nr=size(e,2)
        write(num,'(i0)') series
        open(newunit=fd,file='MC_chains_'//trim(num)//'.dat',status='new',action='write',iostat=ios)
        if(ios/=0) goto 900
        write(fd,'(a)',iostat=ios) '# rank sample_index energy_per_site'
        do r=1,nr
            if(ios/=0) exit
            write(fd,'(i0,1x,i0,1x,es26.17e3)',iostat=ios) (r-1,t,e(t,r),t=1,m)
        enddo
        close(fd)
        if(ios/=0) goto 900
        ! Center on the pooled mean. Estimating a separate mean on each
        ! short chain would remove slowly relaxing between-chain differences.
        scale=maxval(abs(e))
        if(scale==0d0) scale=1d0
        do r=1,nr
            do t=1,m
                e(t,r)=scaled_difference(e(t,r),stats%mean,scale)
            enddo
        enddo
        g0=sum(e*e)/real(stats%count,real64)
        chain_sem=-1d0
        tau_chain=-1d0
        if(nr>1) then
            chain_sem=scale*sqrt(sum((sum(e,dim=1)/m)**2)/(real(nr,real64)*(nr-1)))
            if(stats%sem_naive>0d0) tau_chain=0.5d0*(chain_sem/stats%sem_naive)**2
        endif
        lim=min(m/2,1024)
        open(newunit=fd,file='MC_rho_'//trim(num)//'.dat',status='new',action='write',iostat=ios)
        if(ios/=0) goto 900
        write(fd,'(a)',iostat=ios) '# lag_sweeps pairs rho tau_running'
        w=-1
        flag=0
        tau=0.5d0
        win_tau=-1d0
        sem=-1d0
        neff=-1d0
        if(g0>0d0.and.stats%sem_naive>0d0) then
            do k=0,lim
                if(ios/=0) exit
                pairs=nr*(m-k)
                g=0d0
                do r=1,nr
                    g=g+dot_product(e(1:m-k,r),e(1+k:m,r))
                enddo
                rho=g/(real(pairs,real64)*g0)
                if(k==0) rho=1d0
                if(k>0) tau=tau+rho
                write(fd,'(i0,1x,i0,2(1x,es26.17e3))',iostat=ios) k,pairs,rho,tau
                ! First self-consistent 6*tau window. Permit negative
                ! correlations, but never accept nonpositive integrated time.
                if(w<0.and.k>=3.and.tau>0d0.and.k>=6d0*tau) then
                    w=k
                    win_tau=tau
                endif
            enddo
            if(w<0) then
                flag=2
            else
                sem=stats%sem_naive*sqrt(2d0*win_tau)
                neff=real(stats%count,real64)/(2d0*win_tau)
                if(m<50d0*win_tau) flag=1
            endif
        else
            flag=3
        endif
        close(fd)
        if(ios/=0) goto 900
        open(newunit=fd,file='MC_tau_'//trim(num)//'.dat',status='new',action='write',iostat=ios)
        if(ios/=0) goto 900
        write(fd,'(a)',iostat=ios) '# series ranks samples_per_rank window flag mean sem_naive sem_block tau_block '// &
            'tau_rho sem_rho ess_rho sem_chain tau_chain'
        if(ios==0) write(fd,'(5(i0,1x),9(es26.17e3,1x))',iostat=ios) series,nr,m,w,flag,stats%mean, &
            stats%sem_naive,stats%sem_block,stats%tau_int,win_tau,sem,neff,chain_sem,tau_chain
        close(fd)
        if(ios==0) return
900     write(*,*) 'MC rho diagnostic file unavailable, series',series
    end subroutine


    subroutine cancelling_mean(samples,count,comm,mean)
        real(real64), intent(in) :: samples(:)
        integer(int64), intent(in) :: count
        integer, intent(in) :: comm
        real(real64), intent(out) :: mean
        real(real128) :: local_parts(2),total,correction
        real(real128), allocatable :: rank_parts(:,:)
        integer :: i,nproc,ierr
        ! Sum raw observations before division, retaining division-rounding residuals.
        ! The quad exponent range safely accommodates count*HUGE(real64); Neumaier
        ! compensation also retains [-1e308,1e-100,1e308] across rank boundaries.
        local_parts=0
        do i=1,size(samples)
            call compensated_add(local_parts(1),local_parts(2),real(samples(i),real128))
        enddo
        call MPI_Comm_size(comm,nproc,ierr)
        allocate(rank_parts(2,nproc))
        call MPI_Allgather(local_parts,2,MPI_REAL16,rank_parts,2,MPI_REAL16,comm,ierr)
        total=0; correction=0
        do i=1,nproc
            call compensated_add(total,correction,rank_parts(1,i))
            call compensated_add(total,correction,rank_parts(2,i))
        enddo
        mean=real((total+correction)/real(count,real128),real64)
    end subroutine

    subroutine compensated_add(total,correction,value)
        real(real128), intent(inout) :: total,correction
        real(real128), intent(in) :: value
        real(real128) :: t
        t=total+value
        if (abs(total)>=abs(value)) then
            correction=correction+((total-t)+value)
        else
            correction=correction+((value-t)+total)
        endif
        total=t
    end subroutine

    function scaled_difference(a,b,s) result(d)
        real(real64), intent(in) :: a,b,s
        real(real64) :: d
        if ((a>0.and.b<0).or.(a<0.and.b>0)) then
            if (abs(a)>huge(a)-abs(b)) then
                d=a/s-b/s
                return
            endif
        endif
        d=(a-b)/s
    end function

    function block_mean_variance(x,nx) result(v)
        real(real64), intent(in) :: x(:)
        integer, intent(in) :: nx
        real(real64) :: v,m,correction,t,term
        integer :: i
        v=0
        if (nx<2) return
        m=0; correction=0
        do i=1,nx
            term=x(i)/real(nx,real64)-correction
            t=m+term
            correction=(t-m)-term
            m=t
        enddo
        correction=0
        do i=1,nx
            term=((x(i)-m)**2/real(nx-1,real64))/real(nx,real64)-correction
            t=v+term
            correction=(t-v)-term
            v=t
        enddo
    end function
end module
