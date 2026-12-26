! Reproducible tiny-system comparison. This reports measurements, never asserts
! that SR must outperform a separately tuned random-sign update.
program benchmark_optimizers
    use, intrinsic :: iso_fortran_env, only: int64
    use Tensor_type, only: assignment(=)
    use mpi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use datas, only: n,D,Dc,base,j222,spinconfig,set_seed,randomnumber
    use init, only: Tin_init,spin_init_tensor,spin_destory
    use core, only: get_spin_weight
    use sampling, only: mc_step_sz0, get_channel
    use energy_compute, only: Heis_energy
    use grad_op_mc, only: get_gradient
    use sr_solver
    use stochastic_reconf, only: store_sr_sample, apply_sr_update
    use run_config, only: env_int, env_real, env_logical, env_string
    use small_system_support
    implicit none
    type(sr_context) :: ctx
    type(sr_result) :: result
    type(spinconfig) :: chain,next
    integer :: ierr,rank,nrank,status,algorithm,iteration,sample,sweep,steps,nlocal,burnin,stride
    integer :: seed_base,seed,b,nstates,nparam,exact_every,exact_flag
    integer :: initial_bits(n,n),initial_mask
    real(8),allocatable :: initial(:),parameters(:),direction(:)
    real(8) :: exact_energy,norm,sample_energy,shift,sr_step,sign_step,force_scale,scalar
    real(8) :: elapsed,iter_start,iter_wall,solve_wall,t_start,exact_wall,reference_error
    logical :: total_energy,evaluate_exact,fixture_mode
    character(12) :: algorithm_name
    character(32) :: exact_field,reference_field,sample_field
    character(:),allocatable :: input_path
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,nrank,ierr)
    if(n/=4.or.D/=2.or.base/=2) then
        if(rank==0) write(*,*) 'physical benchmark requires n=4,D=2,base=2; full independent Sz=0 evaluation required'
        call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    steps=max(0,env_int('PBC_BENCH_STEPS',20))
    nlocal=max(2,env_int('PBC_BENCH_SAMPLES',64))
    burnin=max(0,env_int('PBC_BENCH_BURNIN',30*n*n))
    stride=max(1,env_int('PBC_BENCH_STRIDE',n*n))
    seed_base=env_int('PBC_BENCH_SEED',1731)
    exact_every=max(0,env_int('PBC_BENCH_EXACT_EVERY',5))
    j222=env_real('PBC_J2',j222)
    shift=env_real('PBC_BENCH_SHIFT',1d-3)
    sr_step=env_real('PBC_BENCH_SR_STEP',0.02d0)
    sign_step=env_real('PBC_BENCH_SIGN_STEP',0.003d0)
    total_energy=env_logical('PBC_BENCH_TOTAL_ENERGY',.true.)
    force_scale=1d0
    if(total_energy) force_scale=dble(n*n)
    nparam=2*n*n*D**4
    allocate(initial(nparam),parameters(nparam),direction(nparam))
    input_path=env_string('PBC_INPUT','')
    fixture_mode=env_logical('PBC_BENCH_FIXTURE',.false.)
    if(fixture_mode) then
        if(len_trim(input_path)>0) then
            if(rank==0) write(*,*) 'FAIL choose PBC_INPUT or explicit PBC_BENCH_FIXTURE, not both'
            call MPI_Abort(MPI_COMM_WORLD,4,ierr)
        endif
        call initialize_fixture()
        input_path='<explicit deterministic fixture>'
    else
        if(len_trim(input_path)==0) then
            if(rank==0) write(*,*) 'FAIL physical benchmark requires explicit PBC_INPUT'
            call MPI_Abort(MPI_COMM_WORLD,4,ierr)
        endif
        call Tin_init()
    endif
    call tensor_to_vector(initial)
    if(.not.all(ieee_is_finite(initial))) call MPI_Abort(MPI_COMM_WORLD,4,ierr)
    initial_mask=-1
    initial_bits=0
    if(steps>0) call choose_initial_bits()
    call sr_allocate(ctx,D**4,n*n,nlocal,MPI_COMM_WORLD,status)
    call check_status(status,'sr_allocate')
    if(rank==0) then
        write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0)') '# n=',n,' D=',D,' Dc=',Dc,' ranks=',nrank,' samples_per_rank=',nlocal
        write(*,'(2A)') '# initial_input=',input_path
        write(*,'(A,L1,A,I0)') '# fixture_mode=',fixture_mode,' initial_spin_mask=',initial_mask
        write(*,'(A,I0,A,I0,A,I0,A,I0)') '# steps=',steps,' seed=',seed_base,' burnin=',burnin,' stride=',stride
        write(*,'(A,ES12.4,A,ES12.4,A,ES12.4,A,ES12.4)') &
            '# sr_step=',sr_step,' sign_step=',sign_step,' shift=',shift,' force_energy_scale=',force_scale
        write(*,'(A,I0,A,F8.4)') '# exact_every=',exact_every,' J222=',j222
        write(*,'(A)') '# exact energies use all Sz=0 states and an independently applied directional Hamiltonian'
        write(*,'(A)') '# exact_every=0 evaluates initial/final only; NA marks iterations without an exact evaluation'
        write(*,'(A)') '# iteration k exact energy describes state k; sampled energy was measured before update k (state k-1)'
        write(*,'(A)') 'algorithm,iteration,exact_energy_per_site,exact_evaluated,'// &
            'sampled_energy_before_update_per_site,total_samples,'// &
            'optimizer_wall_seconds,iteration_wall_seconds,solver_wall_seconds,exact_eval_wall_seconds,'// &
            'solver_status,solver_iterations,'// &
            'residual_norm,rhs_norm,exact_reference_error'
    endif
    do algorithm=1,2
        parameters=initial
        call vector_to_tensor(parameters)
        if(algorithm==1) then
            algorithm_name='sr'
        else
            algorithm_name='random_sign'
        endif
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
        elapsed=0d0
        if(rank==0) then
            call measure_exact(.true.)
            write(*,'(A,",",I0,",",A,",",I0,",",A,",",I0,4(",",ES14.6),2(",",I0),2(",",ES14.6),",",A)') &
                trim(algorithm_name),0,trim(exact_field),exact_flag,'NA',0, &
                0d0,0d0,0d0,exact_wall,0,0,0d0,0d0,trim(reference_field)
        endif
        do iteration=1,steps
            call MPI_Barrier(MPI_COMM_WORLD,ierr)
            iter_start=MPI_Wtime()
            ! Both algorithms restart from the same Sz=0 configuration and RNG
            ! seed at each iteration, use identical thermalization and stride,
            ! and record exactly nlocal observations on every rank.
            ! TNSP uses a Park-Miller generator: negative, nonzero seeds reset it.
            seed=-int(1_int64+modulo(int(seed_base,int64)+104729_int64*iteration+1009_int64*rank,2147483646_int64))
            call set_seed(seed)
            ctx%prepared=.false.
            call spin_destory(chain)
            chain%s=initial_bits
            chain%spin_stat=1
            call spin_init_tensor(chain)
            call get_spin_weight(chain)
            if(.not.ieee_is_finite(chain%spin_weight).or.chain%spin_weight==0d0) then
                write(*,*) 'FAIL fixed initial configuration has zero/nonfinite weight after update',iteration
                call MPI_Abort(MPI_COMM_WORLD,5,ierr)
            endif
            call get_channel(chain)
            do sweep=1,burnin
                call mc_step_sz0(chain,next)
                chain=next
                call spin_destory(next)
            enddo
            do sample=1,nlocal
                do sweep=1,stride
                    call mc_step_sz0(chain,next)
                    chain=next
                    call spin_destory(next)
                enddo
                call Heis_energy(chain)
                call get_gradient(chain)
                call store_sr_sample(ctx,sample,chain,status)
                call check_status(status,'store_sr_sample')
                ctx%energy(sample)=ctx%energy(sample)*force_scale
                ! The next accepted or rejected Markov state owns a fresh
                ! derivative cache; never reuse a previous observation's cache.
                if(allocated(chain%weight_gradient%Tt)) deallocate(chain%weight_gradient%Tt)
                chain%weight_gradient%tn_stat=0
            enddo
            call spin_destory(chain)
            t_start=MPI_Wtime()
            call sr_prepare(ctx,shift,status)
            call check_status(status,'sr_prepare')
            sample_energy=ctx%energy_mean/force_scale
            direction=0d0
            if(algorithm==1) then
                call sr_pcg(ctx,direction,1d-8,1d-12,4*nparam,result)
                call check_status(result%status,'sr_pcg')
            else
                ! Match the original random-sign rule: uniform [0,1) magnitude
                ! independently per tensor element, with sign of the force.
                ! A separately reset update seed leaves sampling seeds matched.
                if(rank==0) then
                    seed=-int(1_int64+modulo(int(seed_base,int64)+15485863_int64+104729_int64*iteration, &
                        2147483646_int64))
                    call set_seed(seed)
                    do b=1,nparam
                        scalar=randomnumber()
                        direction(b)=0d0
                        if(ctx%rhs(b)/=0d0) direction(b)=scalar*sign(1d0,ctx%rhs(b))
                    enddo
                endif
                result%status=SR_SUCCESS
                result%iterations=0
                result%rhs_norm=sqrt(sum(ctx%rhs*ctx%rhs))
                result%residual_norm=0d0
            endif
            solve_wall=MPI_Wtime()-t_start
            call MPI_Allreduce(MPI_IN_PLACE,solve_wall,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
            if(rank==0) then
                scalar=sr_step
                if(algorithm==2) scalar=sign_step
                call apply_sr_update(direction,scalar,status)
                call check_status(status,'apply_sr_update')
                call tensor_to_vector(parameters)
                if(.not.all(ieee_is_finite(parameters))) call MPI_Abort(MPI_COMM_WORLD,2,ierr)
            endif
            call MPI_Bcast(parameters,nparam,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
            call vector_to_tensor(parameters)
            iter_wall=MPI_Wtime()-iter_start
            call MPI_Allreduce(MPI_IN_PLACE,iter_wall,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
            elapsed=elapsed+iter_wall
            if(rank==0) then
                evaluate_exact=iteration==steps
                if(exact_every>0) evaluate_exact=evaluate_exact.or.mod(iteration,exact_every)==0
                call measure_exact(evaluate_exact)
                write(sample_field,'(ES22.14)') sample_energy
                write(*,'(A,",",I0,",",A,",",I0,",",A,",",I0,4(",",ES14.6),2(",",I0),2(",",ES14.6),",",A)') &
                    trim(algorithm_name),iteration,trim(exact_field),exact_flag,trim(sample_field),iteration*nlocal*nrank, &
                    elapsed,iter_wall,solve_wall,exact_wall,result%status,result%iterations, &
                    result%residual_norm,result%rhs_norm,trim(reference_field)
            endif
        enddo
    enddo
    call MPI_Finalize(ierr)
contains
    subroutine choose_initial_bits()
        real(8),allocatable :: psi(:)
        real(8) :: scale,check_error
        integer :: count
        if(rank==0) then
            allocate(psi(0:2**(n*n)-1))
            call enumerate_sz0_amplitudes(psi,count,check_error)
            scale=maxval(abs(psi))
            if(count/=12870.or..not.all(ieee_is_finite(psi)).or.scale<=0d0.or.check_error>2d-10) then
                write(*,*) 'FAIL cannot choose supported initial configuration',count,scale,check_error
                call MPI_Abort(MPI_COMM_WORLD,5,ierr)
            endif
            initial_mask=maxloc(abs(psi),dim=1)-1
            call configuration_from_mask(initial_mask,initial_bits)
            deallocate(psi)
        endif
        call MPI_Bcast(initial_mask,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
        call MPI_Bcast(initial_bits,n*n,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    end subroutine

    subroutine measure_exact(evaluate)
        logical,intent(in) :: evaluate
        real(8) :: started
        exact_flag=0
        exact_wall=0d0
        exact_field='NA'
        reference_field='NA'
        if(.not.evaluate) return
        started=MPI_Wtime()
        call exact_sz0_energy(exact_energy,norm,nstates,reference_error)
        exact_wall=MPI_Wtime()-started
        if(nstates/=12870.or..not.ieee_is_finite(exact_energy).or..not.ieee_is_finite(norm) &
            .or.norm<=0d0.or.reference_error>2d-10) then
            write(*,*) 'FAIL independent exact energy/reference check',nstates,exact_energy,norm,reference_error
            call MPI_Abort(MPI_COMM_WORLD,3,ierr)
        endif
        exact_flag=1
        write(exact_field,'(ES22.14)') exact_energy
        write(reference_field,'(ES14.6)') reference_error
    end subroutine

    subroutine check_status(code,where)
        integer,intent(in) :: code
        character(*),intent(in) :: where
        if(code/=SR_SUCCESS.and.code/=SR_ZERO_RHS) then
            write(*,'(A,I0,3A,I0)') 'FAIL rank=',rank,' ',where,' status=',code
            call MPI_Abort(MPI_COMM_WORLD,code+10,ierr)
        endif
    end subroutine
end program
