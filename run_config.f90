module run_config
    use iso_fortran_env, only: real64, int64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: env_int, env_real, env_logical, env_string, seed_for_rank
contains
    function env_string(name, default) result(value)
        character(*), intent(in) :: name, default
        character(:), allocatable :: value
        integer :: length, status
        call get_environment_variable(name, length=length, status=status)
        if (status /= 0 .or. length == 0) then
            value = default
        else
            allocate(character(length) :: value)
            call get_environment_variable(name, value, status=status)
            if (status /= 0) call bad_value(name)
        endif
    end function

    integer function env_int(name, default) result(value)
        character(*), intent(in) :: name
        integer, intent(in) :: default
        character(:), allocatable :: buffer
        integer :: status
        buffer = env_string(name, '')
        value = default
        if (len_trim(buffer) == 0) return
        read(buffer, *, iostat=status) value
        if (status /= 0) call bad_value(name)
    end function

    real(real64) function env_real(name, default) result(value)
        character(*), intent(in) :: name
        real(real64), intent(in) :: default
        character(:), allocatable :: buffer
        integer :: status
        buffer = env_string(name, '')
        value = default
        if (len_trim(buffer) == 0) return
        read(buffer, *, iostat=status) value
        if (status /= 0) call bad_value(name)
        if (.not. ieee_is_finite(value)) call bad_value(name)
    end function

    logical function env_logical(name, default) result(value)
        character(*), intent(in) :: name
        logical, intent(in) :: default
        character(:), allocatable :: buffer
        integer :: i, c
        buffer = trim(adjustl(env_string(name, '')))
        do i=1,len(buffer)
            c=iachar(buffer(i:i))
            if (c>=65 .and. c<=90) buffer(i:i)=achar(c+32)
        enddo
        select case(buffer)
        case(''); value=default
        case('1','true','yes','on'); value=.true.
        case('0','false','no','off'); value=.false.
        case default; call bad_value(name)
        end select
    end function

    integer function seed_for_rank(rank) result(seed)
        integer, intent(in) :: rank
        integer(int64) :: master
        master = int(env_int('PBC_SEED', 1729), int64)
        ! TNSP's Park-Miller generator requires a negative, nonzero seed.
        seed = -int(1_int64 + modulo(master + 104729_int64*int(rank,int64), 2147483646_int64))
    end function

    subroutine bad_value(name)
        character(*), intent(in) :: name
        write(error_unit,'(a)') 'Invalid environment setting: '//name
        error stop 2
    end subroutine
end module
