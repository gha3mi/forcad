module forcad_studio_system_memory
    use, intrinsic :: iso_c_binding, only: c_int64_t
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none(type, external)
    private
    public :: operation_memory_budget, memory_limit_message, indexable_shape
    integer, parameter, public :: max_xyz_points=(huge(0)-mod(huge(0),3))/3

    interface
        integer(c_int64_t) function available_memory() bind(C,name='studio_available_memory')
            import c_int64_t
            implicit none(type,external)
        end function available_memory
    end interface

contains

    pure logical function indexable_shape(counts) result(fits)
        integer, intent(in) :: counts(:)
        integer :: axis, capacity

        fits=.false.
        capacity=max_xyz_points
        do axis=1,size(counts)
            if(counts(axis)<1.or.counts(axis)>capacity)return
            capacity=capacity/counts(axis)
        end do
        fits=.true.
    end function indexable_shape

    integer(int64) function operation_memory_budget() result(budget)
        integer(int64), parameter :: fallback_bytes=256_int64*1024*1024
        integer(int64) :: available

        available=available_memory()
        budget=fallback_bytes
        if(available>=0)budget=available/4
    end function operation_memory_budget
    ! Format only on rejection. Retain byte precision for small test and system budgets.
    function memory_limit_message(label,needed,budget) result(message)
        character(*),intent(in) :: label
        integer(int64),intent(in) :: needed,budget
        character(:),allocatable :: message
        character(80) :: amounts
        integer(int64),parameter :: mib=1024_int64**2

        if(budget>=mib)then
            write(amounts,'(i0,a,i0,a)')1+(needed-1)/mib,' MiB, budget ',budget/mib,' MiB.'
        else
            write(amounts,'(i0,a,i0,a)')needed,' bytes, budget ',budget,' bytes.'
        end if
        message=trim(label)//' needs '//trim(amounts)
    end function memory_limit_message
end module forcad_studio_system_memory
