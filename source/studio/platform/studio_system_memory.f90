module studio_system_memory
    use, intrinsic :: iso_c_binding, only: c_int64_t
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none(type, external)
    private
    public :: operation_memory_budget
    integer, parameter, public :: max_xyz_points=(huge(0)-mod(huge(0),3))/3

    interface
        integer(c_int64_t) function available_memory() bind(C,name='studio_available_memory')
            import c_int64_t
            implicit none(type,external)
        end function available_memory
    end interface

contains

    integer(int64) function operation_memory_budget() result(budget)
        integer(int64), parameter :: fallback_bytes=256_int64*1024*1024
        integer(int64) :: available

        available=available_memory()
        budget=fallback_bytes
        if(available>=0)budget=available/4
    end function operation_memory_budget
end module studio_system_memory
