!> Build and OpenMP metadata for benchmark results.
module benchmark_metadata
    implicit none(type, external)
    private
    public :: forcad_version, omp_threads, compiler_flags, input_id

contains

    function forcad_version() result(version)
        character(:), allocatable :: version
#ifdef __GFORTRAN__
        version = "&
            &FORCAD_RELEASE_VERSION"
#else
#define BENCH_STRINGIFY_VALUE(x) #x
#define BENCH_STRINGIFY(x) BENCH_STRINGIFY_VALUE(x)
        version = BENCH_STRINGIFY(FORCAD_RELEASE_VERSION)
#endif
    end function forcad_version

    ! Keep switches with their values, omitting paths such as module and include directories.
    function compiler_flags() result(flags)
        use, intrinsic :: iso_fortran_env, only: compiler_options
        character(:), allocatable :: flags, options
        character(2) :: separator
        integer :: first, last

        options = trim(adjustl(compiler_options()))
        flags = ""
        if (len(options) == 0) return
        separator = merge(" /", " -", options(1:1) == "/" .and. index(options, " -") == 0)
        first = 1
        do while (first <= len(options))
            last = index(options(first:), separator) + first - 2
            if (last < first) last = len(options)
            if (options(first:first) == separator(2:2) .and. scan(options(first+1:last), "/"//achar(92)) == 0) then
                flags = flags//" "//trim(options(first:last))
            end if
            first = last + 2
        end do
        flags = trim(adjustl(flags))
    end function compiler_flags

    function omp_threads() result(value)
        character(:), allocatable :: value
        integer :: n, status

        call get_environment_variable("OMP_NUM_THREADS", length=n)
        if (n > 0) then
            allocate (character(n) :: value)
            call get_environment_variable("OMP_NUM_THREADS", value(:), status=status)
            if (status == 0) return
        end if
        value = "runtime-default"
    end function omp_threads

    ! Pair the byte count with two modular checksums of the staged data.
    ! Process bounded chunks before loading a benchmark input, never inside a timing.
    function input_id(path) result(id)
        use, intrinsic :: iso_fortran_env, only: int64
        character(*), intent(in) :: path
        character(32) :: id
        character(32768) :: block
        integer :: file, io, n, i
        integer(int64) :: bytes, left, a, b

        id = ""
        open (newunit=file, file=path, status="old", access="stream", form="unformatted", action="read", &
              iostat=io)
        if (io /= 0) return
        inquire (unit=file, size=bytes, iostat=io)
        if (io /= 0) then
            close (file)
            return
        end if
        left = bytes
        a = 0
        b = 0
        do while (left > 0)
            n = int(min(left, len(block, kind=int64)))
            read (file, iostat=io) block(:n)
            if (io /= 0) exit
            do i = 1, n
                a = modulo(a*257 + iachar(block(i:i)), 2147483647_int64)
                b = modulo(b*263 + iachar(block(i:i)), 2147483629_int64)
            end do
            left = left - n
        end do
        close (file)
        if (io == 0) write (id, "(z16.16,z8.8,z8.8)") bytes, a, b
    end function input_id

end module benchmark_metadata
