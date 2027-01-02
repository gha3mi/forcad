!> Command-line and CSV helpers used outside the timed regions.
module benchmark_io
    use, intrinsic :: iso_fortran_env, only: compiler_version
    implicit none(type, external)
    private
    public :: argument, quoted, benchmark_arguments, default_csv

contains

    function argument(i) result(text)
        integer, intent(in) :: i
        character(:), allocatable :: text
        integer :: n, status

        call get_command_argument(i, length=n, status=status)
        if (status /= 0 .or. n == 0) error stop "Missing argument"
        allocate (character(n) :: text)
        call get_command_argument(i, text(:), status=status)
        if (status /= 0) error stop "Cannot read argument"
    end function argument

    function quoted(text) result(field)
        character(*), intent(in) :: text
        character(:), allocatable :: field
        integer :: i, j, n

        n = len_trim(text)
        allocate (character(n + 2 + count([(text(i:i) == '"', i=1,n)])) :: field)
        field(1:1) = '"'
        j = 1
        do i = 1, n
            j = j + 1
            field(j:j) = text(i:i)
            if (text(i:i) /= '"') cycle
            j = j + 1
            field(j:j) = '"'
        end do
        field(j+1:j+1) = '"'
    end function quoted

    ! Exclude private and machine-specific paths from the command printed in the figure.
    function benchmark_arguments() result(args)
        character(:), allocatable :: args, token
        integer :: i

        args = ""
        i = 1
        do while (i <= command_argument_count())
            token = argument(i)
            i = i + 1
            select case (token)
            case ("--project", "--csv", "--stages", "--capture", "--trace", "--interactions", "--counters", "--raw", "--geometry")
                i = i + 1
                cycle
            case ("--environment", "--reference", "--denoised")
                token = token // ' "$' // token(3:) // '"'
                i = i + 1
            case ("--hdr")
                if (i <= command_argument_count()) then
                    if (index(argument(i), "--") /= 1) then
                        i = i + 1
                        cycle
                    end if
                end if
            case default
                continue
            end select
            if (len(args) > 0) args = args // " "
            args = args // token
        end do
    end function benchmark_arguments

    function default_csv(component, geometry) result(path)
        character(*), optional, intent(in) :: geometry
        character(*), intent(in) :: component
        character(:), allocatable :: path, description, stem, directory
        character(32) :: os
        integer :: i, code, status

        select case (component)
        case ("core", "render", "studio")
            directory = "build/benchmark/" // component
        case default
            error stop "Unknown benchmark component"
        end select
        call get_environment_variable("OS", os)
        if (os == "Windows_NT") then
            call execute_command_line('if not exist "' // directory // '" mkdir "' // directory // '"', &
                                      exitstat=code, cmdstat=status)
        else
            call execute_command_line("mkdir -p " // directory, exitstat=code, cmdstat=status)
        end if
        if (status /= 0) error stop "Cannot launch directory creation"
        if (code /= 0) error stop "Cannot create benchmark output directory"
        description = compiler_version()
        do i = 1, len(description)
            if (description(i:i) >= "A" .and. description(i:i) <= "Z") description(i:i) = achar(iachar(description(i:i)) + 32)
        end do
        stem = description(:verify(description // " ", "abcdefghijklmnopqrstuvwxyz0123456789_-") - 1)
        select case (stem)
        case ("gcc", "gfortran")
            stem = "gnu"
        case ("ifx", "ifort")
            stem = "intel"
        case ("nvfortran", "nvidia")
            stem = "nvhpc"
        case ("flang")
            if (index(description, "nvidia") > 0) stem = "nvhpc"
        case ("")
            stem = "compiler"
        case default
            continue
        end select
        if (present(geometry)) then
            if (geometry == "nurbs" .or. (component == "render" .and. geometry /= "native")) then
                stem = stem//"-"//trim(geometry)
            end if
        end if
        path = directory // "/" // stem // ".csv"
    end function default_csv

end module benchmark_io
