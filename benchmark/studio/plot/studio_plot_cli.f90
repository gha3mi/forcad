!> Command-line argument parsing, error exit, and directory creation helpers.
module studio_plot_cli
    use, intrinsic :: iso_fortran_env, only: error_unit
    implicit none
    private

    public :: fail, parse_cli, ensure_dir

contains

    subroutine fail(msg)
        character(len=*), intent(in) :: msg
        write(error_unit, "(a)") "Error: "//trim(msg)
        stop 1
    end subroutine fail

    subroutine parse_cli(paths, n, out_dir)
        character(len=512), intent(out) :: paths(:)
        integer, intent(out) :: n
        character(len=512), intent(out) :: out_dir
        integer :: nargs, k
        character(len=512) :: arg

        n = 0
        out_dir = "build/studio-plots"
        nargs = command_argument_count()
        k = 1
        do while (k <= nargs)
            call get_command_argument(k, arg)
            select case (trim(arg))
            case ("-h", "--help")
                write(*, "(a)") "Usage: studio_plot [-o OUTPUT_DIR] CSV [CSV ...]"
                write(*, "(a)") "Compare ForCAD Studio benchmark CSVs with fplotlib."
                stop 0
            case ("-o", "--output")
                k = k + 1
                if (k > nargs) call fail("Missing directory after "//trim(arg))
                call get_command_argument(k, out_dir)
            case default
                if (len_trim(arg) >= 9 .and. arg(1:9) == "--output=") then
                    out_dir = arg(10:)
                else if (arg(1:1) == "-") then
                    call fail("Unknown option: "//trim(arg))
                else
                    n = n + 1
                    if (n > size(paths)) call fail("Too many CSV files (max 32)")
                    paths(n) = trim(arg)
                end if
            end select
            k = k + 1
        end do
        if (n < 1) call fail("Pass at least one Studio benchmark CSV file.")
    end subroutine parse_cli

    subroutine ensure_dir(dir)
        character(len=*), intent(in) :: dir
        integer :: estat
        if (len_trim(dir) == 0 .or. trim(dir) == ".") return
        call execute_command_line('mkdir -p "'//trim(dir)//'"', exitstat=estat)
        if (estat /= 0) call fail("Cannot create output directory: "//trim(dir))
    end subroutine ensure_dir

end module studio_plot_cli
