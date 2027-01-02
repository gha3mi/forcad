!> Command-line options shared by all three benchmark reports.
module plot_cli
    use, intrinsic :: iso_fortran_env, only: error_unit, int64, iostat_end
    implicit none(type, external)
    private
    public :: fail, parse_cli, ensure_dir, input_t

    type :: input_t
        character(:), allocatable :: path, stages
    end type input_t

contains
    subroutine fail(msg)
        character(*), intent(in) :: msg
        write (error_unit, "(a)") "Error: "//trim(msg)
        stop 1
    end subroutine fail

    subroutine show_help()
        print "(a)", &
            "ForCAD | Benchmark comparison", &
            "", &
            "Usage", &
            "  plot-benchmark COMPONENT [OPTIONS] [CSV ...]", &
            "  COMPONENT            core, render or studio", &
            "  CSV                  Matching runs, one per compiler build.", &
            "                       Defaults to timing files in build/benchmark/COMPONENT/.", &
            "", &
            "Studio only", &
            "  Use navigation timings or explicit --interactions CSV files in a single figure.", &
            "  --stages FILE        Pair a profile with the preceding timing CSV.", &
            "  --case VIEW          fit, close or all (default).", &
            "  --action ACTION      orbit, zoom or all (default).", &
            "", &
            "Output", &
            "  -o, --output DIR     Directory for comparison.svg or comparison.png.", &
            "                       Defaults to build/benchmark/COMPONENT/.", &
            "  --format FORMAT      svg (default) or png.", &
            "  -h, --help           Show this help and exit.", &
            "", &
            "Examples", &
            "  plot-benchmark core", &
            "  plot-benchmark render gnu.csv intel.csv --format png", &
            "  plot-benchmark studio interactions.csv --case fit", &
            "  plot-benchmark studio gnu.csv --stages gnu-stages.csv --case close"
    end subroutine show_help

    subroutine parse_cli(files, output, format, view, action, component)
        type(input_t), allocatable, intent(out) :: files(:)
        character(:), allocatable, intent(out) :: output, format, view, action, component
        character(:), allocatable :: arg, key, default_dir
        integer :: i, n, length
        type(input_t), allocatable :: args(:)

        format = "svg"
        action = "all"
        view = "all"
        allocate (args(command_argument_count()))
        n = 0
        key = ""
        if (size(args) == 0) call fail("Choose core, render or studio (see --help)")
        do i = 1, size(args)
            call get_command_argument(i, length=length)
            if (allocated(arg)) deallocate (arg)
            allocate (character(length) :: arg)
            call get_command_argument(i, arg(:))
            if (length == 0) call fail("Empty argument")
            if (i == 1 .and. arg /= "--help" .and. arg /= "-h") then
                select case (arg)
                case ("core", "render", "studio")
                    component = arg
                    default_dir = "build/benchmark/"//component
                    output = default_dir
                case default
                    call fail("Choose core, render or studio (see --help)")
                end select
                cycle
            end if
            if (len(key) > 0) then
                if (arg(1:1) == "-") call fail("Missing value for "//key)
                select case (key)
                case ("-o", "--output")
                    output = arg
                case ("--format")
                    if (arg /= "svg" .and. arg /= "png") call fail("Choose svg or png")
                    format = arg
                case ("--case")
                    if (arg /= "fit" .and. arg /= "close" .and. arg /= "all") call fail("Choose fit, close or all")
                    view = arg
                case ("--action")
                    if (arg /= "orbit" .and. arg /= "zoom" .and. arg /= "all") call fail("Choose orbit, zoom or all")
                    action = arg
                case ("--stages")
                    if (n == 0) call fail("Place --stages FILE after its frame CSV")
                    if (len(args(n)%stages) > 0) call fail("Only one stage CSV per frame CSV")
                    args(n)%stages = arg
                case default
                    call fail("Unknown option "//key)
                end select
                key = ""
                cycle
            end if
            select case (arg)
            case ("-h", "--help")
                call show_help()
                stop
            case ("--case", "--action", "--stages")
                if (component /= "studio") call fail(arg//" is only available for Studio")
                key = arg
            case ("-o", "--output", "--format")
                key = arg
            case default
                if (index(arg, "--output=") == 1) then
                    output = arg(10:)
                else if (arg(1:1) == "-") then
                    call fail("Unknown option "//arg)
                else
                    n = n + 1
                    args(n) = input_t(arg, "")
                end if
            end select
        end do
        if (len(key) > 0) call fail("Missing value for "//key)
        if (len_trim(output) == 0) call fail("Missing output directory")
        if (n == 0) then
            call discover_inputs(files, default_dir, component)
        else
            files = args(:n)
        end if
    end subroutine parse_cli

    subroutine discover_inputs(files, default_dir, component)
        type(input_t), allocatable, intent(out) :: files(:)
        character(*), intent(in) :: default_dir, component
        character(:), allocatable :: missing
        character(48) :: os, scratch
        character(4096) :: name
        character(16384) :: header
        character(:), allocatable :: listing, command, path
        integer(int64) :: tick
        integer :: unit, source, io, status

        ! Fortran has no directory iterator. Only the fixed directory and a
        ! numeric scratch name go to the shell. Read filenames as data.
        missing = "No timing CSVs in "//default_dir//". Run benchmark-"//component//" first."
        call system_clock(tick)
        write (scratch, '(".plot-benchmark-",i0)') tick
        listing = default_dir//"/"//trim(scratch)
        open (newunit=unit, file=listing, status="new", action="write", iostat=io)
        if (io /= 0) call fail("Cannot access "//default_dir//". Check directory permissions.")
        close (unit)
        call get_environment_variable("OS", os)
        if (os == "Windows_NT") then
            command = "dir /b /on /a:-d *.csv 2>nul"
        else
            command = 'find . -maxdepth 1 -type f -iname "*.csv" | LC_ALL=C sort'
        end if
        call execute_command_line('cd "'//default_dir//'" && '//command//" > "//trim(scratch), exitstat=status, cmdstat=io)
        if (io /= 0) status = -1
        open (newunit=unit, file=listing, status="old", action="read", iostat=io)
        if (io /= 0) call fail("Cannot read directory listing for "//default_dir)
        if (status /= 0) then
            close (unit, status="delete")
            if (os == "Windows_NT" .and. status == 1) call fail(missing)
            call fail("Cannot list CSV files in "//default_dir)
        end if
        allocate (files(0))
        do
            read (unit, "(a)", iostat=io) name
            if (io /= 0) exit
            if (name(:2) == "./") name = name(3:)
            if (len_trim(name) == 0 .or. index(name, "/") /= 0) cycle
            path = default_dir//"/"//trim(name)
            open (newunit=source, file=path, status="old", action="read", iostat=io)
            if (io /= 0) then
                close (unit, status="delete")
                call fail("Cannot read "//path)
            end if
            read (source, "(a)", iostat=io) header
            close (source)
            if (io == iostat_end) cycle
            if (io /= 0) then
                close (unit, status="delete")
                call fail("Cannot read header from "//path)
            end if
            ! Ignore stage profiles and unrelated CSVs. The regular reader
            ! still validates each frame, configuration and compiler build.
            select case (component)
            case ("core")
                if (index(header, "units_per_second") == 0) cycle
            case ("render")
                if (index(header, "area_samples") == 0 .or. index(header, "quads") == 0) cycle
            case default
                if (index(header, "studio_version") == 0 .or. index(header, "elapsed_ms") == 0) cycle
            end select
            files = [files, input_t(path, "")]
        end do
        close (unit, status="delete")
        if (io /= iostat_end) call fail("Cannot read directory listing for "//default_dir)
        if (size(files) == 0) call fail(missing)
    end subroutine discover_inputs

    subroutine ensure_dir(dir)
        character(*), intent(in) :: dir
        integer :: status
        character(32) :: os
        logical :: exists

        inquire (file=dir, exist=exists)
        if (exists) return
        call get_environment_variable("OS", os)
        if (scan(dir, achar(10)//achar(13)//'"') > 0) call fail("Invalid output directory")
        if (os == "Windows_NT") then
            if (scan(dir, "%!") > 0) call fail("Invalid output directory")
            call execute_command_line('mkdir "'//dir//'"', exitstat=status)
        else
            if (index(dir, "'") > 0) call fail("Choose an output path without apostrophes")
            call execute_command_line("mkdir -p -- '"//dir//"'", exitstat=status)
        end if
        if (status /= 0) call fail("Cannot create output directory "//dir)
    end subroutine ensure_dir
end module plot_cli
