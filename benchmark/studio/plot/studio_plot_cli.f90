!> Command-line options shared by the Studio report reader and plotter.
module studio_plot_cli
    use, intrinsic :: iso_fortran_env, only: error_unit, int64, iostat_end
    implicit none
    private
    public :: fail, parse_cli, ensure_dir, input_t

    character(*),parameter :: default_dir='build/benchmark'

    type :: input_t
        character(:),allocatable :: path,stages
    end type

contains
    subroutine fail(msg)
        character(*),intent(in) :: msg
        write(error_unit,'(a)') 'Error: '//trim(msg)
        stop 1
    end subroutine

    subroutine show_help()
        print '(a)', &
            'ForCAD Studio | Benchmark comparison', &
            'Compare matching runs of one project in a single figure.', &
            '', &
            'Usage', &
            '  studio_plot [OPTIONS] [CSV [--stages FILE] ...]', &
            '', &
            'Input', &
            '  CSV                  One or more frame timing files. With no files,', &
            '                       read Studio timing CSVs from '//default_dir//'/.', &
            '  --stages FILE        Pair a stage profile with the preceding timing CSV.', &
            '', &
            'Filters', &
            '  --case VIEW          fit, close or all (default).', &
            '  --action ACTION      orbit, zoom or all (default).', &
            '', &
            'Output', &
            '  -o, --output DIR     Directory for the comparison figure.', &
            '  --format FORMAT      svg (default) or png.', &
            '  -h, --help           Show this help and exit.', &
            '  The default output is '//default_dir//'/comparison.svg.', &
            '', &
            'Examples', &
            '  studio_plot', &
            '  studio_plot --case close --action orbit --format png -o figures', &
            '  studio_plot gnu.csv intel.csv', &
            '  studio_plot gnu.csv --stages gnu-stages.csv'
    end subroutine show_help

    subroutine parse_cli(files,output,format,view,action)
        type(input_t),allocatable,intent(out) :: files(:)
        character(:),allocatable,intent(out) :: output,format,view,action
        character(:),allocatable :: arg,key
        integer :: i,n,length
        type(input_t),allocatable :: args(:)

        output=default_dir
        format='svg'
        action='all'
        view='all'
        allocate(args(command_argument_count()))
        n=0
        key=''
        do i=1,size(args)
            call get_command_argument(i,length=length)
            if(allocated(arg))deallocate(arg)
            allocate(character(length)::arg)
            call get_command_argument(i,arg(:))
            if(length==0)call fail('Empty argument')
            if(len(key)>0)then
                if(arg(1:1)=='-')call fail('Missing value for '//key)
                select case(key)
                case('-o','--output')
                    output=arg
                case('--format')
                    if(arg/='svg'.and.arg/='png')call fail('Choose svg or png')
                    format=arg
                case('--case')
                    if(arg/='fit'.and.arg/='close'.and.arg/='all')call fail('Choose fit, close or all')
                    view=arg
                case('--action')
                    if(arg/='orbit'.and.arg/='zoom'.and.arg/='all')call fail('Choose orbit, zoom or all')
                    action=arg
                case('--stages')
                    if(n==0)call fail('Place --stages FILE after its frame CSV')
                    if(len(args(n)%stages)>0)call fail('Only one stage CSV per frame CSV')
                    args(n)%stages=arg
                case default
                    call fail('Unknown option '//key)
                end select
                key=''
                cycle
            end if
            select case(arg)
            case('-h','--help')
                call show_help()
                stop
            case('-o','--output','--format','--case','--action','--stages')
                key=arg
            case default
                if(index(arg,'--output=')==1)then
                    output=arg(10:)
                else if(arg(1:1)=='-')then
                    call fail('Unknown option '//arg)
                else
                    n=n+1
                    args(n)=input_t(arg,'')
                end if
            end select
        end do
        if(len(key)>0)call fail('Missing value for '//key)
        if(len_trim(output)==0)call fail('Missing output directory')
        if(n==0)then
            call discover_inputs(files)
        else
            files=args(:n)
        end if
    end subroutine

    subroutine discover_inputs(files)
        type(input_t),allocatable,intent(out) :: files(:)
        character(*),parameter :: missing='No Studio timing CSVs in '//default_dir//'. Run studio_benchmark first.'
        character(48) :: os,scratch
        character(4096) :: name
        character(16384) :: header
        character(:),allocatable :: listing,command,path
        integer(int64) :: tick
        integer :: unit,source,io,status

        ! Fortran has no directory iterator. Only the fixed directory and a
        ! numeric scratch name go to the shell. Read filenames as data.
        call system_clock(tick)
        write(scratch,'(".studio-plot-",i0)')tick
        listing=default_dir//'/'//trim(scratch)
        open(newunit=unit,file=listing,status='new',action='write',iostat=io)
        if(io/=0)call fail('Cannot access '//default_dir//'. Run studio_benchmark first or check directory permissions.')
        close(unit)
        call get_environment_variable('OS',os)
        if(os=='Windows_NT')then
            command='dir /b /on /a:-d *.csv 2>nul'
        else
            command='find . -maxdepth 1 -type f -iname "*.csv" | LC_ALL=C sort'
        end if
        call execute_command_line('cd "'//default_dir//'" && '//command//' > '//trim(scratch),exitstat=status,cmdstat=io)
        if(io/=0)status=-1
        open(newunit=unit,file=listing,status='old',action='read',iostat=io)
        if(io/=0)call fail('Cannot read directory listing for '//default_dir)
        if(status/=0)then
            close(unit,status='delete')
            if(os=='Windows_NT'.and.status==1)call fail(missing)
            call fail('Cannot list CSV files in '//default_dir)
        end if
        allocate(files(0))
        do
            read(unit,'(a)',iostat=io)name
            if(io/=0)exit
            if(name(:2)=='./')name=name(3:)
            if(len_trim(name)==0.or.index(name,'/')/=0)cycle
            path=default_dir//'/'//trim(name)
            open(newunit=source,file=path,status='old',action='read',iostat=io)
            if(io/=0)then
                close(unit,status='delete')
                call fail('Cannot read '//path)
            end if
            read(source,'(a)',iostat=io)header
            close(source)
            if(io==iostat_end)cycle
            if(io/=0)then
                close(unit,status='delete')
                call fail('Cannot read header from '//path)
            end if
            ! Ignore stage profiles and unrelated CSVs. The regular reader
            ! still validates each frame, configuration and compiler build.
            if(index(header,'studio_version')==0.or.index(header,'elapsed_ms')==0)cycle
            files=[files,input_t(path,'')]
        end do
        close(unit,status='delete')
        if(io/=iostat_end)call fail('Cannot read directory listing for '//default_dir)
        if(size(files)==0)call fail(missing)
    end subroutine

    subroutine ensure_dir(dir)
        character(*),intent(in) :: dir
        integer :: status
        character(32) :: os
        logical :: exists

        inquire(file=dir,exist=exists)
        if(exists)return
        call get_environment_variable('OS',os)
        if(scan(dir,achar(10)//achar(13)//'"')>0)call fail('Invalid output directory')
        if(os=='Windows_NT')then
            if(scan(dir,'%!')>0)call fail('Invalid output directory')
            call execute_command_line('mkdir "'//dir//'"',exitstat=status)
        else
            if(index(dir,"'")>0)call fail('Choose an output path without apostrophes')
            call execute_command_line("mkdir -p -- '"//dir//"'",exitstat=status)
        end if
        if(status/=0)call fail('Cannot create output directory '//dir)
    end subroutine
end module studio_plot_cli
