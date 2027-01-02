module forcad_studio_cli
    use, intrinsic :: iso_fortran_env, only: error_unit
    use forcad_studio_labels, only: studio_product_name,studio_version
    use forcad_studio_exchange, only: studio_exchange_suffix
    use forcad_studio_ui, only: studio_default_width,studio_default_height,studio_min_width,studio_min_height,studio_min_size_message
    use forcad_studio_process_mode, only: studio_argument
    use forcad_studio_preview, only: is_preview,is_dialog_preview
    use forcad_studio_commands, only: studio_samples,isometric_view_command,front_view_command,back_view_command, &
        left_view_command,right_view_command,top_view_command,bottom_view_command
    implicit none(type,external)
    private
    public :: launch_options

    type :: launch_project
        character(:),allocatable :: path
        integer :: sample_command=0
    end type launch_project

    type :: launch_options
        integer :: width=studio_default_width,height=studio_default_height
        integer :: project_count=0,view_command=0
        logical :: fixed_size=.false.,new_project=.false.,enable_mcp=.false.,remember_workspace=.true.,viewport_only=.false.
        character(:),allocatable :: preview,screenshot
        type(launch_project),allocatable :: projects(:)
    contains
        procedure :: read => read_launch_options
    end type launch_options

contains

    subroutine read_launch_options(options)
        class(launch_options),intent(out) :: options
        character(:),allocatable :: arg,value
        integer :: i,count,sample
        logical :: positional

        count=command_argument_count()
        allocate(options%projects(count))
        options%preview=''
        positional=.false.
        i=0
        do while(i<count)
            i=i+1
            arg=studio_argument(i)
            if(positional)then
                call add_project(arg)
                cycle
            end if
            select case(arg)
            case('--')
                positional=.true.
            case('--project')
                value=next_value('a project filename')
                call add_project(value)
            case('--sample')
                value=next_value('a sample name')
                sample=findloc(studio_samples%key,value,dim=1)
                if(sample==0)sample=findloc(studio_samples%title,value,dim=1)
                if(sample==0)call usage_error('Unknown sample "'//value//'". Use --list-samples.')
                options%project_count=options%project_count+1
                options%projects(options%project_count)%sample_command=studio_samples(sample)%command
            case('--new')
                options%new_project=.true.
            case('--view')
                if(options%view_command/=0)call usage_error('Specify --view only once.')
                value=next_value('a camera orientation')
                select case(value)
                case('isometric','iso'); options%view_command=isometric_view_command
                case('front');          options%view_command=front_view_command
                case('back');           options%view_command=back_view_command
                case('left');           options%view_command=left_view_command
                case('right');          options%view_command=right_view_command
                case('top');            options%view_command=top_view_command
                case('bottom');         options%view_command=bottom_view_command
                case default
                    call usage_error('Unknown view "'//value//'". See --help for camera orientations.')
                end select
            case('--preview')
                if(len(options%preview)>0)call usage_error('Specify --preview only once.')
                options%preview=next_value('a preview name')
                if(.not.is_preview(options%preview))call usage_error('Unknown preview "'//options%preview//'". See --help previews.')
            case('--screenshot')
                if(allocated(options%screenshot))call usage_error('Specify --screenshot only once.')
                options%screenshot=next_value('an image filename')
            case('--viewport-only')
                options%viewport_only=.true.
            case('--size')
                if(options%fixed_size)call usage_error('Specify --size only once.')
                options%width=dimension('width')
                options%height=dimension('height')
                if(options%width<studio_min_width.or.options%height<studio_min_height)call usage_error(studio_min_size_message)
                options%fixed_size=.true.
            case('--mcp')
                options%enable_mcp=.true.
            case('--help','-h')
                if(i/=1.or.count>2)call usage_error('Usage: forcad-studio --help [previews|mcp]')
                call print_usage(studio_argument(2))
                stop 0,quiet=.true.
            case('--version')
                if(count/=1)call usage_error('--version takes no other arguments.')
                print '(a)',studio_product_name//' '//studio_version
                stop 0,quiet=.true.
            case('--list-samples')
                if(count/=1)call usage_error('--list-samples takes no other arguments.')
                do sample=1,size(studio_samples)
                    print '(a)',trim(studio_samples(sample)%key)//'  '//trim(studio_samples(sample)%description)
                end do
                stop 0,quiet=.true.
            case default
                if(index(arg,'-')==1)call usage_error('Unknown option "'//arg//'". See --help.')
                call add_project(arg)
            end select
        end do

        if(options%new_project.and.options%project_count>0)call usage_error('--new cannot be combined with a project or sample.')
        if(len(options%preview)>0)then
            if(options%project_count>0.or.options%new_project.or.options%view_command/=0)then
                call usage_error('--preview is a standalone preset. Use --view with a project or sample.')
            end if
        end if
        if(options%view_command/=0.and.options%project_count==0.and..not.options%new_project)then
            call usage_error('--view requires a project, --sample or --new.')
        end if
        if(options%viewport_only)then
            if(.not.allocated(options%screenshot))call usage_error('--viewport-only requires --screenshot FILE.')
            if(options%project_count==0.and..not.options%new_project)then
                if(len(options%preview)==0.or.options%preview=='home')then
                    call usage_error('Home has no viewport. Open a project or sample, or use --new.')
                end if
                if(is_dialog_preview(options%preview))call usage_error('A dialog preview has no viewport.')
            end if
        end if

        ! Interactive file launches share the same personal controls as Project > Open.
        options%remember_workspace=.not.(allocated(options%screenshot).or.options%fixed_size.or. &
            options%enable_mcp.or.len(options%preview)>0.or.options%view_command/=0)

    contains
        function next_value(expected) result(text)
            character(*),intent(in) :: expected
            character(:),allocatable :: text

            i=i+1
            text=studio_argument(i)
            if(len_trim(text)==0.or.index(text,'-')==1)call usage_error(arg//' requires '//expected//'.')
        end function next_value

        integer function dimension(label) result(number)
            character(*),intent(in) :: label
            character(:),allocatable :: text
            integer :: status

            text=next_value('WIDTH HEIGHT')
            if(verify(text,'0123456789')/=0)call usage_error('Invalid '//label//' "'//text//'". Expected a positive integer.')
            read(text,*,iostat=status)number
            if(status/=0)call usage_error('Invalid '//label//' "'//text//'".')
        end function dimension

        subroutine add_project(path)
            character(*),intent(in) :: path

            if(studio_exchange_suffix(path)/='.fcad')call usage_error('Expected a .fcad project filename, got "'//path//'".')
            options%project_count=options%project_count+1
            options%projects(options%project_count)%path=path
        end subroutine add_project
    end subroutine read_launch_options

    subroutine usage_error(message)
        character(*),intent(in) :: message

        write(error_unit,'(a)') 'forcad-studio: '//message
        stop 2,quiet=.true.
    end subroutine usage_error

    subroutine print_usage(topic)
        character(*),intent(in) :: topic

        select case(topic)
        case('')
            print '(a)', 'Usage: forcad-studio [OPTIONS] [PROJECT.fcad ...]', &
                'Start on Home, or open projects in tabs. The last project is active.', '', &
                '  --project FILE      Open a .fcad file (also accepts positional paths)', &
                '  --sample NAME       Open a bundled sample in a new tab', &
                '  --list-samples      List available sample names', &
                '  --new               Start an empty project', &
                '  --view NAME         Set the active camera: isometric, front, back, left, right, top, bottom', &
                '  --size WIDTH HEIGHT Set the window size (minimum 640 x 620)', &
                '  --screenshot FILE   Save an image and exit, e.g. chess.png', &
                '  --viewport-only     Capture just the 3D viewport', &
                '  --mcp               Enable local MCP control (see --help mcp)', &
                '  --preview NAME      Open a documentation preset (see --help previews)', &
                '  -h, --help          Show this help', &
                '  --version           Print the Studio version', '', &
                'Example: forcad-studio --sample chess --view top --viewport-only --screenshot chess.png'
        case('previews')
            print '(a)', 'Usage: forcad-studio --preview NAME [--size WIDTH HEIGHT] [--screenshot FILE]', &
                'Home or empty workspace: home, empty, units', &
                'Chess workspace: chess (default), chess-close, chess-parameters, canvas, top, wireframe,', &
                '                 clean, inspector, assistant, commands', &
                'Chess ribbon: ribbon-project, ribbon-create, ribbon-model, ribbon-parameters, ribbon-assembly, ribbon-view'
        case('mcp')
            print '(a)', 'Usage: forcad-studio --mcp [PROJECT.fcad ...]', &
                'Studio writes FORCAD_MCP_SESSION to standard error when the session is ready.', &
                'Connect a local MCP client with: forcad-studio --mcp-stdio --session DIRECTORY'
        case default
            call usage_error('Unknown help topic "'//topic//'". Use --help, --help previews or --help mcp.')
        end select
    end subroutine print_usage
end module forcad_studio_cli
