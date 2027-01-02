!> Parse and validate a workload once before opening a project or starting Qt.
module benchmark_studio_options
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_render, only: render_settings, frame_plan, max_ray_depth, max_area_samples, default_mapping, &
                             projection_uv, projection_uvw
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_labels, only: integer_text, number_text
    use benchmark_io, only: argument
    implicit none(type, external)
    private
    public :: integer_text, number_text, quality_settings_t

    integer, parameter, public :: default_suite_threads = 8
    integer, parameter :: single_repeats = 3, suite_repeats = 5, default_ray_depth = 2
    character(*), parameter, public :: output_folder = "build/benchmark/studio"

    type, public :: benchmark_options
        character(:), allocatable :: project, filter, csv, interactions, capture, stages, stress, light, panorama, suite, counts
        character(5) :: geometry = "quads"
        type(quality_settings_t) :: quality
        type(render_settings) :: trace_settings
        type(frame_plan) :: motion
        integer :: repeats = single_repeats, projection = -1, source_count = 0, area_samples = 0, reflection = 0, &
                   transmission = 0, ray_depth = default_ray_depth, reconstruction = 0
        logical :: shadows = .false., field = .false., patch_local = .false., hdr = .false., perspective = .false., &
                 sky = .false., detail = .false., closed = .false., render = .false., meshes = .false., meshes_only = .false., &
                   results = .false., listing = .false., tracing = .false., rebuild_coverage = .false.
    contains
        procedure :: read => read_options
    end type benchmark_options

contains

    subroutine show_help()
        use forcad_render, only: raster_sample_counts
        type(quality_settings_t) :: defaults
        character(:), allocatable :: samples
        integer :: i

        samples = integer_text(raster_sample_counts(1))
        do i = 2, size(raster_sample_counts)
            samples = samples//", "//integer_text(raster_sample_counts(i))
        end do
        print "(a)", &
            "ForCAD Studio | Viewport benchmark", &
            "Measure orbit and zoom on a temporary copy of a project.", &
            "", &
            "Usage", &
            "  benchmark-studio --project FILE [--suite LIST] [OPTIONS]", &
            "  benchmark-studio --results --interactions FILE [--repeat N] [--case VIEW]", &
            "  benchmark-studio --list [--suite LIST] [--threads LIST]", &
            "", &
            "Run settings", &
            "  --project FILE       Input .fcad file for viewport and suite runs.", &
            "  --geometry MODE      CAD ray queries and Trace use quads (default) or nurbs.", &
            "  --case VIEW          fit (whole scene), close (zoomed) or all (default).", &
            "  --repeat N           Passes after warm-up ("//integer_text(single_repeats)// &
            " for one run, "//integer_text(suite_repeats)//" per suite case).", &
            "  --refinement-mib N   Limit adaptive grid sizing to N MiB (0 uses available memory).", &
            "  --environment FILE   Use a Radiance .hdr panorama in a single run or", &
            "                       include the panorama case in lighting tests.", &
            "  --list               List configuration IDs without opening a project.", &
            "  -h, --help           Show this help and exit.", &
            "", &
            "Suites", &
            "  --suite LIST         Run all or a comma-separated mix of groups and IDs.", &
            "                       Choose from display, quality, aa, spacing, tolerance,", &
            "                       texture, lighting, rays, depth, scaling, stress.", &
            "  --threads LIST       Extra thread counts for scaling, e.g. 1,2,4.", &
            "                       Defaults to powers of two below the reference count.", &
            "  OMP_NUM_THREADS      Reference thread count (default "//integer_text(default_suite_threads)// &
            " for suites).", &
            "", &
            "Output", &
            "  --csv FILE           Frame timings (default "//output_folder//"/<compiler>.csv).", &
            "  --stages FILE        Stage timings. Suites profile each case separately.", &
            "                       For a single run, add --csv to save both files.", &
            "  Use new filenames. Existing CSVs are never overwritten.", &
            "", &
            "Single run (omit --suite for the options below)", &
            "  Geometry uses basic shading by default. Texture, lighting and ray", &
            "  effects enable rendering automatically.", &
            "  --results            Time simulation and playback on a generated plate.", &
            "  --interactions FILE  Time hover, selection and guide updates instead of navigation.", &
            "                       Rep 0 records the first pass. Add --trace FILE to test Trace.", &
            "  --rebuild-coverage   Drop cached depth before each idle interaction pass.", &
            "  --render             Use project materials and lighting.", &
            "  --meshes             Overlay visible meshes on geometry.", &
            "  --meshes-only        Show only visible meshes.", &
            "  --perspective        Use a perspective camera.", &
            "  --stress NAME        Flight path (flight), clipping (near), translucent", &
            "                       layers (overlap), uneven patches (uneven) or a dense", &
            "                       mesh cut (section). Fixtures exist only in memory.", &
            "  --capture DIR        Save warm-up PNGs and pick IDs in a new directory.", &
            "", &
            "Progressive stills (single run, separate CSV from viewport timings)", &
            "  --trace FILE         Time Studio Trace from start to final update.", &
            "  --frames N           Export N orbit frames per repeat, including warm-up. Requires --capture.", &
            "  --fps N --orbit N    Frame rate and sweep in degrees (default 24 and 90).", &
            "  --filter N           Raw (0), spatial (1), temporal orbit (2).", &
            "  --spp N              Samples per pixel (default 4).", &
            "  --bounces N          Diffuse bounces (default 1).", &
            "  --seed N             Sequence seed (default 192).", &
            "                       With --capture, save the warm-up still as HDR.", &
            "", &
            "Sampling", &
            "  --spacing PX         Target point spacing (default "//number_text(defaults%spacing)//" px).", &
            "  --tolerance PX       Curvature tolerance (default "//number_text(defaults%tolerance)//" px).", &
            "  --aa N               Choose "//samples//" samples per pixel.", &
            "                       Defaults to "//integer_text(defaults%samples)//" for geometry and "// &
            integer_text(defaults%render_samples)//" for rendering.", &
            "  --no-adaptive        Disable curvature-based refinement.", &
            "  --auto-fps FPS       Adjust detail during navigation to target this rate.", &
            "", &
            "Textures", &
            "  --texture MODE       uv, planar, cylindrical, spherical, box, triplanar", &
            "                       or uvw (volume field).", &
            "  --patch-local        Anchor spatial mapping to each patch (excludes uv, uvw).", &
            "  --field              Generate a procedural texture (uv by default).", &
            "  --detail             Add surface detail, anisotropy and clearcoat.", &
            "", &
            "Lighting and shadows", &
            "  --light TYPE         Set the benchmark light to camera or point.", &
            "  --lights N           Add N point lights with fixed total intensity.", &
            "  --hdr                Resolve shading in linear light.", &
            "  --sky                Use a procedural sky. Incompatible with --environment.", &
            "  --shadows            Enable cast shadows. Adds one light if needed.", &
            "  --area-samples N     Enable disk shadows with 1 to "//integer_text(max_area_samples)// &
            " samples.", &
            "", &
            "Ray tracing", &
            "  --reflection PCT     Reflection strength (1 to 100 percent).", &
            "  --transmission PCT   Transmission strength (1 to 100 percent).", &
            "  --closed             Apply --transmission to closed volumes only.", &
            "  --ray-depth N        Maximum ray depth (1 to "//integer_text(max_ray_depth)// &
            ", default "//integer_text(default_ray_depth)//").", &
            "", &
            "Examples", &
            "  benchmark-studio --list --suite display,scaling", &
            "  benchmark-studio --project examples/studio/chess.fcad --suite all", &
            "  benchmark-studio --project model.fcad --suite display,reflection-3", &
            "  benchmark-studio --project model.fcad --case close --render --aa 4"
    end subroutine show_help

    subroutine read_options(self)
        class(benchmark_options), intent(out) :: self
        integer :: i, io, n
        character(:), allocatable :: key, value

        logical :: specific, explicit_repeat, trace_parameters, explicit_depth, requires_project

        requires_project = .false.
        explicit_depth = .false.
        trace_parameters = .false.
        self%motion = frame_plan(rotation=acos(-1.0_dp)/2)
        self%trace_settings = render_settings(samples=4, bounces=1, seed=192)
        specific = .false.
        explicit_repeat = .false.
        self%stress = ""
        self%suite = ""
        self%counts = ""
        self%project = ""
        self%filter = "all"
        self%light = ""
        self%panorama = ""
        self%csv = ""
        self%stages = ""
        self%interactions = ""
        self%capture = ""
        i = 1
        do while (i <= command_argument_count())
            key = argument(i)
            select case (key)
            case ("-h", "--help")
                call show_help()
                stop
            case ("--results")
                self%results = .true.
                i = i + 1
                cycle
            case ("--list")
                self%listing = .true.
                i = i + 1
                cycle
            case ("--geometry", "--suite", "--refinement-mib", "--threads", "--project", "--case", "--repeat", &
                  "--environment", "--csv", "--stages")
                ! Common selection and output options.
            case default
                specific = .true.
            end select
            select case (key)
            case ("--interactions", "--repeat", "--case")
                ! Also supported on the generated result fixture.
            case default
                requires_project = .true.
            end select
            if (key == "--rebuild-coverage") then
                self%rebuild_coverage = .true.
                i = i + 1
                cycle
            end if
            if (key == "--render" .or. key == "--meshes" .or. key == "--meshes-only") then
                if (key == "--render") then
                    self%render = .true.
                else
                    if (self%meshes .and. (self%meshes_only .neqv. (key == "--meshes-only"))) then
                        error stop "Choose --meshes or --meshes-only"
                    end if
                    self%meshes = .true.
                    self%meshes_only = key == "--meshes-only"
                end if
                i = i + 1
                cycle
            end if

            if (key == "--no-adaptive") then
                self%quality%adaptive = .false.
                i = i + 1
                cycle
            end if
            if (key == "--shadows" .or. key == "--sky" .or. key == "--detail" .or. key == "--closed") then
                if (key == "--closed") self%closed = .true.
                if (key == "--detail") self%detail = .true.
                if (key == "--sky") self%sky = .true.
                if (key == "--shadows") self%shadows = .true.
                i = i + 1
                cycle
            end if
            if (key == "--field" .or. key == "--patch-local" .or. key == "--hdr" .or. key == "--perspective") then
                if (key == "--perspective") self%perspective = .true.
                if (key == "--hdr") self%hdr = .true.
                if (key == "--field") self%field = .true.
                if (key == "--patch-local") self%patch_local = .true.
                i = i + 1
                cycle
            end if
            if (i == command_argument_count()) error stop "Missing value for "//key
            value = argument(i + 1)
            if (len(value) == 0 .or. index(value, "--") == 1) error stop "Missing value for "//key
            select case (key)
            case ("--interactions")
                if (len(self%interactions) > 0) error stop "Choose one --interactions file"
                self%interactions = value
            case ("--stress")
                if (len(self%stress) > 0) error stop "Choose one stress case"
                select case (value)
                case ("flight", "near", "overlap", "uneven", "section")
                    self%stress = value
                case default
                    error stop "Expected --stress flight, near, overlap, uneven or section"
                end select
            case ("--refinement-mib")
                if (verify(value, "0123456789") /= 0) error stop "Expected a whole number of MiB"
                read (value, *, iostat=io) self%quality%refinement_mib
                if (io /= 0) error stop "Invalid refinement budget"
            case ("--spacing", "--tolerance", "--auto-fps", "--aa")
                if (verify(value, "0123456789.eE+-") /= 0) error stop "Expected a numeric quality setting"
                select case (key)
                case ("--spacing")
                    read (value, *, iostat=io) self%quality%spacing
                case ("--tolerance")
                    read (value, *, iostat=io) self%quality%tolerance
                case ("--auto-fps")
                    read (value, *, iostat=io) self%quality%target_fps
                    self%quality%auto_fps = .true.
                case default ! --aa
                    read (value, *, iostat=io) self%quality%samples
                    if (io == 0) self%quality%render_samples = self%quality%samples
                end select
                if (io /= 0) error stop "Invalid numeric quality setting"
                if (.not. self%quality%valid()) error stop "Invalid quality setting (see --help)"
            case ("--reflection", "--transmission", "--ray-depth")
                if (verify(value, "0123456789") /= 0) error stop "Expected an integer optical setting"
                read (value, *, iostat=io) n
                if (io /= 0) error stop "Invalid optical setting"
                if (n < 1 .or. n > 100) error stop "Choose a positive percentage or valid ray depth"
                if (key == "--ray-depth" .and. n > max_ray_depth) error stop "Ray depth exceeds the renderer limit"
                if (key == "--ray-depth") then
                    explicit_depth = .true.
                    self%ray_depth = n
                end if
                if (key == "--reflection") self%reflection = n
                if (key == "--transmission") self%transmission = n
            case ("--environment")
                self%panorama = value
            case ("--project")
                self%project = value
            case ("--area-samples")
                if (verify(value, "0123456789") /= 0) error stop "Invalid disk sample count"
                read (value, *, iostat=io) self%area_samples
                if (io /= 0) error stop "Invalid sample count"
                if (self%area_samples < 1 .or. self%area_samples > max_area_samples) then
                    error stop "Invalid disk sample count"
                end if
                self%shadows = .true.
            case ("--lights")
                if (verify(value, "0123456789") /= 0) error stop "Expected a positive source count"
                read (value, *, iostat=io) self%source_count
                if (io /= 0) error stop "Invalid source count"
                if (self%source_count < 1) error stop "Expected a positive source count"
            case ("--light")
                if (value /= "camera" .and. value /= "point") error stop "Expected camera or point"
                self%light = value
            case ("--texture")
                self%projection = default_mapping%projection_code(value)
                if (self%projection < 0) then
                    error stop "Expected uv, planar, cylindrical, spherical, box, triplanar or uvw"
                end if
            case ("--case")
                if (value /= "all" .and. value /= "fit" .and. value /= "close") error stop "Expected all, fit or close"
                self%filter = value
            case ("--geometry")
                if (value /= "quads" .and. value /= "nurbs") error stop "Expected quads or nurbs"
                self%geometry = value
            case ("--suite")
                self%suite = value
            case ("--threads")
                self%counts = value
            case ("--repeat")
                explicit_repeat = .true.
                if (verify(value, "0123456789") /= 0) error stop "Expected a positive repeat count"
                read (value, *, iostat=io) self%repeats
                if (io /= 0) error stop "Invalid repeat count"
                if (self%repeats < 1) error stop "Expected a positive repeat count"
            case ("--trace", "--csv")
                if (len(self%csv) > 0) error stop "Choose one of --csv or --trace"
                self%tracing = key == "--trace"
                self%csv = value
            case ("--spp", "--bounces", "--seed", "--frames", "--fps", "--orbit", "--filter")
                if (verify(value, "0123456789") /= 0) error stop "Expected an integer Trace setting"
                read (value, *, iostat=io) n
                if (io /= 0) error stop "Invalid Trace setting"
                if (key == "--spp") self%trace_settings%samples = n
                if (key == "--bounces") self%trace_settings%bounces = n
                if (key == "--seed") self%trace_settings%seed = n
                if (key == "--frames") self%motion%frames = n
                if (key == "--fps") self%motion%numerator = n
                if (key == "--orbit") self%motion%rotation = n*(acos(-1.0_dp)/180)
                if (key == "--filter") self%reconstruction = n
                trace_parameters = .true.
            case ("--stages")
                self%stages = value
            case ("--capture")
                self%capture = value
            case default
                error stop "Unknown option (see --help)"
            end select
            i = i + 2
        end do
        if (self%results) then
            if (requires_project .or. self%listing .or. len(self%interactions) == 0) then
                error stop "Use --results --interactions FILE with optional --repeat and --case"
            end if
            self%meshes = .true.
            self%meshes_only = .true.
            return
        end if
        if (.not. self%listing .and. len_trim(self%project) == 0) then
            error stop "Specify a project with --project FILE.fcad."
        end if
        if (self%listing .and. len(self%suite) == 0) self%suite = "all"
        if (len(self%suite) > 0) then
            if (specific) error stop "Choose suite IDs or a single custom benchmark"
            if (.not. explicit_repeat) self%repeats = suite_repeats
        else if (len(self%counts) > 0) then
            error stop "Use --threads with --suite"
        end if
        if (len(self%stress) > 0) then
            if (self%tracing .or. self%meshes_only) error stop "Stress cases require viewport geometry"
            if (self%stress == "near") self%perspective = .true.
            if (self%stress == "section") then
                self%meshes = .true.
                self%meshes_only = .true.
            end if
        end if
        if (trace_parameters .and. .not. self%tracing) error stop "Use --spp, --bounces and --seed with --trace FILE"
        if (self%rebuild_coverage .and. (self%tracing .or. len(self%interactions) == 0)) then
            error stop "Use --rebuild-coverage with --interactions and without --trace"
        end if
        if (len(self%interactions) > 0) then
            if (len(self%stages) > 0 .or. (len(self%csv) > 0 .and. .not. self%tracing)) then
                error stop "Use --interactions FILE without --stages or --csv"
            end if
            if (self%interactions == self%csv) error stop "Choose different files for Trace and interaction timings"
            if (self%motion%frames > 1) error stop "Use --interactions with a single Trace still"
        end if
        if (self%tracing) then
            if (.not. self%motion%is_valid() .or. self%reconstruction > 2) error stop "Invalid motion or filter"
            if (self%motion%frames > 1 .and. len(self%capture) == 0) error stop "Specify --capture for frame output"
            if (.not. self%trace_settings%is_valid()) error stop "Trace settings outside supported range"
            if (len(self%stages) > 0 .or. self%meshes .or. self%quality%auto_fps) then
                error stop "Trace requires fixed geometry without --stages or meshes"
            end if
            self%render = .true.
        end if
        if (self%reflection + self%transmission == 0 .and. explicit_depth) then
            error stop "Ray depth requires reflection or transmission"
        end if
        if (self%sky .and. len(self%panorama) > 0) error stop "Choose either --sky or --environment"
        if (self%closed .and. self%transmission == 0) error stop "Use --closed with --transmission on volumes"
        if (self%shadows) self%source_count = max(self%source_count, 1)
        if (self%projection == projection_uvw) self%field = .true.
        if ((self%field .or. self%detail) .and. self%projection < 0) self%projection = projection_uv
        if (self%patch_local .and. (self%projection <= projection_uv .or. self%projection == projection_uvw)) then
            error stop "Use --patch-local with a spatial --texture projection"
        end if
    end subroutine read_options

end module benchmark_studio_options
