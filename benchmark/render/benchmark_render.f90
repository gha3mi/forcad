!> Time index construction, updates, exact picking and headless CPU rendering independently.
program benchmark_render
    use, intrinsic :: iso_fortran_env, only: dp => real64, real32, int64, compiler_version
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_c_binding, only: c_int
    use forcad_core, only: diagnostic
    use forcad_render, only: image, max_area_samples, renderer, render_context, render_settings, render_statistics, &
                             camera, scene, render_quad, ray_hit
    use benchmark_render_scene, only: enclosure
    use benchmark_io, only: argument, benchmark_arguments, default_csv, quoted
    use benchmark_metadata, only: forcad_version, omp_threads, compiler_flags, input_id
    implicit none(type, external)

    ! The OpenMP runtime C ABI also works with toolchains that omit omp_lib.mod.
    interface
        integer(c_int) function omp_get_max_threads() bind(c, name="omp_get_max_threads")
            import c_int
            implicit none(type, external)
        end function omp_get_max_threads
        integer(c_int) function omp_get_num_procs() bind(c, name="omp_get_num_procs")
            import c_int
            implicit none(type, external)
        end function omp_get_num_procs
    end interface

    type(enclosure), target :: fixture
    character(:), allocatable :: geometry, workload
    type(render_settings) :: settings
    type(image) :: output
    integer :: width, height, grid, area_samples, repeats, threads, packet, queries, rep, unit, status, columns
    integer(int64) :: rate
    real(dp) :: build_s, refit_s, query_s, sampling_s, filter_s, quality(6)
    real(real32), allocatable :: filtered(:, :, :), reference(:, :, :)
    character(:), allocatable :: csv, hdr, raw, counters, denoised, compare, metadata, args, extra
    logical :: ok
    real(dp) :: checks(4)
    character(32) :: reference_id

    call options()
    call check_references(checks)
    reference_id = "none"
    call system_clock(count_rate=rate)
    if (rate <= 0) error stop "A wall clock is required"
    columns = 0
    extra = ""
    if (len(compare) > 0) then
        reference_id = input_id(compare)
        if (len_trim(reference_id) == 0) error stop "Cannot identify linear reference"
        call load_reference()
        columns = merge(6, 3, settings%guides)
        extra = ",rms,max_abs,mean_bias"
        if (settings%guides) extra = extra//",filtered_rms,filtered_max_abs,filtered_mean_bias"
    end if
    workload = merge("canopy", "native", geometry /= "native")
    if (index(geometry, "annulus-") == 1) workload = "annulus"
    call fixture%prepare(width, height, grid, area_samples, queries, geometry)
    metadata = quoted(compiler_version())//","//quoted(compiler_flags())//","// &
               quoted(forcad_version())//","//quoted(omp_threads())
    args = quoted(benchmark_arguments())
    open (newunit=unit, file=csv, status="new", action="write", iostat=status)
    if (status /= 0) error stop "Cannot create a new CSV file"
    write (unit, "(a)") "compiler,options,forcad_version,omp_num_threads,rep,arguments,repeats,width,height,grid,quads,spp,"// &
        "bounces,area_samples,seed,threads,packet,index_bytes,build_s,refit_s,queries,query_s,sampling_s,"// &
        "primary_samples,primary_samples_per_s,mean_rgb,max_spp,area_budget,pilot,error_ppm,stratified,"// &
        "filter_s,filter,bytes_per_pixel,geometry,workload,spans,prepare_s,shadow_s,depth_max,normal_deg,"// &
        "mask_errors,unresolved,projection_error_px,emission_error,background_error,exposure_error,reference_id"//extra
    print "(a)", compiler_version(), "Repetition   Build ms   Refit ms   Query ms   Sampling ms   Filter ms   Primary samples/s"
    do rep = 0, repeats
        call fixture%measure_index(build_s, refit_s, query_s)
        call render_frame()
        if (rep == 0) cycle
        if (allocated(reference)) then
            quality(1:3) = errors(output%rgb)
            if (settings%guides) quality(4:6) = errors(filtered)
        end if
        write (unit, '(*(g0,:,","))') metadata, rep, args, repeats, width, height, grid, fixture%quads, output%passes, &
            settings%bounces, area_samples, settings%seed, threads, packet, fixture%model%bytes(), build_s, refit_s, &
            queries, query_s, sampling_s, output%samples_taken, real(output%samples_taken, dp)/sampling_s, &
            sum(real(output%rgb, dp))/(3.0_dp*width*height), settings%samples, settings%area_budget, settings%pilot, &
            nint(settings%tolerance*1.0e6_dp), settings%stratified, filter_s, settings%guides, settings%bytes_per_pixel(), &
            merge("quads", "nurbs", .not. fixture%direct), workload, &
            fixture%spans, fixture%prepare_s, fixture%shadow_s, fixture%depth_error, fixture%normal_error, &
            fixture%mask_errors, output%unresolved, checks, trim(reference_id), quality(1:columns)
        print "(i10,3f11.4,f14.4,f12.4,es20.5)", rep, 1000*[build_s, refit_s, query_s, sampling_s, filter_s], &
            real(output%samples_taken, dp)/sampling_s
    end do
    close (unit)
    print "(a)", "Results saved to "//csv

    ! All diagnostic replay, comparison and image export is outside the timings.
    if (len(counters) > 0) call save_counters()
    if (len(hdr) > 0) then
        if (settings%guides) then
            call output%write_hdr(hdr, filtered, ok)
        else
            call output%write_hdr(hdr, output%rgb, ok)
        end if
        if (.not. ok) error stop "Cannot write HDR image"
    end if
    if (len(raw) > 0) call save_linear(raw, output%rgb)
    if (len(denoised) > 0) call save_linear(denoised, filtered)

contains

    ! Independent closed-form checks. No setup or validation is timed.
    subroutine check_references(residual)
        use, intrinsic :: iso_fortran_env, only: int32
        use forcad_render, only: default_raster, material, texture, texture_mapping
        real(dp), intent(out) :: residual(4)
        type(camera) :: lens
        type(scene), target :: index, finishes
        type(render_context) :: lighting
        type(render_quad), allocatable :: panel(:)
        type(material), allocatable, target :: coating(:)
        type(texture) :: texel(1)
        type(ray_hit) :: hit
        real(dp), parameter :: eye(3) = [0, 0, 8], down(3) = [0, 0, -1], black(3) = 0
        real(dp), parameter :: background(3) = (([12, 20, 30]/255.0_dp + 0.055_dp)/1.055_dp)**2.4_dp
        real(dp) :: a(3), b(3), rgb(3), control(3, -1:1), radiance(0:1), points(3, 4)
        real(dp), allocatable :: colors(:, :)
        integer :: i, status
        logical :: valid, unsupported

        call lens%look_at(eye, black, [0.0_dp, 1.0_dp, 0.0_dp], valid)
        if (.not. valid) error stop "Invalid reference camera"
        call lens%perspective(8.0_dp, 720.0_dp, 36.0_dp, 50.0_dp, valid)
        if (.not. valid) error stop "Invalid reference lens"
        a = lens%project([-1.0_dp, 0.0_dp, 0.0_dp])
        b = lens%project([1.0_dp, 0.0_dp, 0.0_dp])
        residual(1) = abs(norm2(b(:2) - a(:2)) - 250.0_dp)

        allocate (panel(1))
        panel%kind = 2
        panel%face = 1
        panel%object = 1
        panel%cell = 1
        panel(1)%xyz(1, :) = [-1, 1, 1, -1]
        panel(1)%xyz(2, :) = [-1, -1, 1, 1]
        panel(1)%xyz(3, :) = 0
        call index%build(panel, valid)
        if (.not. valid) error stop "Reference plane failed to build"
        call index%nearest(eye, down, 10.0_dp, 7, 0.0_dp, hit)
        if (hit%kind /= 2 .or. hit%object /= 1 .or. hit%face /= 1) error stop "Incorrect plane identity"
        if (index%is_blocked(eye, down, 7.0_dp, 7, 0.0_dp)) error stop "Occlusion beyond light"
        if (.not. index%is_blocked(eye, down, 9.0_dp, 7, 0.0_dp)) error stop "Missed occluder"

        lighting%visibility => index
        lighting%scene => finishes
        lighting%bounces = 0
        lighting%intensity = 0
        call finishes%prepare_materials([2], [1], valid)
        if (valid) call finishes%set_material(2, 1, 1, black, valid, detail=1, binding=1)
        if (.not. valid) error stop "Invalid emitter material"
        allocate (coating(1))
        coating(1)%channel(4) = 5
        coating(1)%strength(4) = 0
        coating(1)%specular = 0
        coating(1)%albedo = .false.
        call finishes%take_details(coating)
        allocate (texel(1)%pixels(1, 1), source=int(z'ff0000', int32))
        call texel(1)%prepare(status)
        call finishes%bind_texture(2, 1, 1, 1, texture_mapping(), [2, 2], valid)
        if (.not. valid .or. status /= 0) error stop "Invalid emission fixture"
        unsupported = .false.
        ! Subtract the same panel without emission to remove the fixed fill.
        do i = -1, 1
            a = eye + [0.25_dp*i, 0.125_dp*i, 0.0_dp]
            call lighting%trace(a, down, 8, texel, control(:, i), unsupported, sample=1)
        end do
        allocate (coating(1))
        coating(1)%channel(4) = 5
        coating(1)%specular = 0
        coating(1)%albedo = .false.
        call finishes%take_details(coating)
        residual(2:3) = 0
        do i = -1, 1
            a = eye + [0.25_dp*i, 0.125_dp*i, 0.0_dp]
            call lighting%trace(a, down, 8, texel, rgb, unsupported, sample=1)
            residual(2) = max(residual(2), maxval(abs(rgb - control(:, i) - [1, 0, 0])))
            call lighting%trace(a, -down, 8, texel, rgb, unsupported, sample=1)
            residual(3) = max(residual(3), maxval(abs(rgb - background)))
        end do
        if (unsupported) error stop "Unsupported reference ray"

        ! Invert r/(1+r) and the linear branch of the sRGB transfer curve.
        points(1, :) = [0, 1, 0, 1]
        points(2, :) = [0, 0, 1, 1]
        points(3, :) = 2
        lighting = render_context(pixels_per_unit=1.0_dp, base=[1, 90, 160], tint=[1, 90, 160], &
                                  amount=0.0_dp, metallic=1.0_dp, roughness=1.0_dp)
        do i = 0, 1
            call lighting%set_display(render_settings(exposure=real(i, dp), direction=-down, intensity=2.0_dp))
            call default_raster%shade_grid_colors(points, [2, 2], lighting, colors)
            if (colors(1, 1) <= 0 .or. colors(1, 1) >= 0.04045_dp*255) error stop "Outside linear transfer range"
            radiance(i) = colors(1, 1)/(255*12.92_dp - colors(1, 1))
        end do
        residual(4) = abs(radiance(1) - 2*radiance(0))
        if (.not. all(ieee_is_finite(residual)) .or. any(residual > [1.0e-10_dp, 1.0e-7_dp, 1.0e-7_dp, 1.0e-12_dp])) then
            print *, residual
            error stop "Analytical render check failed"
        end if
    end subroutine check_references

    subroutine render_frame()
        type(renderer) :: job
        type(diagnostic) :: issue
        integer(int64) :: start, finish

        call job%begin(fixture%model, fixture%lens, settings, width, height, huge(0_int64), ok, issue)
        if (.not. ok) error stop issue%get_message()
        call system_clock(start)
        do while (.not. job%is_finished())
            call job%advance(fixture%model, packet, threads, elapsed=0.0_dp, ok=ok, diagnostic=issue)
            if (.not. ok) error stop issue%get_message()
        end do
        call system_clock(finish)
        sampling_s = real(finish - start, dp)/rate
        call job%handoff(output, ok, issue)
        if (.not. ok) error stop issue%get_message()
        if (output%unresolved /= 0) error stop "Unresolved visibility in measured image"
        if (output%unsupported .or. output%passes < 1 .or. sampling_s <= 0) error stop "Incomplete render"
        if (settings%pilot == 0) then
            if (output%passes /= settings%samples .or. output%samples_taken /= int(width, int64)*height*settings%samples) then
                error stop "Incorrect fixed sample count"
            end if
        end if
        if (.not. all(ieee_is_finite(output%rgb))) error stop "Nonfinite radiance"
        filter_s = 0
        if (settings%guides) then
            call system_clock(start)
            call output%reconstruct(fixture%lens, filtered, ok, threads=threads)
            call system_clock(finish)
            if (.not. ok) error stop "Cannot reconstruct image"
            filter_s = real(finish - start, dp)/rate
            if (.not. all(ieee_is_finite(filtered))) error stop "Nonfinite filtered radiance"
        end if
    end subroutine render_frame

    subroutine save_counters()
        type(render_statistics) :: stats
        type(render_context) :: replay

        ! Only the separate serial replay needs an explicit rendering context.
        replay%render_settings = settings
        replay%camera = fixture%lens
        replay%scene => fixture%model
        replay%visibility => fixture%model
        if (area_samples > 0) replay%sources => fixture%model%lights
        call output%measure(settings, replay, width, height, stats, ok)
        if (.not. ok .or. stats%primary /= output%samples_taken) error stop "Invalid ray accounting"
        open (newunit=unit, file=counters, status="new", action="write", iostat=status)
        if (status /= 0) error stop "Cannot create diagnostic counters"
        write (unit, "(a)") "primary,diffuse,reflected,transmitted,exits,materials,light_samples,"// &
            "nearest,shadows,nodes,leaves,faces,solves,roots,rejected,hits,iterations,subdivisions,unresolved"
        associate (r => stats%rays)
            write (unit, '(*(i0,:,","))') stats%primary, stats%diffuse, stats%reflected, stats%transmitted, stats%exits, &
                stats%materials, stats%light_samples, r%nearest, r%shadows, r%nodes, r%leaves, r%faces, r%solves, &
                r%roots, r%rejected, r%hits, r%iterations, r%subdivisions, r%unresolved
        end associate
        close (unit)
    end subroutine save_counters

    subroutine load_reference()
        integer(int64) :: bytes
        integer :: file

        open (newunit=file, file=compare, access="stream", form="unformatted", status="old", action="read", iostat=status)
        if (status /= 0) error stop "Cannot open the linear reference"
        inquire (unit=file, size=bytes, iostat=status)
        if (status /= 0) error stop "Cannot determine linear reference size"
        if (bytes /= int(width, int64)*height*3*(storage_size(0.0_real32)/8)) then
            error stop "The reference must contain three float32 channels per pixel"
        end if
        allocate (reference(3, width, height), stat=status)
        if (status /= 0) error stop "Not enough memory for the reference image"
        read (file, iostat=status) reference
        close (file)
        if (status /= 0) error stop "Cannot read the linear reference"
        if (.not. all(ieee_is_finite(reference))) error stop "Nonfinite reference radiance"
    end subroutine load_reference

    function errors(rgb) result(metrics)
        real(real32), intent(in) :: rgb(:, :, :)
        real(dp) :: metrics(3), delta(3)
        integer :: x, y

        metrics = 0
        do y = 1, height
            do x = 1, width
                delta = real(rgb(:, x, y), dp) - real(reference(:, x, y), dp)
                metrics(1) = metrics(1) + dot_product(delta, delta)
                metrics(2) = max(metrics(2), maxval(abs(delta)))
                metrics(3) = metrics(3) + sum(delta)
            end do
        end do
        metrics(1) = sqrt(metrics(1)/size(reference, kind=int64))
        metrics(3) = metrics(3)/size(reference, kind=int64)
    end function errors

    subroutine save_linear(path, rgb)
        character(*), intent(in) :: path
        real(real32), intent(in) :: rgb(:, :, :)

        open (newunit=unit, file=path, access="stream", form="unformatted", status="new", action="write", iostat=status)
        if (status /= 0) error stop "Cannot create linear RGB file"
        write (unit, iostat=status) rgb
        close (unit)
        if (status /= 0) error stop "Cannot write linear RGB file"
    end subroutine save_linear

    subroutine options()
        integer :: i, value
        character(:), allocatable :: option, arg

        geometry = "native"
        width = 320
        height = 180
        grid = 64
        area_samples = 0
        queries = 4096
        repeats = 5
        threads = min(omp_get_max_threads(), omp_get_num_procs())
        packet = 0
        settings = render_settings(samples=4, bounces=1, seed=192)
        csv = ""
        raw = ""
        hdr = ""
        counters = ""
        denoised = ""
        compare = ""
        do i = 1, command_argument_count(), 2
            option = argument(i)
            if (option == "--help" .or. option == "-h") then
                print "(a)", "ForCAD Render | Native quad and CPU Trace benchmark", &
                    "One warm-up followed by measured repetitions. Defaults shown below.", "", &
                    "Workload", &
                    "  --geometry quads|nurbs  Compare a rational canopy over a mesh floor.", &
                    "                          Omit to use the native warped quad enclosure.", &
                    "  --geometry annulus-quads|annulus-nurbs  Check a closed ring against a pixel-center mask.", &
                    "                          --grid sets angular cells (at least 8).", &
                    "  --width 320 --height 180 --grid 64 --queries 4096", &
                    "  --samples 4 --bounces 1 --seed 192 --repeat 5", &
                    "  --threads N       OpenMP default up to CPU count", &
                    "  --packet N        Pixels per packet (default full image)", "", &
                    "Lighting and sampling", &
                    "  --area-samples 0  Rectangular source sample count (0 disables it)", &
                    "  --area-budget 0   Full quadrature", &
                    "  --stratified 0    Set to 1 for Latin hypercube jitter", &
                    "  --pilot 0         Independent pilot (4 to samples)", &
                    "  --error-ppm 0     Positive when using a pilot", "", &
                    "Output and diagnostics", &
                    "  --csv FILE        Timings (default build/benchmark/render/<compiler>.csv)", &
                    "  --counters FILE   Extra serial replay, fixed sample count", &
                    "  --raw FILE        Linear RGB float32", &
                    "  --denoised FILE   Filtered linear RGB float32", &
                    "  --hdr FILE        Radiance HDR, filtered when using --denoised", &
                    "  --reference FILE  Compare to a matching --raw image for RMS, maximum error and mean bias"
                stop
            end if
            if (i == command_argument_count()) error stop "Missing option value"
            arg = argument(i + 1)
            if (len_trim(arg) == 0 .or. index(arg, "--") == 1) error stop "Missing option value"
            select case (option)
            case ("--geometry")
                select case (arg)
                case ("quads", "nurbs", "annulus-quads", "annulus-nurbs")
                    geometry = arg
                case default
                    error stop "Invalid geometry. See --help"
                end select
            case ("--counters")
                counters = arg
            case ("--reference")
                compare = arg
            case ("--denoised")
                denoised = arg
                settings%guides = .true.
            case ("--csv")
                csv = arg
            case ("--hdr")
                hdr = arg
            case ("--raw")
                raw = arg
            case default
                if (verify(arg, "0123456789") /= 0) error stop "Expected a nonnegative integer"
                read (arg, *, iostat=status) value
                if (status /= 0) error stop "Invalid integer"
                select case (option)
                case ("--area-budget")
                    settings%area_budget = value
                case ("--pilot")
                    settings%pilot = value
                case ("--error-ppm")
                    settings%tolerance = value*1.0e-6_dp
                case ("--stratified")
                    if (value > 1) error stop "Expected 0 or 1"
                    settings%stratified = value == 1
                case ("--width")
                    width = value
                case ("--height")
                    height = value
                case ("--grid")
                    grid = value
                case ("--queries")
                    queries = value
                case ("--samples")
                    settings%samples = value
                case ("--bounces")
                    settings%bounces = value
                case ("--seed")
                    settings%seed = value
                case ("--threads")
                    threads = value
                case ("--packet")
                    packet = value
                case ("--repeat")
                    repeats = value
                case ("--area-samples")
                    area_samples = value
                case default
                    error stop "Unknown option. See --help"
                end select
            end select
        end do

        if (min(width, height, grid, threads, repeats, queries) < 1) error stop "Expected positive dimensions and counts"
        if (index(geometry, "annulus-") == 1 .and. grid < 8) error stop "Use at least eight angular cells"
        if (3_int64*grid > huge(0)/grid .or. area_samples > max_area_samples .or. .not. settings%is_valid()) then
            error stop "Invalid benchmark settings"
        end if
        if (threads > omp_get_num_procs()) error stop "Requested more threads than available processors"
        if (repeats == huge(0) .or. queries == huge(0)) error stop "Too many repetitions or queries"
        if (.not. output%fits_hdr(width, height)) error stop "Image exceeds the output pixel limit"
        if (len(counters) > 0 .and. settings%tolerance > 0) error stop "Counters require fixed spp"
        if (packet == 0) packet = width*height
        if (len(csv) == 0) csv = default_csv("render", geometry)
        if (csv == raw .or. csv == hdr .or. (len(raw) > 0 .and. raw == hdr)) error stop "Use distinct output files"
        if (len(counters) > 0) then
            if (counters == raw .or. counters == hdr .or. counters == csv) error stop "Use distinct output files"
        end if
        if (len(denoised) > 0) then
            if (denoised == raw .or. denoised == hdr .or. denoised == csv .or. denoised == counters) then
                error stop "Use distinct output files"
            end if
        end if
    end subroutine options
end program benchmark_render
