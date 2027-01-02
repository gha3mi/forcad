!> Run the normal Studio benchmark in isolated processes. In particular, the
!> OpenMP runtime and the process high-water mark must start afresh each time.
module benchmark_studio_suite
    use, intrinsic :: iso_fortran_env, only: output_unit, iostat_end
    use qt, only: QProcess, QProcess_NormalExit, QProcessEnvironment, QProcessEnvironment_systemEnvironment, &
                  QCoreApplication_applicationFilePath
    use benchmark_studio_options, only: benchmark_options, integer_text, quality_settings_t, default_suite_threads
    use benchmark_io, only: quoted, benchmark_arguments
    use forcad_render, only: max_ray_depth, raster_sample_counts, default_mapping, projection_uv, projection_uvw
    implicit none(type, external)
    private
    public :: run_suite

    type :: configuration
        character(:), allocatable :: id, category, label, options
        integer :: threads
    end type configuration
contains

    ! The catalog also drives --list. A single geometry measurement is the
    ! reference for antialiasing, spacing, tolerance and the thread sweep.
    subroutine catalog(selection, reference, counts, environment, tests, error)
        character(*), intent(in) :: selection, counts, environment
        integer, intent(in) :: reference
        type(configuration), allocatable, intent(out) :: tests(:)
        character(:), allocatable, intent(out) :: error
        character(:), allocatable :: s, items, token
        integer :: i, n, io, k
        logical :: matched
        type(quality_settings_t), parameter :: defaults = quality_settings_t()

        allocate (tests(0))
        error = ""
        items = selection//","
        do while (len(items) > 0)
            k = index(items, ",")
            token = items(:k - 1)
            items = items(k + 1:)
            matched = .false.
            call add("geometry", "Display", "Geometry", "", "display,quality,aa,spacing,tolerance,scaling")
            call add("render", "Display", "Rendering", "--render", "display")
            call add("overlay", "Display", "Geometry + meshes", "--meshes", "display")
            call add("mesh", "Display", "Meshes only", "--meshes-only", "display")
            call add("perspective", "Display", "Perspective", "--perspective", "display")
            call add("no-adaptive", "Sampling", "Adaptive off", "--no-adaptive", "quality")
            do i = 1, size(raster_sample_counts)
                if (raster_sample_counts(i) == defaults%samples) cycle
                s = integer_text(raster_sample_counts(i))
                call add("aa-"//s, "Sampling", s//" spp", "--aa "//s, "aa,quality")
            end do
            call add("spacing-2.5", "Point spacing", "2.5 px", "--spacing 2.5", "spacing,quality")
            call add("spacing-10", "Point spacing", "10 px", "--spacing 10", "spacing,quality")
            call add("tolerance-0.125", "Tolerance", "0.125 px", "--tolerance 0.125", "tolerance,quality")
            call add("tolerance-0.5", "Tolerance", "0.5 px", "--tolerance 0.5", "tolerance,quality")
            do i = projection_uv, projection_uvw
                s = trim(default_mapping%projection_name(i))
                call add("texture-"//s, "Surface mapping", s, "--texture "//s, "texture")
            end do
            call add("patch-local", "Surface mapping", "Patch-local planar", "--texture planar --patch-local", &
                     "texture")
            call add("detail", "Surface mapping", "Triplanar + detail", "--texture triplanar --detail", "texture")
            call add("field", "Surface mapping", "Procedural UV", "--field", "texture")
            call add("camera-light", "Lighting", "Camera light", "--light camera", "lighting")
            call add("point-light", "Lighting", "Point light", "--light point", "lighting")
            do i = 0, 2
                s = integer_text(4**i)
                call add("lights-"//s, "Lighting", "+"//s//" point light"//merge(" ", "s", i == 0), "--lights "//s, &
                         "lighting")
            end do
            call add("hdr", "Lighting", "HDR", "--hdr", "lighting")
            call add("sky", "Lighting", "Procedural sky", "--sky", "lighting")
            if (len(environment) > 0) call add("panorama", "Lighting", "Radiance HDR", "--environment", "lighting")
            call add("shadows", "Ray tracing", "Point shadows", "--lights 1 --shadows", "rays")
            call add("area", "Ray tracing", "Area shadows (4)", "--lights 1 --area-samples 4", "rays")
            call add("closed", "Ray tracing", "Closed volume 60%", "--transmission 60 --closed --ray-depth 2", &
                     "rays")
            do i = 1, max_ray_depth
                s = integer_text(i)
                call add("reflection-"//s, "Reflection 40%", "Depth "//s, "--reflection 40 --ray-depth "//s, &
                         "depth,rays")
            end do
            do i = 1, max_ray_depth
                s = integer_text(i)
                call add("transmission-"//s, "Transmission 60%", "Depth "//s, "--transmission 60 --ray-depth "// &
                         s, "depth,rays")
            end do
            call add("auto-fps", "Navigation", "Auto FPS (60)", "--auto-fps 60", "quality")
            call add("flight", "Stress", "Camera flight", "--stress flight", "stress")
            call add("near", "Stress", "Near clipping", "--stress near", "stress")
            call add("overlap", "Stress", "12 alpha layers", "--stress overlap", "stress")
            call add("uneven", "Stress", "Uneven patches", "--stress uneven", "stress")
            call add("section", "Stress", "Dense mesh cut", "--stress section", "stress")
            if (len(counts) == 0) then
                n = 1
                do while (n < reference)
                    call scaling(n)
                    if (n > shiftr(huge(n), 1)) exit
                    n = 2*n
                end do
            else
                s = counts//","
                do while (len(s) > 0)
                    k = index(s, ",")
                    if (k < 2 .or. verify(s(:k - 1), "0123456789") /= 0) then
                        error = "Use comma-separated positive thread counts"
                        return
                    end if
                    read (s(:k - 1), *, iostat=io) n
                    if (io /= 0 .or. n < 1) then
                        error = "Invalid thread count"
                        return
                    end if
                    call scaling(n)
                    s = s(k + 1:)
                end do
            end if
            if (.not. matched) then
                error = 'Unknown or unavailable suite selection "'//token//'". See --list.'
                return
            end if
        end do
    contains
        subroutine scaling(count)
            integer, intent(in) :: count
            character(:), allocatable :: number
            if (count == reference) return
            number = integer_text(count)
            call add("threads-"//number, "OpenMP", number//" thread"//merge(" ", "s", count == 1), "", "scaling", count)
        end subroutine scaling

        subroutine add(id, category, label, options, groups, workers)
            character(*), intent(in) :: id, category, label, options, groups
            integer, intent(in), optional :: workers
            integer :: j, requested
            if (token /= "all" .and. token /= id .and. index(","//groups//",", ","//token//",") == 0) return
            matched = .true.
            do j = 1, size(tests)
                if (tests(j)%id == id) return
            end do
            requested = reference
            if (present(workers)) requested = workers
            tests = [tests, configuration(id, category, trim(label), options, requested)]
        end subroutine add
    end subroutine catalog

    subroutine list_tests(tests, reference)
        type(configuration), intent(in) :: tests(:)
        integer, intent(in) :: reference
        character(:), allocatable :: category, options
        integer :: i

        print "(a)", "ForCAD Studio | Benchmark configurations", &
            "Use --suite with one or more IDs, e.g. --suite geometry,render.", &
            "Reference OMP_NUM_THREADS="//integer_text(reference)// &
            ". Unavailable cases are skipped at run time.", ""
        print "(a,t22,a,t41,a)", "ID", "Setting", "Single-run options"
        category = ""
        do i = 1, size(tests)
            associate (t => tests(i))
                if (t%category /= category) then
                    category = t%category
                    print "(a)", "", category
                end if
                options = t%options
                if (t%id == "panorama") options = options//" FILE.hdr"
                if (t%threads /= reference) options = "OMP_NUM_THREADS="//integer_text(t%threads)
                if (len(options) == 0) options = "(default)"
                print "(a,t22,a,t41,a)", t%id, t%label, options
            end associate
        end do
    end subroutine list_tests

    subroutine run_suite(settings, project, workspace, threads, error)
        type(benchmark_options), intent(in) :: settings
        character(*), intent(in) :: project, workspace, threads
        character(:), allocatable, intent(out) :: error
        type(configuration), allocatable :: tests(:)
        integer :: i, io, reference, out, profile, written
        character(:), allocatable :: path, suite_args
        logical :: skipped

        error = ""
        reference = default_suite_threads
        if (threads /= "runtime-default") then
            read (threads, *, iostat=io) reference
            if (io /= 0 .or. reference < 1 .or. verify(trim(threads), "0123456789") /= 0) then
                error = "Use a positive integer OMP_NUM_THREADS for a suite"
                return
            end if
        end if
        call catalog(settings%suite, reference, settings%counts, settings%panorama, tests, error)
        if (len(error) > 0) return
        if (settings%listing) then
            call list_tests(tests, reference)
            return
        end if
        open (newunit=out, file=settings%csv, status="new", action="write", iostat=io)
        if (io /= 0) then
            error = "Cannot create suite output "//settings%csv
            return
        end if
        if (len(settings%stages) > 0) then
            open (newunit=profile, file=settings%stages, status="new", action="write", iostat=io)
            if (io /= 0) then
                close (out, status="delete")
                error = "Cannot create stage output "//settings%stages
                return
            end if
        end if
        suite_args = quoted(benchmark_arguments())
        written = 0
        do i = 1, size(tests)
            print "(a)", "["//integer_text(i)//"/"//integer_text(size(tests))//"] "//tests(i)%id
            flush (output_unit)
            path = workspace//"/"//tests(i)%id//".csv"
            call measure(tests(i), "--csv", path, out)
            if (len(error) > 0) exit
            if (skipped) cycle
            if (len(settings%stages) > 0) then
                call measure(tests(i), "--stages", path//".profile", profile)
                if (skipped) error = "Profiling did not reproduce "//tests(i)%id
                if (len(error) > 0) exit
            end if
            written = written + 1
        end do
        if (len(error) == 0 .and. written == 0) error = "None of the selected benchmarks apply to this project"
        if (len(error) > 0) then
            close (out, status="delete")
            if (len(settings%stages) > 0) close (profile, status="delete")
            return
        end if
        close (out)
        if (len(settings%stages) > 0) close (profile)
        print "(a)", integer_text(written)//" configurations saved to "//settings%csv
    contains
        subroutine measure(t, flag, file, dest)
            type(configuration), intent(in) :: t
            character(*), intent(in) :: flag, file
            integer, intent(in) :: dest
            type(QProcess) :: child
            type(QProcessEnvironment) :: env
            character(:), allocatable :: args(:), rest, message, metadata
            integer :: j, n, code, src, rc
            character(:), allocatable :: line
            logical :: ok

            ! Only the catalog's own options are split. Paths remain literal Qt arguments.
            rest = trim(t%options)
            n = 12 + count([(rest(j:j) == " ", j=1, len(rest))])
            if (len(rest) > 0) n = n + 1
            if (t%id == "panorama") n = n + 1
            allocate (character(max(64, len(project), len(file), len(settings%panorama)))::args(n))
            args(:8) = [character(len(args))::"--project", project, "--case", settings%filter, "--repeat", &
                        integer_text(settings%repeats), flag, file]
            args(9:10) = [character(len(args))::"--geometry", settings%geometry]
            args(11:12) = [character(len(args))::"--refinement-mib", integer_text(settings%quality%refinement_mib)]
            j = 12
            do while (len(rest) > 0)
                n = index(rest//" ", " ")
                j = j + 1
                args(j) = rest(:n - 1)
                rest = rest(min(n + 1, len(rest) + 1):)
            end do
            if (t%id == "panorama") args(j + 1) = settings%panorama
            child = QProcess()
            env = QProcessEnvironment_systemEnvironment()
            call env%insert("OMP_NUM_THREADS", integer_text(t%threads))
            call child%setProcessEnvironment(env)
            call env%delete()
            call child%start(QCoreApplication_applicationFilePath(), args)
            ok = child%waitForStarted()
            if (ok) ok = child%waitForFinished(-1)
            code = child%exitCode()
            ok = ok .and. child%exitStatus() == QProcess_NormalExit
            message = child%readAllStandardError()
            call child%delete()
            skipped = ok .and. code == 2 .and. index(message, "benchmark-studio: skip ") /= 0
            if (skipped) then
                print "(a)", trim(message)
                return
            end if
            if (.not. ok .or. code /= 0) then
                error = t%id//" failed. "//trim(message)
                return
            end if
            open (newunit=src, file=file, status="old", action="read", iostat=rc)
            if (rc /= 0) then
                error = "Missing results for "//t%id
                return
            end if
            call read_record(src, line, rc)
            ! The child records its own options. Also keep the original suite
            ! selection on the timing rows, independently of any skipped cases.
            if (rc /= 0) then
                close (src, status="delete")
                error = "Missing benchmark header for "//t%id
                return
            end if
            if (written == 0) then
                if (flag == "--csv") line = trim(line)//",suite_arguments"
                write (dest, "(a)") trim(line)//",case_id,category,setting"
            end if
            metadata = ","//t%id//","//t%category//","//t%label
            if (flag == "--csv") metadata = ","//suite_args//metadata
            do while (rc == 0)
                call read_record(src, line, rc)
                if (rc /= 0) exit
                write (dest, "(a)") trim(line)//metadata
            end do
            if (rc /= iostat_end) error = "Cannot read results for "//t%id
            close (src, status="delete")
        end subroutine measure
    end subroutine run_suite

    ! Compiler metadata can be much longer than the frame data. Keep entire CSV records.
    subroutine read_record(file, line, status)
        use, intrinsic :: iso_fortran_env, only: iostat_eor
        integer, intent(in) :: file
        character(:), allocatable, intent(out) :: line
        integer, intent(out) :: status
        character(2048) :: chunk
        integer :: n

        line = ""
        do
            read (file, "(a)", advance="no", iostat=status, size=n) chunk
            if (n > 0) line = line//chunk(:n)
            if (status /= 0) exit
        end do
        if (status == iostat_eor) status = 0
    end subroutine read_record
end module benchmark_studio_suite
