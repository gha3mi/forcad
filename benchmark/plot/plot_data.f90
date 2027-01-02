!> Compare only matching workloads. Retain frame times for one Studio case at a time.
module plot_data
    use, intrinsic :: iso_fortran_env, only: dp => real64, i64 => int64, iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use plot_cli, only: fail, input_t
    use plot_types, only: settings_t, run_t, comparison_t, stage_names, stage_count, motions, append_run
    use plot_series, only: read_series
    use plot_str, only: parse_int, parse_i64, parse_real, detect_compiler
    use plot_csv, only: parse_csv_line, strip_utf8_bom
    use benchmark_statistics, only: percentiles
    implicit none(type, external)
    private
    public :: read_comparison, comparison_t, stage_names, stage_count, motions, settings_equal

    character(*), parameter :: stage_headers(*) = [character(24) :: &
        "mesh_projection_ms", "cad_projection_ms", "geometry_setup_ms", "raster_ms", "overlay_ms", "other_render_ms", &
        "band_init_ms", "band_faces_ms", "band_lines_ms", "band_resolve_ms", "grid_coverage_ms", "grid_shading_ms"]

contains

    pure logical function settings_equal(a, b, ignore_threads)
        type(settings_t), intent(in) :: a, b
        logical, intent(in), optional :: ignore_threads
        logical :: check_threads
        check_threads = .true.
        if (present(ignore_threads)) check_threads = .not. ignore_threads
        settings_equal = a%project == b%project .and. a%project_id == b%project_id .and. &
                         a%setting_label == b%setting_label .and. a%environment_id == b%environment_id .and. &
                         a%refinement_mib == b%refinement_mib .and. &
                         a%forcad_version == b%forcad_version .and. &
                         (.not. check_threads .or. a%omp_num_threads == b%omp_num_threads) .and. &
                         (a%width == b%width) .and. (a%height == b%height) .and. &
                         (a%visible_curves == b%visible_curves) .and. &
                         (a%visible_surfaces == b%visible_surfaces) .and. &
                         (a%visible_volumes == b%visible_volumes) .and. &
                         (a%mesh_visible == b%mesh_visible) .and. &
                         (a%repeats == b%repeats) .and. &
                         (a%frames_per_action == b%frames_per_action) .and. &
                         (a%spacing == b%spacing) .and. (a%tolerance == b%tolerance) .and. &
                         (a%adaptive == b%adaptive) .and. (a%target_fps == b%target_fps) .and. &
                         (a%samples_per_pixel == b%samples_per_pixel)
    end function settings_equal

    subroutine read_comparison(files, view, action, report, component)
        type(input_t), intent(in) :: files(:)
        character(*), intent(in) :: view, action, component
        type(comparison_t), intent(out) :: report
        integer, allocatable :: builds(:), cases(:), bi(:), ci(:)
        integer :: i, b, c, nb, nc, n, first
        logical :: wanted(4), shown(2)

        allocate (report%run(size(files)))
        wanted = [view /= "close", view /= "close", view /= "fit", view /= "fit"] .and. &
                 [action /= "zoom", action /= "orbit", action /= "zoom", action /= "orbit"]
        n = 0
        do i = 1, size(files)
            first = n + 1
            if (component == "studio") then
                call read_studio(files(i), wanted, report%run, n)
            else
                if (len(files(i)%stages) > 0) call fail("Stage profiles require Studio frame timings.")
                call read_series(files(i)%path, component, report%run, n)
            end if
            if (any(report%run(first:n)%compiler /= report%run(first)%compiler) .or. &
                any(report%run(first:n)%options /= report%run(first)%options)) call fail("Multiple compiler builds in one CSV.")
        end do
        if (n == 0) call fail("No benchmark measurements.")
        allocate (builds(n), cases(n), bi(n), ci(n))
        nb = 0
        nc = 0
        associate (base => report%run(1)%settings)
            report%project = trim(base%project)
            report%show = wanted .and. report%run(1)%present_view([1, 1, 2, 2])
            shown = [any(report%show(:2)), any(report%show(3:))]
            report%frames = count(report%show)*base%repeats*base%frames_per_action
            do i = 1, n
                associate (r => report%run(i), s => report%run(i)%settings)
                    if (s%project /= base%project .or. s%project_id /= base%project_id) call fail("Use one project per figure.")
                    if (s%forcad_version /= base%forcad_version .or. s%width /= base%width .or. s%height /= base%height .or. &
                        s%repeats /= base%repeats .or. s%frames_per_action /= base%frames_per_action) then
                        call fail("Match the ForCAD version, image dimensions, repeats and frame counts.")
                    end if
                    if (any((wanted .and. r%present_view([1, 1, 2, 2])) .neqv. report%show)) call fail("Use matching views.")
                    do b = 1, nb
                        if (r%compiler == report%run(builds(b))%compiler .and. r%options == report%run(builds(b))%options .and. &
                            r%geometry == report%run(builds(b))%geometry) exit
                    end do
                    if (b > nb) then
                        nb = b
                        builds(b) = i
                        call detect_compiler(trim(r%compiler), r%name, r%version)
                    else
                        r%name = report%run(builds(b))%name
                        r%version = report%run(builds(b))%version
                    end if
                    if (nb > 1 .and. r%geometry /= report%run(1)%geometry .and. &
                        r%compiler == report%run(1)%compiler .and. r%options /= report%run(1)%options) then
                        call fail("Use the same compiler options when comparing geometry.")
                    end if
                    do c = 1, nc
                        associate (other => report%run(cases(c)))
                            if (other%id /= r%id) cycle
                            if (.not. settings_equal(s, other%settings)) then
                                ! Individual Studio files can measure different settings without a suite ID.
                                if (len_trim(r%id) > 0) call fail("Mismatched settings for "//trim(r%id))
                                cycle
                            end if
                            if (other%signature /= r%signature) call fail("Mismatched workload for "//trim(r%id))
                            if (any(abs(other%scale - r%scale) > 1.0e-9_dp .and. shown)) then
                                call fail("Use matching starting zoom levels.")
                            end if
                            if ((r%profiled .neqv. other%profiled) .or. r%category /= other%category .or. &
                                r%label /= other%label) call fail("Mismatched configuration labels or profiles.")
                            exit
                        end associate
                    end do
                    if (c > nc) then
                        nc = c
                        cases(c) = i
                    end if
                    bi(i) = b
                    ci(i) = c
                end associate
            end do
        end associate
        if (int(nb, i64)*nc > n) call fail("Supply the same configurations for every compiler build.")
        allocate (report%at(nb, nc), source=0)
        do i = 1, n
            if (report%at(bi(i), ci(i)) /= 0) call fail("Duplicate build and configuration.")
            report%at(bi(i), ci(i)) = i
        end do
        if (any(report%at == 0)) call fail("Incomplete compiler comparison.")
    end subroutine read_comparison

    subroutine read_studio(file, wanted, runs, nruns)
        type(input_t), intent(in) :: file
        logical, intent(in) :: wanted(4)
        type(run_t), allocatable, intent(inout) :: runs(:)
        integer, intent(inout) :: nruns
        character(*), parameter :: names(*) = [character(32) :: &
            "compiler", "options", "view", "action", "rep", "frame", "elapsed_ms", "render_ms", "peak_mib", &
            "start_scale", "projected_points", "display_quads", "project", "studio_version", "omp_num_threads", &
            "width", "height", "visible_curves", "visible_surfaces", "visible_volumes", "mesh_visible", &
            "repeats", "frames_per_action", "samples_per_pixel", "spacing_px", "tolerance_px", "adaptive", &
            "target_fps", "frame_samples_per_pixel", "pixel_step", "setting_label", "project_id", "arguments", "geometry", &
            "open_ms", "settle_ms", "pick_us", "refinement_mib", "refinement_point_limit", "grid_bytes", &
            "max_settle_event_ms", "environment_id"]
        integer, parameter :: max_cols = size(names) + 4
        character(4096), allocatable :: fields(:), hdr(:), st(:)
        character(16384) :: line
        character(64) :: id
        character(len(file%path)) :: path
        integer :: u, ios, n_hdr, n_f, col_idx(size(names)), stage_unit, nstage, offset, args_col
        integer :: iv, ia, rep, frame, m, j, ns, step
        integer(i64) :: pts, quads, bytes
        real(dp) :: elapsed, render_t, rss, scale_val, value
        real(dp), allocatable :: times(:, :, :)
        type(settings_t) :: cur_s
        type(run_t) :: r
        logical :: suite, profile

        path = file%path
        profile = len(file%stages) > 0
        allocate (fields(max_cols), hdr(max_cols), st(max_cols))
        open (newunit=u, file=path, status="old", action="read", iostat=ios)
        if (ios /= 0) call fail("Cannot open "//path)
        inquire (unit=u, size=bytes)
        read (u, "(a)", iostat=ios) line
        if (ios /= 0) call fail("Empty file "//path)
        call strip_utf8_bom(line)
        call parse_csv_line(line, hdr, n_hdr)
        if (any(hdr(:n_hdr) == "feedback_ms")) then
            if (profile) call fail("Stage profiles require Studio navigation timings.")
            call read_interactions(u, path, hdr(:n_hdr), wanted, runs, nruns, bytes)
            close (u)
            return
        end if
        do j = 1, size(names)
            col_idx(j) = findloc(hdr(:n_hdr), names(j), dim=1)
            if (count(hdr(:n_hdr) == names(j)) /= 1) call fail(path//": missing or duplicate "//trim(names(j)))
        end do
        offset = findloc(hdr(:n_hdr), "case_id", dim=1)
        suite = offset > 0
        args_col = col_idx(33)
        if (n_hdr /= size(names) + merge(4, 0, suite)) call fail(path//": unexpected Studio columns")
        if (suite) then
            args_col = findloc(hdr(:n_hdr), "suite_arguments", dim=1)
            if (args_col == 0) call fail(path//": missing suite arguments")
            if (offset + 2 /= n_hdr) call fail(path//": missing suite metadata")
            if (hdr(offset + 1) /= "category" .or. hdr(offset + 2) /= "setting") call fail(path//": invalid suite metadata")
        end if
        if (profile) then
            open (newunit=stage_unit, file=file%stages, status="old", action="read", iostat=ios)
            if (ios /= 0) call fail("Cannot open "//file%stages)
            read (stage_unit, "(a)", iostat=ios) line
            if (ios /= 0) call fail("Missing stage header")
            call strip_utf8_bom(line)
            call parse_csv_line(line, st, nstage)
            if (nstage /= 6 + stage_count + merge(3, 0, suite)) call fail("Mismatched stage header")
            if (any(st(:6) /= names(3:8)) .or. any(st(7:6 + stage_count) /= stage_headers)) call fail("Invalid stage columns")
            if (suite) then
                if (any(st(nstage - 2:nstage) /= hdr(offset:n_hdr))) call fail("Invalid stage metadata")
            end if
        end if
        do
            read (u, "(a)", iostat=ios) line
            if (ios == iostat_end) exit
            if (ios /= 0) call fail(path//": error reading CSV")
            if (len_trim(line) == 0) cycle
            call parse_csv_line(line, fields, n_f)
            if (n_f /= n_hdr) call fail(path//": malformed CSV row")
            id = ""
            if (suite) then
                id = trim(fields(offset))
                if (len_trim(id) == 0 .or. fields(offset) /= id) call fail(path//": invalid configuration ID")
            end if
            cur_s%project = trim(fields(col_idx(13)))
            cur_s%setting_label = trim(fields(col_idx(31)))
            cur_s%project_id = trim(fields(col_idx(32)))
            call parse_int(fields(col_idx(38)), cur_s%refinement_mib, path)
            do j = 39, 40
                call parse_i64(fields(col_idx(j)), pts, path)
                if (pts < 0) call fail(path//": invalid refinement counts")
            end do
            call parse_real(fields(col_idx(41)), value, path)
            if (.not. ieee_is_finite(value) .or. value < 0 .or. cur_s%refinement_mib < 0) then
                call fail(path//": invalid budget or delay")
            end if
            cur_s%environment_id = trim(fields(col_idx(42)))
            if (len_trim(cur_s%project_id) == 0 .or. cur_s%project_id /= fields(col_idx(32)) .or. &
                len_trim(cur_s%environment_id) == 0 .or. cur_s%environment_id /= fields(col_idx(42)) .or. &
                cur_s%project /= fields(col_idx(13)) .or. cur_s%setting_label /= fields(col_idx(31))) then
                call fail(path//": invalid project or configuration")
            end if
            cur_s%forcad_version = trim(fields(col_idx(14)))
            cur_s%omp_num_threads = trim(fields(col_idx(15)))
            call parse_int(fields(col_idx(16)), cur_s%width, path)
            call parse_int(fields(col_idx(17)), cur_s%height, path)
            call parse_int(fields(col_idx(18)), cur_s%visible_curves, path)
            call parse_int(fields(col_idx(19)), cur_s%visible_surfaces, path)
            call parse_int(fields(col_idx(20)), cur_s%visible_volumes, path)
            call parse_int(fields(col_idx(21)), cur_s%mesh_visible, path)
            call parse_int(fields(col_idx(22)), cur_s%repeats, path)
            call parse_int(fields(col_idx(23)), cur_s%frames_per_action, path)
            call parse_int(fields(col_idx(24)), cur_s%samples_per_pixel, path)
            call parse_real(fields(col_idx(25)), cur_s%spacing, path)
            call parse_real(fields(col_idx(26)), cur_s%tolerance, path)
            call parse_int(fields(col_idx(27)), cur_s%adaptive, path)
            call parse_real(fields(col_idx(28)), cur_s%target_fps, path)
            if (.not. all(ieee_is_finite([cur_s%spacing, cur_s%tolerance, cur_s%target_fps]))) then
                call fail(path//": nonfinite setting")
            end if
            if (min(cur_s%spacing, cur_s%tolerance) <= 0 .or. cur_s%target_fps < 0 .or. &
                .not. any(cur_s%adaptive == [0, 1]) .or. .not. any(cur_s%mesh_visible == [0, 1]) .or. &
                min(cur_s%visible_curves, cur_s%visible_surfaces, cur_s%visible_volumes) < 0) then
                call fail(path//": invalid settings")
            end if

            if (id /= r%id .and. allocated(times)) call finish_case()
            if (.not. allocated(times)) then
                r = run_t(settings=cur_s)
                r%compiler = trim(fields(col_idx(1)))
                r%options = fields(col_idx(2))
                if (fields(col_idx(34)) /= "quads" .and. fields(col_idx(34)) /= "nurbs") call fail("Invalid geometry")
                r%geometry = trim(fields(col_idx(34)))
                r%values(1:3) = 0
                r%arguments = trim(fields(args_col))
                r%signature = trim(fields(col_idx(33)))
                r%id = id
                r%profiled = profile
                if (suite) then
                    r%category = trim(fields(offset + 1))
                    r%label = trim(fields(offset + 2))
                    if (min(len_trim(r%category), len_trim(r%label)) == 0) call fail(path//": missing suite labels")
                end if
                if (min(len_trim(r%compiler), len_trim(cur_s%project), len_trim(cur_s%forcad_version), &
                        len_trim(cur_s%omp_num_threads)) == 0 .or. &
                    min(cur_s%width, cur_s%height, cur_s%repeats, cur_s%frames_per_action, cur_s%samples_per_pixel) < 1 .or. &
                    int(cur_s%repeats, i64)*cur_s%frames_per_action > bytes/32) call fail(path//": invalid run metadata")
                allocate (times(cur_s%frames_per_action, cur_s%repeats, 4), source=0.0_dp)
            end if
            if (r%geometry /= fields(col_idx(34))) call fail("Inconsistent geometry")
            if (r%compiler /= fields(col_idx(1)) .or. r%options /= fields(col_idx(2)) .or. &
                .not. settings_equal(r%settings, cur_s)) call fail(path//": inconsistent compiler or settings")
            if (r%arguments /= fields(args_col) .or. r%signature /= fields(col_idx(33))) then
                call fail(path//": inconsistent benchmark arguments")
            end if
            if (suite) then
                if (r%category /= fields(offset + 1) .or. r%label /= fields(offset + 2)) then
                    call fail(path//": inconsistent labels")
                end if
            end if
            select case (trim(fields(col_idx(3))))
            case ("fit")
                iv = 1
            case ("close")
                iv = 2
            case default
                call fail(path//": unknown view "//trim(fields(col_idx(3))))
            end select

            select case (trim(fields(col_idx(4))))
            case ("orbit")
                ia = 1
            case ("zoom")
                ia = 2
            case default
                call fail(path//": unknown action "//trim(fields(col_idx(4))))
            end select

            call parse_int(fields(col_idx(5)), rep, path)
            call parse_int(fields(col_idx(6)), frame, path)
            call parse_real(fields(col_idx(7)), elapsed, path)
            call parse_real(fields(col_idx(8)), render_t, path)
            call parse_real(fields(col_idx(9)), rss, path)
            call parse_real(fields(col_idx(10)), scale_val, path)
            call parse_i64(fields(col_idx(11)), pts, path)
            call parse_i64(fields(col_idx(12)), quads, path)

            if (.not. ieee_is_finite(scale_val) .or. scale_val <= 0.0_dp) then
                call fail(path//": invalid starting zoom")
            end if
            if (.not. r%present_view(iv)) then
                r%present_view(iv) = .true.
                r%scale(iv) = scale_val
            else if (abs(r%scale(iv) - scale_val) > 1.0e-9_dp) then
                call fail(path//": inconsistent starting zoom")
            end if

            if (.not. ieee_is_finite(elapsed) .or. .not. ieee_is_finite(render_t) .or. &
                .not. ieee_is_finite(rss) .or. elapsed <= 0.0_dp .or. render_t < 0.0_dp) then
                call fail(path//": invalid timing or memory value")
            end if

            if (rep < 1 .or. rep > size(times, 2) .or. frame < 1 .or. frame > size(times, 1)) then
                call fail(path//": frame index out of range")
            end if
            if (min(pts, quads) < 0) call fail(path//": negative render count")
            m = 2*(iv - 1) + ia
            if (times(frame, rep, m) > 0) call fail(path//": duplicate frame")
            times(frame, rep, m) = elapsed
            r%peak = max(r%peak, rss)
            if (profile) then
                read (stage_unit, "(a)", iostat=ios) line
                if (ios /= 0) call fail("Incomplete stage data for "//path)
                call parse_csv_line(line, st, n_f)
                if (n_f /= nstage .or. any(st(:4) /= fields(col_idx(3:6)))) call fail("Stage rows do not match "//path)
                if (suite) then
                    if (any(st(nstage - 2:nstage) /= fields(offset:n_hdr))) call fail("Wrong stage configuration for "//path)
                end if
                ! Stage measurements run independently, so validate the timing columns without comparing elapsed values.
                do j = 5, 6
                    call parse_real(st(j), value, file%stages)
                    if (.not. ieee_is_finite(value) .or. value < 0) call fail("Invalid profile frame time")
                end do
                do j = 1, stage_count
                    call parse_real(st(j + 6), value, file%stages)
                    if (.not. ieee_is_finite(value)) call fail("Invalid stage time")
                    if (wanted(m)) r%stage(j) = r%stage(j) + value
                end do
            end if
            call parse_int(fields(col_idx(29)), ns, path)
            call parse_int(fields(col_idx(30)), step, path)
            if (min(ns, step) < 1) call fail(path//": invalid frame sampling")
            if (.not. wanted(m)) cycle
            do j = 1, 3
                call parse_real(fields(col_idx(34 + j)), value, path)
                if (.not. ieee_is_finite(value) .or. value < 0) call fail(path//": invalid interaction measurement")
                r%values(j) = r%values(j) + value
            end do
            r%samples = [min(r%samples(1), ns), max(r%samples(2), ns)]
            r%step = [min(r%step(1), step), max(r%step(2), step)]
            r%points(iv) = r%points(iv) + pts
            r%quads(iv) = r%quads(iv) + quads
        end do
        if (.not. allocated(times)) call fail(path//": no measurements")
        call finish_case()
        close (u)
        if (profile) then
            read (stage_unit, "(a)", iostat=ios) line
            if (ios /= iostat_end) call fail("Excess stage rows for "//path)
            close (stage_unit)
        end if
    contains
        subroutine finish_case()
            real(dp), allocatable :: pooled(:), rate(:)
            integer :: a, n, per_action
            per_action = size(times, 1)*size(times, 2)
            allocate (pooled(size(times)))
            n = 0
            do a = 1, 4
                if (.not. r%present_view((a + 1)/2)) cycle
                if (any(times(:, :, a) <= 0)) call fail(path//": incomplete pass")
                if (.not. wanted(a)) cycle
                pooled(n + 1:n + per_action) = reshape(times(:, :, a), [per_action])
                n = n + per_action
                rate = 1000.0_dp*size(times, 1)/sum(times(:, :, a), dim=1)
                r%low(a) = minval(rate)
                r%high(a) = maxval(rate)
                r%fps(a) = 1000.0_dp*per_action/sum(times(:, :, a))
            end do
            if (n == 0) call fail(path//": requested view not measured")
            r%latency = percentiles(pooled(:n))
            r%stage = r%stage/n
            r%values(1:3) = r%values(1:3)/n
            deallocate (times)
            call append_run(runs, nruns, r)
        end subroutine finish_case
    end subroutine read_studio

    ! Each viewport starts with a first pass (rep 0), then the same actions
    ! interleaved by repetition. Never pool views, actions or the cold pass.
    subroutine read_interactions(u, path, hdr, wanted, runs, nruns, bytes)
        integer, intent(in) :: u
        character(*), intent(in) :: path, hdr(:)
        logical, intent(in) :: wanted(4)
        type(run_t), allocatable, intent(inout) :: runs(:)
        integer, intent(inout) :: nruns
        integer(i64), intent(in) :: bytes
        character(*), parameter :: names(*) = [character(24) :: &
            "view", "rep", "action", "feedback_ms", "dispatch_ms", "max_event_ms", "scene_redrawn", &
            "rank", "id", "part", "item", "peak_bytes", "compiler", "compiler_options", "omp_threads", &
            "studio_version", "project", "project_id", "width", "height", "geometry", "arguments", &
            "repeats", "mode", "setting_label", "samples_per_pixel"]
        character(*), parameter :: counters(*) = [character(24) :: &
            "first_paint_ms", "paints", "scene_paints", "discarded_passes", "trace_resets", "overlay_compositions", &
            "coverage_bytes", "guide_ms", "shade_passes", "fallbacks", "index_builds", "index_refits", "coverage_allocations"]
        character(4096), allocatable :: fields(:), metadata(:)
        character(16384) :: line
        integer :: ios, count_fields, rep, redrawn, first, n, previous, view, j
        real(dp) :: elapsed, dispatch, longest
        real(dp), allocatable :: times(:, :)
        type(run_t) :: item

        if (size(hdr) /= size(names)) then
            if (size(hdr) /= size(names) + size(counters)) call fail(path//": missing interaction fields")
            if (any(hdr(size(names) + 1:) /= counters)) call fail(path//": unexpected interaction counters")
        end if
        if (any(hdr(:size(names)) /= names)) call fail(path//": unexpected interaction fields")
        if (any(wanted([1, 3]) .neqv. wanted([2, 4]))) call fail("--action only applies to navigation.")
        allocate (fields(size(hdr)))
        first = nruns
        previous = 0
        n = 0
        do
            read (u, "(a)", iostat=ios) line
            if (ios == iostat_end) exit
            if (ios /= 0) call fail(path//": cannot read interaction")
            call parse_csv_line(line, fields, count_fields)
            if (count_fields /= size(hdr)) call fail(path//": incomplete interaction")
            view = findloc([character(5) :: "fit", "close"], fields(1), dim=1)
            if (view == 0) call fail(path//": invalid view")
            if (.not. wanted(2*view)) cycle
            if (.not. allocated(metadata)) then
                metadata = fields(13:size(names))
                item%compiler = trim(fields(13))
                item%options = trim(fields(14))
                if (fields(21) /= "quads" .and. fields(21) /= "nurbs") call fail(path//": invalid geometry")
                item%geometry = trim(fields(21))
                item%arguments = trim(fields(22))
                if (.not. any(fields(24) == [character(7) :: "idle", "trace", "results"])) then
                    call fail(path//": invalid interaction mode")
                end if
                item%unit = trim(fields(24))
                associate (s => item%settings)
                    s%omp_num_threads = trim(fields(15))
                    s%forcad_version = trim(fields(16))
                    s%project = trim(fields(17))
                    s%project_id = trim(fields(18))
                    s%setting_label = trim(fields(25))
                    if (len_trim(s%project_id) == 0 .or. s%project_id /= fields(18) .or. s%project /= fields(17) .or. &
                        s%setting_label /= fields(25) .or. item%compiler /= fields(13)) then
                        call fail(path//": invalid project or configuration")
                    end if
                    call parse_int(fields(19), s%width, path)
                    call parse_int(fields(20), s%height, path)
                    call parse_int(fields(23), s%repeats, path)
                    call parse_int(fields(26), s%samples_per_pixel, path)
                    if (min(s%width, s%height, s%repeats, s%samples_per_pixel) < 1) call fail(path//": invalid dimensions")
                end associate
            else if (any(metadata /= fields(13:size(names)))) then
                call fail(path//": interaction settings changed within a run")
            end if
            if (previous /= view) then
                if (previous /= 0) call finish_view()
                previous = view
                n = 0
            end if
            call parse_int(fields(2), rep, path)
            call parse_real(fields(4), elapsed, path)
            call parse_real(fields(5), dispatch, path)
            call parse_real(fields(6), longest, path)
            call parse_int(fields(7), redrawn, path)
            if (.not. all(ieee_is_finite([elapsed, dispatch, longest]))) call fail(path//": non-finite times")
            if (dispatch < 0 .or. longest < dispatch .or. elapsed < longest .or. redrawn < 0 .or. redrawn > 1) then
                call fail(path//": invalid interaction measurements")
            end if
            if (len_trim(fields(3)) == 0 .or. len_trim(fields(3)) > 56) call fail(path//": missing or long action")
            item%id = trim(fields(1))//"-"//trim(fields(3))
            item%signature = trim(item%unit)//":"//item%arguments//":"//trim(fields(8))//":"//trim(fields(9))// &
                             ":"//trim(fields(10))//":"//trim(fields(11))
            if (rep == 0) then
                if (allocated(times)) call fail(path//": unexpected first pass")
                item%label = trim(fields(3))
                item%category = merge("Fit view  ", "Close view", view == 1)
                item%values(:5) = [elapsed, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
                call append_run(runs, nruns, item)
                n = n + 1
                cycle
            end if
            if (n == 0 .or. rep < 1 .or. rep > item%settings%repeats) call fail(path//": invalid repetition")
            if (.not. allocated(times)) then
                if (int(n, i64)*item%settings%repeats > bytes/size(names)) call fail(path//": inconsistent repeat count")
                allocate (times(item%settings%repeats, n), source=-1.0_dp)
            end if
            j = findloc(runs(nruns - n + 1:nruns)%id, item%id, dim=1)
            if (j == 0) call fail(path//": interaction missing from first pass")
            if (times(rep, j) >= 0) call fail(path//": duplicate interaction")
            times(rep, j) = elapsed
            associate (r => runs(nruns - n + j))
                if (r%signature /= item%signature) call fail(path//": interaction target changed")
                r%values(4) = max(r%values(4), longest)
                r%values(5) = r%values(5) + redrawn
            end associate
        end do
        if (first == nruns) call fail(path//": no interactions for selected view")
        call finish_view()

    contains

        subroutine finish_view()
            integer :: k
            real(dp) :: latency(3)

            if (.not. allocated(times)) call fail(path//": missing warm measurements")
            if (any(times < 0)) call fail(path//": incomplete interaction series")
            do k = 1, n
                latency = percentiles(times(:, k))
                associate (r => runs(nruns - n + k))
                    r%values(2:3) = latency(:2)
                    r%values(5) = 100*r%values(5)/size(times, 1)
                end associate
            end do
            deallocate (times)
        end subroutine finish_view
    end subroutine read_interactions
end module plot_data
