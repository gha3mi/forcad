!> One comparison figure for any ForCAD benchmark. All coordinates are typographic points.
program plot_benchmark
    use, intrinsic :: iso_fortran_env, only: i64 => int64
    use fplotlib, only: dp, axes, clf, rc, figure, add_axes, axis, xlim, ylim, text, add_rectangle, savefig, render_svg
    use fplotlib_text, only: text_width
    use fplotlib_glyphs, only: face_regular, face_bold, face_mono
    use plot_cli, only: input_t, parse_cli, ensure_dir, fail
    use plot_str, only: int_to_str, format_int_commas, setting_text, wrap_text, wrapped_lines_t
    use plot_data, only: comparison_t, read_comparison, motions, stage_count, stage_names, settings_equal
    implicit none(type, external)

    character(*), parameter :: sep = "   ·   "
    character(*), parameter :: ink = "#142637", muted = "#465968", grid = "#dce4e8", rule = "#94aab6"
    character(*), parameter :: palette(*) = [character(7) :: "#075d95", "#c9520b", "#7351a3", "#007861", &
                                                    "#ad3565", "#886114", "#356c77", "#40416e", "#416f27", "#905663", "#005569"]
    character(*), parameter :: patterns(*) = [character(4) :: "", "///", "|||", "xxx", "---", "+++", repeat(achar(92), 3), "//"]
    character(*), parameter :: metric(*) = [character(16) :: motions, &
                                                            "P50 frame time", "P95 frame time", "P99 frame time", "Peak memory"]
    real(dp), parameter :: margin = 26, left = 189, sheet_width = 2400, sheet_height = 3900
    integer, parameter :: metrics = max(stage_count, 17)
    integer, parameter :: speed = 1, scaling = 2, wall = 3, workers = 4, series = 5, interaction = 6
    type(input_t), allocatable :: inputs(:)
    type(comparison_t) :: report
    type(axes) :: page
    character(:), allocatable :: output, format, view, action, component, title
    character(156), allocatable :: names(:)
    integer, allocatable :: styles(:), thread_rows(:), all_rows(:), profile_rows(:)
    integer :: nb, nc, i, baseline, reference, columns, row_count
    logical :: drawing, memory, interactions
    real(dp) :: w, h, y, font_scale, extra

    call parse_cli(inputs, output, format, view, action, component)
    call read_comparison(inputs, view, action, report, component)
    nb = size(report%at, 1)
    nc = size(report%at, 2)
    allocate (names(nb), styles(nb))
    call identify_builds()
    all_rows = [(i, i=1, nc)]
    profile_rows = pack(all_rows, [(report%run(report%at(1, i))%profiled, i=1, nc)])
    memory = all([(report%run(i)%peak > 0, i=1, nb*nc)])
    interactions = component == "studio" .and. report%run(1)%settings%frames_per_action == 0
    reference = 1
    select case (component)
    case ("studio")
        title = "Studio"
        if (.not. interactions) call find_scaling()
    case ("core")
        title = "Core"
    case default
        title = "Render"
    end select
    ! One physical sheet (3200 x 5200 CSS pixels at 96 dpi) for every project.
    ! Reflow short comparisons vertically and fit dense ones without stretching text.
    columns = 8
    if (nb*nc <= 45) columns = 4
    if (nb*nc <= 12) columns = 2
    if (nb*nc <= 4) columns = 1
    if (size(profile_rows) > 0) columns = max(4, columns)
    w = max(800.0_dp, left + margin + 155*min(columns, count(report%show) + 3 + merge(1, 0, memory)))
    if (interactions) w = max(w, left + margin + 5*155)
    if (size(profile_rows) > 0) w = max(w, left + margin + 6*155)
    drawing = .false.
    extra = 0
    call layout()
    w = max(w, (y + margin)*sheet_width/sheet_height)
    h = w*sheet_height/sheet_width
    font_scale = sheet_width/w
    call layout()
    extra = max(0.0_dp, (h - y - margin)/row_count)
    call clf()
    call rc(text_color=ink, fontsize=10.0_dp, facecolor="white", parse_math=.false.)
    call figure(figsize=[sheet_width, sheet_height]/72, dpi=96.0_dp)
    call axis("off")
    page = add_axes([0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp])
    call axis("off")
    call xlim(0.0_dp, w)
    call ylim(0.0_dp, h)
    drawing = .true.
    call layout()
    call ensure_dir(output)
    call save(format)

contains

    subroutine save(extension)
        character(*), intent(in) :: extension
        character(:), allocatable :: dest, svg
        integer :: unit, io
        dest = output//"/comparison."//extension
        if (extension == "svg") then
            ! Inkscape assigns g<number> to unnamed groups on import. Avoid
            ! collisions with fplotlib's glyph paths and their references.
            svg = render_svg()
            call glyph_ids(svg, '<path id="g')
            call glyph_ids(svg, 'xlink:href="#g')
            open (newunit=unit, file=dest, access="stream", form="unformatted", status="replace", action="write", iostat=io)
            if (io /= 0) call fail("Cannot create "//dest)
            write (unit) svg
            close (unit)
        else
            call savefig(dest)
        end if
        print "(a)", dest
    end subroutine save

    subroutine glyph_ids(svg, prefix)
        character(:), allocatable, intent(inout) :: svg
        character(*), intent(in) :: prefix
        integer :: start, k
        start = 1
        do
            k = index(svg(start:), prefix)
            if (k == 0) exit
            k = start + k + len(prefix) - 2
            svg(k:k) = "f"
            start = k + 1
        end do
    end subroutine glyph_ids

    function num(n) result(s)
        integer, intent(in) :: n
        character(:), allocatable :: s
        s = trim(int_to_str(n))
    end function num

    function amount(v) result(s)
        real(dp), intent(in) :: v
        character(:), allocatable :: s
        character(32) :: buf
        if (v == 0.0_dp) then
            buf = "0"
        else if (v >= 10000 .or. v < 0.001_dp) then
            write (buf, "(es9.1e2)") v
        else if (v >= 1000) then
            write (buf, "(i0)") nint(v)
        else if (v >= 1) then
            write (buf, "(f8.1)") v
        else if (v >= 0.1_dp) then
            write (buf, "(f8.2)") v
        else
            write (buf, "(f8.4)") v
        end if
        s = trim(adjustl(buf))
    end function amount

    subroutine identify_builds()
        integer :: b, m, k
        logical :: used(size(palette))
        used = .false.
        styles = 0
        do b = 1, nb
            associate (r => report%run(report%at(b, 1)))
                names(b) = r%name
                if (r%geometry /= "") names(b) = trim(r%name)//" / "//merge("NURBS", "Quads", r%geometry == "nurbs")
                select case (r%name)
                case ("GNU Fortran")
                    k = 1
                case ("Intel ifx")
                    k = 2
                case ("LLVM Flang")
                    k = 3
                case ("NVIDIA")
                    k = 4
                case ("LFortran")
                    k = 5
                case default
                    cycle
                end select
                ! Share a compiler color across different geometry hatches.
                ! Distinct builds with the same hatch need their own color.
                if (any(styles(:b - 1) == k .and. report%run(report%at(:b - 1, 1))%geometry == r%geometry)) cycle
                styles(b) = k
                used(k) = .true.
            end associate
        end do
        do b = 1, nb
            if (styles(b) == 0) then
                k = findloc(used, .false., dim=1)
                if (k == 0) k = b
                styles(b) = k
                if (k <= size(used)) used(k) = .true.
            end if
            do m = 1, b - 1
                if (names(m) /= names(b)) cycle
                if (report%run(report%at(m, 1))%version == report%run(report%at(b, 1))%version) then
                    names(b) = trim(names(b))//" ("//num(b)//")"
                end if
            end do
        end do
    end subroutine identify_builds

    subroutine find_scaling()
        integer :: c, n, t, j, ios
        integer :: requests(nc), indices(nc)
        n = 0
        reference = 1
        baseline = 0
        do c = 1, nc
            if (report%run(report%at(1, c))%id == "geometry") reference = c
        end do
        ! Only compare thread counts for the same workload. This also covers
        ! custom, individually collected runs without suite metadata.
        do c = 1, nc
            associate (r => report%run(report%at(1, c)), ref => report%run(report%at(1, reference)))
                if (r%id /= ref%id .and. r%category /= "OpenMP") cycle
                if (.not. settings_equal(r%settings, ref%settings, ignore_threads=.true.)) cycle
                if (any(abs(r%scale - ref%scale) > 1.0e-9_dp)) cycle
                if (verify(trim(r%settings%omp_num_threads), "0123456789") /= 0) cycle
                read (r%settings%omp_num_threads, *, iostat=ios) t
                if (ios /= 0) cycle
                if (t < 1 .or. any(requests(:n) == t)) cycle
                j = n + 1
                do while (j > 1)
                    if (requests(j - 1) < t) exit
                    indices(j) = indices(j - 1)
                    requests(j) = requests(j - 1)
                    j = j - 1
                end do
                indices(j) = c
                requests(j) = t
                if (t == 1) baseline = c
                n = n + 1
            end associate
        end do
        if (baseline == 0 .or. n < 2) n = 0
        thread_rows = indices(:n)
    end subroutine find_scaling

    subroutine label(x, top, s, fs, color, bold, align, background, family)
        real(dp), intent(in) :: x, top, fs
        character(*), intent(in) :: s, color
        logical, intent(in), optional :: bold, background
        character(*), intent(in), optional :: align, family
        character(8) :: weight, ha
        if (.not. drawing) return
        weight = "normal"
        ha = "left"
        if (present(bold)) then
            if (bold) weight = "bold"
        end if
        if (present(align)) ha = align
        if (present(background)) then
        call text(x, h - top, trim(s), fontsize=fs*font_scale, color=color, va="center", ha=trim(ha), fontweight=trim(weight), &
                      bbox_facecolor="white", bbox_edgecolor="none", bbox_pad=0.02_dp)
        else
        call text(x, h - top, trim(s), fontsize=fs*font_scale, color=color, va="center", ha=trim(ha), fontweight=trim(weight), &
                      fontfamily=family)
        end if
    end subroutine label

    subroutine box(x, top, width, height, color)
        real(dp), intent(in) :: x, top, width, height
        character(*), intent(in) :: color
        if (.not. drawing .or. width <= 0 .or. height <= 0) return
        call add_rectangle([x, h - top - height], width, height, facecolor=color, edgecolor="none", lw=0.0_dp)
    end subroutine box

    subroutine bar(b, x, cy, width, height)
        integer, intent(in) :: b
        real(dp), intent(in) :: x, cy, width, height
        integer :: col, pattern
        if (.not. drawing .or. width <= 0) return
        col = 1 + mod(styles(b) - 1, size(palette))
        pattern = 1 + mod(styles(b) - 1, size(patterns))
        if (report%run(report%at(b, 1))%geometry == "nurbs") pattern = 1 + mod(pattern, size(patterns))
        call add_rectangle([x, h - cy - height/2], width, height, facecolor=palette(col), edgecolor="white", &
                           lw=0.0_dp, hatch=trim(patterns(pattern)))
    end subroutine bar

    subroutine layout()
        integer :: j, start

        row_count = 0
        y = margin + 6
        call label(margin, y, "ForCAD "//title//" v"//trim(report%run(1)%settings%forcad_version), 22.0_dp, ink, .true.)
        y = y + 18
        call box(margin, y, w - 2*margin, 0.85_dp, ink)
        y = y + 23
        select case (component)
        case ("core")
            ! A common scale within each family, with a second, normalized axis
            ! so that the shorter operations remain comparable across builds.
            start = 1
            do j = 2, nc
                if (report%run(report%at(1, j))%category == report%run(report%at(1, start))%category) cycle
                call section(series, all_rows(start:j - 1))
                start = j
            end do
            call section(series, all_rows(start:))
        case ("render")
            do j = 1, size(report%run(1)%values)
                if (report%run(1)%values(j) < 0) cycle
                call section(series, all_rows, j, j)
            end do
        case default
            if (interactions) then
                call section(interaction, all_rows)
            else
                do j = 1, 8, columns
                    call section(speed, all_rows, j, j + columns - 1)
                end do
                call section(speed, all_rows, 9, 11)
                if (size(thread_rows) > 0) call section(scaling, thread_rows)
                if (size(profile_rows) > 0) then
                    call section(wall, profile_rows)
                    call section(workers, profile_rows)
                end if
            end if
        end select
        call benchmark_footer()
    end subroutine layout

    function counted(n, noun) result(s)
        integer, intent(in) :: n
        character(*), intent(in) :: noun
        character(:), allocatable :: s
        s = trim(format_int_commas(int(n, i64)))//" "//noun
        if (n /= 1) s = s//"s"
    end function counted

    subroutine project_summary()
        real(dp) :: x, right, table, points, bottom, space, first
        integer :: j, n
        integer(i64) :: pts, quads
        character(:), allocatable :: info
        type(wrapped_lines_t) :: lines

        right = w - margin
        table = right - max(352.0_dp, 0.44_dp*(right - margin))
        points = right - 0.39_dp*(right - table)
        space = table - margin - 24
        call label(margin, y, "Viewport benchmark", 11.0_dp, ink, .true.)
        call label(table, y, "Reference workload", 10.5_dp, ink, .true.)
        call label(points, y, "Projected points/frame", 10.5_dp, ink, .true., "right")
        call label(right, y, "Display quads/frame", 10.5_dp, ink, .true., "right")
        call box(margin, y + 10, right - margin, 0.55_dp, rule)
        first = y + 24
        associate (s => report%run(report%at(1, reference))%settings)
            y = first
            call wrap_text(report%project, int(space/8), lines)
            do j = 1, lines%n
                call label(margin, y, lines%lines(j), 11.0_dp, ink, .true.)
                if (j < lines%n) y = y + 16
            end do
            info = ""
            if (s%visible_curves > 0) info = info//sep//counted(s%visible_curves, "curve")
            if (s%visible_surfaces > 0) info = info//sep//counted(s%visible_surfaces, "surface")
            if (s%visible_volumes > 0) info = info//sep//counted(s%visible_volumes, "volume")
            info = info//sep//num(s%width)//" × "//num(s%height)//" px"
            x = margin + text_width(trim(lines%lines(lines%n)), 11.0_dp, face_bold)
            if (x + text_width(info, 11.0_dp, face_regular) > margin + space) then
                y = y + 17
                x = margin
                info = info(len(sep) + 1:)
            end if
            call summary_line(x, table - 24, info)
            y = y + 18
            info = counted(nc, "configuration")//sep//counted(s%repeats, "repetition")//sep// &
                   counted(report%frames, "frame")//"/configuration"
            call summary_line(margin, table - 24, info)
            bottom = y

            ! These means describe only the reference run and selected gestures.
            y = first - 18
            do j = 1, 2
                n = count(report%show(2*j - 1:2*j))*s%repeats*s%frames_per_action*nb
                if (n == 0) cycle
                pts = sum(report%run(report%at(:, reference))%points(j))
                quads = sum(report%run(report%at(:, reference))%quads(j))
                y = y + 18
                call label(table, y, merge("Fit view     ", "Close-up view", j == 1), 11.0_dp, muted)
                call label(points, y, format_int_commas(nint(real(pts, dp)/n, i64)), 11.0_dp, ink, align="right")
                call label(right, y, format_int_commas(nint(real(quads, dp)/n, i64)), 11.0_dp, ink, align="right")
            end do
        end associate
        y = max(bottom, y)
    end subroutine project_summary

    subroutine summary_line(x, right, info)
        real(dp), intent(in) :: x, right
        character(*), intent(in) :: info
        type(wrapped_lines_t) :: lines
        integer :: j

        if (text_width(info, 11.0_dp, face_regular) <= right - x) then
            call label(x, y, info, 11.0_dp, muted)
            return
        end if
        call wrap_text(info, int((right - x)/6.3_dp), lines)
        do j = 1, lines%n
            if (j > 1) y = y + 15
            call label(x, y, lines%lines(j), 11.0_dp, muted)
        end do
    end subroutine summary_line

    function span(values) result(s)
        integer, intent(in) :: values(2)
        character(:), allocatable :: s
        s = num(values(1))
        if (values(1) /= values(2)) s = s//"–"//num(values(2))
    end function span

    subroutine benchmark_footer()
        character(:), allocatable :: info, threads, caption

        call box(margin, y, w - 2*margin, 0.8_dp, ink)
        y = y + 18
        if (interactions) then
            call label(margin, y, "Project", 11.0_dp, ink, .true.)
            call summary_line(left, w - margin, report%project)
            y = y + 18
        else if (component == "studio") then
            call project_summary()
            y = y + 18
        end if
        associate (r => report%run(report%at(1, reference)), s => report%run(report%at(1, reference))%settings)
            threads = trim(s%omp_num_threads)
            if (any(report%run(report%at(1, :))%settings%omp_num_threads /= threads)) then
                threads = "OpenMP sweep (reference OMP_NUM_THREADS="//threads//")"
            else if (threads == "runtime-default") then
                threads = "OpenMP runtime default"
            else
                threads = "OMP_NUM_THREADS="//threads
            end if
            select case (component)
            case ("core")
                info = counted(nc, "operation")//sep//counted(s%repeats, "repetition")//sep//threads
                call label(margin, y, "Workload", 11.0_dp, ink, .true.)
                call summary_line(left, w - margin, info)
            case ("render")
                info = num(s%width)//" x "//num(s%height)//" px"//sep//trim(r%unit)//" scene"// &
                       sep//num(s%samples_per_pixel)//" spp limit"//sep//counted(s%repeats, "repetition")// &
                       sep//counted(r%threads, "render thread")
                call label(margin, y, "Workload", 11.0_dp, ink, .true.)
                call summary_line(left, w - margin, info)
            case default
                if (interactions) then
                    info = num(s%width)//" x "//num(s%height)//" px"//sep//counted(s%repeats, "repetition")//sep//threads
                    call label(margin, y, "Workload", 11.0_dp, ink, .true.)
                    call summary_line(left, w - margin, info//trim(s%setting_label))
                else
                    caption = trim(r%label)
                    if (len(caption) == 0 .and. nc > 1) caption = "First configuration"
                    if (len(caption) > 0) caption = caption//sep
                    info = caption//setting_text(s%spacing)//" px spacing"//sep//setting_text(s%tolerance)//" px tolerance"// &
                           sep//counted(s%samples_per_pixel, "sample")//"/pixel"
                    if (s%adaptive == 0) info = info//sep//"Adaptive off"
                    call label(margin, y, "Reference settings", 11.0_dp, ink, .true.)
                    call summary_line(left, w - margin, info//sep//threads)
                end if
            end select
        end associate

        y = y + 23
        call compiler_key()
        call box(margin, y + 9, w - 2*margin, 0.55_dp, rule)
        y = y + 23
        call benchmark_command()
        y = y + 7
        if (interactions) then
            call footnote("Feedback spans input to a settled Qt canvas. Warm timings exclude the first pass.")
            call footnote("Scene redraw shows the percentage of warm repetitions with a new scene frame.")
        else if (component /= "studio") then
            if (report%run(1)%settings%repeats > 1) then
                call footnote("Bars show medians. Whiskers span the minimum and maximum across repetitions.")
            end if
            if (component == "core" .and. nb > 1) then
              call footnote("Speedup is relative to the median time of "//trim(names(1))//".")
            end if
        else
            if (report%run(1)%settings%repeats > 1) then
              call footnote("Whiskers show the minimum and maximum FPS across repetitions.")
            end if
            if (report%frames < 100) call footnote("With fewer than 100 frames, P99 equals the maximum frame time.")
            if (size(profile_rows) > 0) then
              call footnote("Worker times can exceed wall time. Grid coverage and shading are part of the face total.")
            end if
        end if
        y = y + 12
    end subroutine benchmark_footer

    subroutine compiler_key()
        integer :: b, c
        real(dp) :: x, width
        character(:), allocatable :: version, info

        call label(margin, y, merge("Compiler ", "Compilers", nb == 1), 11.0_dp, ink, .true.)
        x = left
        do b = 1, nb
            version = trim(report%run(report%at(b, 1))%version)
            width = 37 + text_width(trim(names(b)), 11.0_dp, face_bold)
            if (x + width + 6 + text_width(version, 11.0_dp, face_regular) > w - margin .and. x > left) then
                x = left
                y = y + 19
            end if
            call bar(b, x, y, 29.0_dp, 10.0_dp)
            call label(x + 37, y, trim(names(b)), 11.0_dp, ink, .true.)
            x = x + width + 6
            call label(x, y, version, 11.0_dp, muted)
            x = x + text_width(version, 11.0_dp, face_regular) + 30
            do c = 1, nc
                associate (r => report%run(report%at(b, c)))
                    if (r%settings%target_fps <= 0) cycle
                    info = "Auto FPS "//setting_text(r%settings%target_fps)//sep//span(r%samples)//" samples/pixel"// &
                           sep//"Pixel step "//span(r%step)
                    if (x + text_width(info, 10.0_dp, face_regular) > w - margin) then
                        y = y + 15
                        x = left + 37
                    end if
                    call label(x, y, info, 10.0_dp, muted)
                    x = x + text_width(info, 10.0_dp, face_regular) + 30
                end associate
            end do
        end do
    end subroutine compiler_key

    subroutine benchmark_command()
        character(:), allocatable :: command
        integer :: cut, limit
        logical :: results

        command = 'pixi run -e "$compiler" fpm run --features benchmark-'//component// &
                  ",release --example benchmark-"//component//" --"
        associate (r => report%run(report%at(1, reference)))
            results = interactions .and. r%unit == "results"
            if (r%unit == "annulus" .and. component == "render") then
                command = command//' --geometry "annulus-$geometry"'
            else if (.not. results .and. r%geometry /= "" .and. r%unit /= "native") then
                command = command//' --geometry "$geometry"'
            end if
            if (len(r%arguments) > 0) command = command//" "//r%arguments
            if (interactions) command = command//' --interactions "$output"'
            if (interactions .and. r%unit == "trace") command = command//' --trace "$trace"'
        end associate
        if (component == "studio" .and. .not. results) command = command//' --project "$project"'
        call label(margin, y, "Run example", 11.0_dp, ink, .true.)
        ! Wrap before options, or inside a long list without adding whitespace.
        limit = int((w - margin - left)/text_width("M", 11.0_dp, face_mono))
        do while (len(command) > limit)
            cut = index(command(:limit + 1), " --", back=.true.)
            if (cut == 0) cut = index(command(:limit - 1), ",", back=.true.)
            if (cut == 0) cut = limit - 1
            call label(left, y, command(:cut)//achar(92), 11.0_dp, ink, family="monospace")
            command = command(cut + 1:)
            y = y + 14
        end do
        call label(left, y, command, 11.0_dp, ink, family="monospace")
    end subroutine benchmark_command

    subroutine footnote(s)
        character(*), intent(in) :: s
        y = y + 15
        call label(margin, y, s, 10.0_dp, muted)
    end subroutine footnote

    subroutine section(kind, rows, first, final)
        integer, intent(in), optional :: first, final
        integer, intent(in) :: kind, rows(:)
        integer :: cols(metrics), j, k, n, b, c, m, offset
        character(32) :: titles(metrics), units(metrics)
        character(:), allocatable :: heading, category, previous, s
        logical :: include(metrics)
        real(dp) :: x, top, stride, length, extent(metrics), last, cy, rh
        real(dp) :: v, lo, hi, xend, spacing, pitch, bar_height, last_key
        type(wrapped_lines_t) :: lines

        titles = ""
        units = ""
        include = .false.
        offset = 0
        select case (kind)
        case (series)
            if (component == "core") then
                heading = display_name(report%run(report%at(1, rows(1)))%category)
                titles(1:2) = [character(32) :: "Elapsed time", "Speedup"]
                units(1:2) = [character(32) :: "ms", "relative to first build"]
                include(1) = .true.
                include(2) = nb > 1
            else
                titles(:11) = [character(32) :: "Scene construction", "Scene refit", "Ray queries", "Image sampling", &
                               "Denoising", "Sampling rate", "Query rate", "Raw RMS error", "Raw maximum error", &
                               "Filtered RMS error", "Filtered maximum error"]
                titles(12:16) = [character(32) :: "Scene storage", "Geometry preparation", "Shadow throughput", &
                                  "Maximum depth error", "Maximum normal error"]
                units(12:16) = [character(32) :: "KiB", "ms", "million rays/s", "model units", "degrees"]
                titles(17) = "Silhouette mismatches"
                units(17) = "pixels"
                units(:5) = "ms"
                units(6) = "million samples/s"
                units(7) = "million rays/s"
                units(8:11) = "linear RGB"
                include(first) = .true.
                select case (first)
                case (1:2, 12:13)
                    heading = "Acceleration structure"
                case (3:5)
                    heading = "Rendering"
                case (6:7, 14)
                    heading = "Throughput"
                case default
                    heading = "Reference comparison"
                end select
            end if
        case (interaction)
            heading = "Viewport actions"
            if (report%run(1)%unit == "results") heading = "Simulation and playback"
            if (report%run(1)%unit == "trace") heading = "Actions during Trace"
            titles(:5) = [character(32) :: "First pass", "P50 feedback", "P95 feedback", "Longest event", "Scene redraw"]
            units(:4) = "ms"
            units(5) = "% of repetitions"
            include(:5) = .true.
        case (speed)
            heading = "Configuration"
            titles(:8) = metric
            titles(9:11) = [character(32) :: "First settled view", "Camera settle", "Picking"]
            units(9:11) = [character(32) :: "ms", "mean ms/view", "mean us/ray"]
            units(:4) = "frames/s"
            units(5:7) = "ms"
            units(8) = "MiB"
            include(:8) = [report%show, .true., .true., .true., memory]
            if (first == 9) include(9:11) = .true.
            include(:first - 1) = .false.
            include(final + 1:) = .false.
            if (columns < 8) then
                if (first <= 4) then
                    heading = "Navigation speed"
                else
                    heading = "Frame time"
                    if (include(8)) heading = "Peak memory"
                    if (include(8) .and. any(include(5:7))) heading = "Frame time and memory"
                end if
            end if
            if (first == 9) heading = "Interaction"
        case (scaling)
            heading = "OpenMP speedup"
            titles(:4) = motions
            units(:4) = "relative to 1 thread"
            include(:4) = report%show
        case (wall, workers)
            if (kind == wall) then
                heading = "Stage wall times"
            else
                heading = "Worker totals"
                offset = 6
            end if
            titles(:stage_count) = stage_names
            units = "mean ms/frame"
            do k = 1 + offset, 6 + offset
                include(k) = any(report%run(:nb*nc)%stage(k) > 0) .and. all(report%run(:nb*nc)%stage(k) >= 0)
            end do
        case default
            return
        end select
        n = count(include)
        if (n == 0) return
        cols(:n) = pack([(k, k=1, metrics)], include)
        stride = (w - left - margin)/n
        length = stride - 44
        row_count = row_count + size(rows)
        pitch = 11 + 0.78_dp*extra/nb
        bar_height = 0.69_dp*pitch
        spacing = max(22, nb*11 + 7) + extra
        extent = 0
        do j = 1, n
            k = cols(j)
            do c = 1, size(rows)
                do b = 1, nb
                    call measure(kind, rows(c), b, k, v, lo, hi)
                    extent(k) = max(extent(k), hi)
                end do
            end do
        end do
        if (kind == speed) then
            extent(:4) = maxval([(maxval(report%run(j)%high), j=1, nb*nc)])
            extent(5:7) = maxval([(maxval(report%run(j)%latency), j=1, nb*nc)])
        else if (kind == scaling) then
            extent(:4) = maxval(extent(:4))
        end if
        call label(margin, y, heading, 12.0_dp, ink, .true.)
        if (kind == series) then
            if (component == "core") then
                call label(margin, y + 15, "Work per repetition", 9.5_dp, muted)
            else if (any(include(6:7))) then
                call label(margin, y + 15, "Higher is better", 9.5_dp, muted)
            else
                call label(margin, y + 15, "Lower is better", 9.5_dp, muted)
            end if
        else if (kind == speed) then
            if (any(include(:4))) then
                call label(margin, y + 15, "Higher FPS is better", 9.5_dp, muted)
            else
                call label(margin, y + 15, "Lower is better", 9.5_dp, muted)
            end if
        else if (kind == scaling) then
            call label(margin, y + 15, "Requested threads", 9.5_dp, muted)
        else
            call label(margin, y + 15, "Independent scales", 9.5_dp, muted)
        end if
        top = y + 38
        do j = 1, n
            k = cols(j)
            x = left + (j - 1)*stride
            call label(x + length/2, y, titles(k), 11.2_dp, ink, .true., "center")
            call label(x + length/2, y + 15, units(k), 9.5_dp, muted, align="center")
            extent(k) = axis_limit(extent(k))
            if (kind == interaction .and. k == 5) extent(k) = 100
        end do
        ! Determine the exact baseline of every row before placing the grid.
        last = top + 4
        previous = ""
        do m = 1, 2
            y = top + 4
            last_key = top
            if (m == 2 .and. drawing) then
                do j = 1, n
                    k = cols(j)
                    x = left + (j - 1)*stride
                    call scale_axis(x, top, last, length, extent(k), size(rows) > 10)
                end do
            end if
            previous = ""
            do c = 1, size(rows)
                call row_caption(kind, rows(c), cols(1), category, s)
                if (category /= previous) then
                    y = y + 15
                    if (m == 2 .and. drawing) then
                        call label(margin, y, category, 11.0_dp, ink, .true.)
                        if (y - last_key > 650 .and. last - y > 170) then
                            call box(left - 1, y - 7, w - margin - left + 1, 14.0_dp, "#ffffff")
                            do j = 1, n
                                k = cols(j)
                                x = left + (j - 1)*stride
                                call label(x + length/2, y, titles(k), 9.2_dp, muted, .true., "center")
                            end do
                            last_key = y
                        else
                            call box(left, y, w - margin - left, 0.5_dp, rule)
                        end if
                    end if
                    previous = category
                    y = y + 5
                end if
                call wrap_text(s, 25, lines)
                rh = max(spacing, 12.0_dp*lines%n + 6)
                if (m == 2 .and. drawing) then
                    do j = 1, lines%n
                        cy = y + rh/2 + 12*(j - 0.5_dp*(1 + lines%n))
                        call label(margin + 7, cy, lines%lines(j), 10.4_dp, ink)
                    end do
                    do j = 1, n
                        k = cols(j)
                        x = left + (j - 1)*stride
                        do b = 1, nb
                            cy = y + rh/2 + pitch*(b - 0.5_dp*(nb + 1))
                            call measure(kind, rows(c), b, k, v, lo, hi)
                            call bar(b, x, cy, length*v/extent(k), bar_height)
                            xend = x + length*hi/extent(k)
                            if (hi - lo > 1.0e-8_dp) call whisker(x + length*lo/extent(k), xend, cy)
                            if (kind == scaling .or. (kind == series .and. component == "core" .and. k == 2)) then
                                s = ratio(v)
                            else
                                s = amount(v)
                            end if
                            call label(xend + 3, cy, s, 9.0_dp, ink, background=.true.)
                        end do
                    end do
                end if
                y = y + rh
            end do
            last = y + 3
        end do
        y = last + merge(41, 26, size(rows) > 10)
    end subroutine section

    subroutine measure(kind, c, b, k, v, lo, hi)
        integer, intent(in) :: kind, c, b, k
        real(dp), intent(out) :: v, lo, hi
        associate (r => report%run(report%at(b, c)))
            select case (kind)
            case (series)
                if (component == "core" .and. k == 2) then
                    v = report%run(report%at(1, c))%values(1)/r%values(1)
                else
                    v = r%values(k)
                    lo = r%minimum(k)
                    hi = r%maximum(k)
                    return
                end if
            case (interaction)
                v = r%values(k)
            case (scaling)
                v = r%fps(k)/report%run(report%at(b, baseline))%fps(k)
            case (wall, workers)
                v = r%stage(k)
            case default
                select case (k)
                case (1:4)
                    v = r%fps(k)
                    lo = r%low(k)
                    hi = r%high(k)
                    return
                case (5:7)
                    v = r%latency(k - 4)
                case (9:11)
                    v = r%values(k - 8)
                case default
                    v = r%peak
                end select
            end select
        end associate
        lo = v
        hi = v
    end subroutine measure

    function display_name(id) result(name)
        character(*), intent(in) :: id
        character(:), allocatable :: name
        integer :: j
        name = trim(id)
        do j = 1, len(name)
            if (name(j:j) == "-") name(j:j) = " "
        end do
        if (name(1:1) >= "a" .and. name(1:1) <= "z") name(1:1) = achar(iachar(name(1:1)) - 32)
        j = index(name, "Iga")
        if (j > 0) name(j:j + 2) = "IGA"
        j = index(name, "nurbs")
        if (j > 0) name(j:j + 4) = "NURBS"
        j = index(name, "bspline")
        if (j > 0) name = name(:j - 1)//"B-spline"//name(j + 7:)
    end function display_name

    subroutine row_caption(kind, c, column, category, s)
        integer, intent(in) :: kind, c, column
        character(:), allocatable, intent(out) :: category, s
        associate (r => report%run(report%at(1, c)), a => report%run(report%at(1, c))%settings)
            if (kind == series) then
                category = ""
                if (component == "core") then
                    s = display_name(r%label)//" / "//trim(format_int_commas(r%work))//" "//trim(r%unit)
                    if (r%work == 1 .and. s(len(s):) == "s") s = s(:len(s) - 1)
                else
                    select case (column)
                    case (1:2, 12:13)
                        s = "Rational canopy + mesh"
                        if (r%unit == "annulus") s = "Annular extrusion"
                        if (r%unit == "native") s = trim(format_int_commas(r%work))//" quads"
                    case (3, 7, 14:16)
                        s = trim(format_int_commas(r%queries))//" rays"
                    case (4, 6)
                        s = num(a%samples_per_pixel)//" spp limit"
                    case (5, 17)
                        s = trim(format_int_commas(int(a%width, i64)*a%height))//" pixels"
                    case default
                        s = "Linear RGB reference"
                    end select
                end if
                return
            end if
            category = trim(r%category)
            s = trim(r%label)
            if (kind == interaction) then
                s = display_name(r%label)
                return
            end if
            if (kind == scaling) then
                category = ""
                s = trim(a%omp_num_threads)
                return
            end if
            if (r%id == "geometry" .or. r%id == "render") s = s//" / "//num(a%samples_per_pixel)//" spp"
            if (len_trim(r%id) == 0) then
                s = trim(adjustl(a%setting_label))
                if (len(s) == 0) s = "Geometry"
                if (a%mesh_visible == 1 .and. index(s, "[Meshes only]") == 0) s = s//" + meshes"
                if (a%adaptive == 0) s = s//" / adaptive off"
                if (a%target_fps > 0) s = s//" / Auto FPS "//setting_text(a%target_fps)
                if (nc > 1) then
                    s = s//" / "//num(a%samples_per_pixel)//" spp"
                    if (any(report%run(report%at(1, :))%settings%spacing /= a%spacing)) then
                      s = s//" / spacing "//setting_text(a%spacing)//" px"
                    end if
                    if (any(report%run(report%at(1, :))%settings%tolerance /= a%tolerance)) then
                      s = s//" / tolerance "//setting_text(a%tolerance)//" px"
                    end if
                    if (any(report%run(report%at(1, :))%settings%omp_num_threads /= a%omp_num_threads)) then
                      s = s//" / threads "//trim(a%omp_num_threads)
                    end if
                end if
            end if
        end associate
    end subroutine row_caption

    function ratio(v) result(s)
        real(dp), intent(in) :: v
        character(32) :: s
        if (v < 0.01_dp .or. v >= 10000) then
            s = amount(v)//"x"
        else
            write (s, '(f10.2,"x")') v
            s = adjustl(s)
        end if
    end function ratio

    ! Three equal, zero-based intervals. All motion columns share a scale,
    ! as do the three percentiles, even when only one view is requested.
    real(dp) function axis_limit(high)
        real(dp), intent(in) :: high
        real(dp), parameter :: steps(*) = [1.0_dp, 1.2_dp, 1.5_dp, 2.0_dp, 2.5_dp, &
                                           3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp, 8.0_dp, 10.0_dp]
        real(dp) :: unit
        if (high == 0) then
            axis_limit = 1
            return
        end if
        unit = 10.0_dp**floor(log10(max(1.0e-12_dp, high)/3))
        axis_limit = 3*unit*minval(steps, mask=3*unit*steps >= high*(1.0_dp - 1.0e-12_dp))
    end function axis_limit

    subroutine scale_axis(x, top, bottom, length, limit, repeat_ticks)
        real(dp), intent(in) :: x, top, bottom, length, limit
        logical, intent(in) :: repeat_ticks
        real(dp) :: pos
        character(:), allocatable :: tick
        integer :: j, intervals
        intervals = 3
        if (limit < 0.03_dp .or. limit > 3000) intervals = 2
        if (interactions .and. limit == 100) intervals = 4
        do j = 0, intervals
            pos = x + length*j/intervals
            tick = setting_text(limit*j/intervals)
            if (len(tick) > 6) tick = amount(limit*j/intervals)
            call box(pos, top, 0.5_dp, bottom - top, merge(rule, grid, j == 0))
            call label(pos, top - 7, tick, 8.8_dp, muted, align="center")
            if (repeat_ticks) call label(pos, bottom + 9, tick, 8.8_dp, muted, align="center")
        end do
        call box(x, top, length, 0.6_dp, ink)
        call box(x, bottom, length, 0.6_dp, ink)
    end subroutine scale_axis

    subroutine whisker(a, b, cy)
        real(dp), intent(in) :: a, b, cy
        integer :: j
        real(dp) :: size
        character(7) :: colour
        do j = 1, 2
            size = merge(1.8_dp, 0.8_dp, j == 1)
            colour = merge("#ffffff", ink, j == 1)
            call box(a, cy - size/2, b - a, size, colour)
            call box(a - size/2, cy - 2.5_dp, size, 5.0_dp, colour)
            call box(b - size/2, cy - 2.5_dp, size, 5.0_dp, colour)
        end do
    end subroutine whisker
end program plot_benchmark
