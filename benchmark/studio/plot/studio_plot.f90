!> Compare ForCAD Studio benchmark CSVs with Fortran and fplotlib.
program studio_plot
    use, intrinsic :: iso_fortran_env, only: i64 => int64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fplotlib, only: dp, axes, clf, rc, figure, add_axes, axis, xlim, ylim, &
                        axhspan, axhline, hlines, text, title, spines, tick_params, &
                        set_axisbelow, locator_params, grid, xticks, yticks, tick_format, &
                        bar, bar_label, add_rectangle, savefig
    implicit none

    ! Palette and UTF-8 glyphs
    character(len=*), parameter :: INK   = "#102b42"
    character(len=*), parameter :: MUTED = "#405c72"
    character(len=*), parameter :: GRID_COLOR = "#dbe5ed"
    character(len=*), parameter :: BASELINE_COLOR = "#849aab"
    character(len=*), parameter :: ACCENT_COLOR = "#27c4b8"
    character(len=*), parameter :: SUBTITLE_COLOR = "#88e3da"
    character(len=*), parameter :: TABLE_HEADER_BG = "#e9f0f5"
    character(len=*), parameter :: FOOTER_BG = "#f3f7fa"

    character(len=2), parameter :: U_DOT   = achar(194)//achar(183)               ! U+00B7 middle dot
    character(len=2), parameter :: U_TIMES = achar(195)//achar(151)               ! U+00D7 multiplication sign
    character(len=3), parameter :: U_EMDASH = achar(226)//achar(128)//achar(148)  ! U+2014 em dash

    integer, parameter :: MAX_RUNS = 32
    integer, parameter :: MAX_COLS = 40
    integer, parameter :: MAX_LINES = 16
    integer, parameter :: MAX_REPS = 128

    type :: settings_t
        character(len=256) :: project = ""
        character(len=64)  :: studio_version = ""
        character(len=32)  :: omp_num_threads = ""
        integer :: width = 0, height = 0
        integer :: visible_curves = 0, visible_surfaces = 0, visible_volumes = 0
        integer :: mesh_visible = 0
        integer :: repeats = 0, frames_per_action = 0, samples_per_pixel = 0
    end type settings_t

    type :: run_t
        character(len=64)   :: name = ""
        character(len=64)   :: version = ""
        character(len=1024) :: flags = ""
        type(settings_t)    :: settings
        ! Views: 1 = fit ("Opening view"), 2 = close ("Close-up")
        ! Actions: 1 = orbit, 2 = zoom
        logical             :: has_view(2) = .false.
        real(dp)            :: scales(2) = 0.0_dp
        real(dp)            :: peak = 0.0_dp
        real(dp)            :: fps(2, 2) = 0.0_dp
        real(dp)            :: fps_min(2, 2) = 0.0_dp
        real(dp)            :: fps_max(2, 2) = 0.0_dp
        integer(i64)        :: work_points(2) = 0_i64
        integer(i64)        :: work_quads(2) = 0_i64
    end type run_t

    type :: wrapped_lines_t
        integer :: n = 0
        character(len=256) :: lines(MAX_LINES) = ""
    end type wrapped_lines_t

    character(len=512) :: csv_paths(MAX_RUNS), output_dir
    type(run_t) :: runs(MAX_RUNS)
    integer :: n_runs, i, j, cnt

    call parse_cli(csv_paths, n_runs, output_dir)
    do i = 1, n_runs
        call read_run(trim(csv_paths(i)), runs(i))
    end do

    do i = 2, n_runs
        call check_matching_runs(trim(csv_paths(1)), runs(1), trim(csv_paths(i)), runs(i))
    end do

    ! Disambiguate duplicate compiler names
    do i = 1, n_runs
        cnt = 0
        do j = 1, n_runs
            if (trim(runs(j)%name) == trim(runs(i)%name)) cnt = cnt + 1
        end do
        if (cnt > 1) then
            runs(i)%name = trim(runs(i)%name)//" "//U_DOT//" "//trim(int_to_str(i))
        end if
    end do

    call ensure_dir(trim(output_dir))
    call draw_comparison(runs(1:n_runs), trim(output_dir))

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

    pure function to_lower(s) result(res)
        character(len=*), intent(in) :: s
        character(len=len(s)) :: res
        integer :: i, ic
        res = s
        do i = 1, len(s)
            ic = iachar(s(i:i))
            if (ic >= iachar("A") .and. ic <= iachar("Z")) then
                res(i:i) = achar(ic + 32)
            end if
        end do
    end function to_lower

    pure function int_to_str(val) result(s)
        integer, intent(in) :: val
        character(len=32) :: s
        write(s, "(i0)") val
    end function int_to_str

    pure function format_int_commas(val) result(s)
        integer(i64), intent(in) :: val
        character(len=64) :: s
        character(len=32) :: raw
        integer :: n, i, pos, rem
        logical :: neg

        neg = val < 0_i64
        write(raw, "(i0)") abs(val)
        raw = adjustl(raw)
        n = len_trim(raw)
        s = ""
        pos = 1
        if (neg) then
            s(1:1) = "-"
            pos = 2
        end if
        do i = 1, n
            s(pos:pos) = raw(i:i)
            pos = pos + 1
            rem = n - i
            if (rem > 0 .and. mod(rem, 3) == 0) then
                s(pos:pos) = ","
                pos = pos + 1
            end if
        end do
    end function format_int_commas

    pure function format_real_commas_1(val) result(s)
        real(dp), intent(in) :: val
        character(len=64) :: s
        character(len=32) :: raw
        integer :: dot
        integer(i64) :: whole
        write(raw, "(f24.1)") val
        raw = adjustl(raw)
        dot = index(raw, ".")
        read(raw(1:dot-1), *) whole
        s = trim(format_int_commas(whole))//raw(dot:len_trim(raw))
    end function format_real_commas_1

    pure function format_fps_label(v) result(s)
        real(dp), intent(in) :: v
        character(len=32) :: s
        if (v >= 1.0_dp) then
            write(s, "(f16.1)") v
        else
            write(s, "(g12.2)") v
        end if
        s = adjustl(s)
    end function format_fps_label

    subroutine parse_csv_line(line, fields, n_fields)
        character(len=*), intent(in) :: line
        character(len=4096), intent(out) :: fields(:)
        integer, intent(out) :: n_fields
        integer :: i, nlen, pos
        logical :: in_quotes
        character(len=1) :: ch

        n_fields = 1
        fields(1) = ""
        pos = 0
        in_quotes = .false.
        nlen = len_trim(line)

        ! Strip trailing CR if present
        if (nlen > 0) then
            if (iachar(line(nlen:nlen)) == 13) nlen = nlen - 1
        end if

        i = 1
        do while (i <= nlen)
            ch = line(i:i)
            if (in_quotes) then
                if (ch == '"') then
                    if (i < nlen .and. line(i+1:i+1) == '"') then
                        pos = pos + 1
                        if (pos <= len(fields(n_fields))) fields(n_fields)(pos:pos) = '"'
                        i = i + 2
                        cycle
                    else
                        in_quotes = .false.
                    end if
                else
                    pos = pos + 1
                    if (pos <= len(fields(n_fields))) fields(n_fields)(pos:pos) = ch
                end if
            else
                if (ch == '"') then
                    in_quotes = .true.
                else if (ch == ',') then
                    n_fields = n_fields + 1
                    if (n_fields > size(fields)) call fail("CSV row has too many columns")
                    fields(n_fields) = ""
                    pos = 0
                else
                    pos = pos + 1
                    if (pos <= len(fields(n_fields))) fields(n_fields)(pos:pos) = ch
                end if
            end if
            i = i + 1
        end do
    end subroutine parse_csv_line

    subroutine extract_version(text, ver)
        character(len=*), intent(in) :: text
        character(len=64), intent(out) :: ver
        integer :: i, j, k, n
        logical :: found_dot

        ver = ""
        n = len_trim(text)
        i = 1
        do while (i <= n)
            if (is_digit(text(i:i))) then
                j = i
                do while (j <= n .and. is_digit(text(j:j)))
                    j = j + 1
                end do
                found_dot = (j < n .and. text(j:j) == "." .and. is_digit(text(j+1:j+1)))
                if (found_dot) then
                    k = j + 1
                    do while (k <= n .and. is_ver_char(text(k:k)))
                        k = k + 1
                    end do
                    ver = text(i:k-1)
                    return
                end if
                i = j
            else
                i = i + 1
            end if
        end do
    end subroutine extract_version

    pure logical function is_digit(ch)
        character(len=1), intent(in) :: ch
        is_digit = (ch >= "0" .and. ch <= "9")
    end function is_digit

    pure logical function is_ver_char(ch)
        character(len=1), intent(in) :: ch
        is_ver_char = (ch >= "0" .and. ch <= "9") .or. &
                      (ch >= "a" .and. ch <= "z") .or. &
                      (ch >= "A" .and. ch <= "Z") .or. &
                      ch == "_" .or. ch == "." .or. ch == "-"
    end function is_ver_char

    subroutine detect_compiler(description, options, name, version)
        character(len=*), intent(in) :: description, options
        character(len=64), intent(out) :: name, version
        character(len=512) :: low
        integer :: p, p2, p3, sp

        call extract_version(description, version)
        low = to_lower(trim(description))

        if (index(low, "nvidia") > 0 .and. index(low, "flang") > 0) then
            name = "NVIDIA"
            p = index(options, "/hpc_sdk/")
            if (p > 0) then
                p2 = index(options(p+9:), "/")
                if (p2 > 0) then
                    p2 = p + 9 + p2
                    p3 = index(options(p2:), "/compilers/")
                    if (p3 > 1) then
                        version = options(p2:p2+p3-2)
                        return
                    end if
                end if
            end if
            version = "Flang "//trim(version)
            return
        end if

        if (index(low, "gcc") > 0 .or. index(low, "gfortran") > 0) then
            name = "GNU Fortran"
        else if (index(low, "intel") > 0) then
            name = "Intel ifx"
        else if (index(low, "flang") > 0) then
            name = "LLVM Flang"
        else if (index(low, "lfortran") > 0) then
            name = "LFortran"
        else if (index(low, "nvfortran") > 0 .or. index(low, "nvidia") > 0) then
            name = "NVIDIA"
        else
            sp = index(trim(adjustl(description)), " ")
            if (sp > 1) then
                name = adjustl(description(1:sp-1))
            else
                name = adjustl(description)
            end if
        end if
    end subroutine detect_compiler

    subroutine filter_display_flags(options, out_flags)
        character(len=*), intent(in) :: options
        character(len=1024), intent(out) :: out_flags
        integer :: i, j, k, n, m
        character(len=256) :: tok, next_tok
        logical :: keep

        out_flags = ""
        n = len_trim(options)
        i = 1
        do while (i <= n)
            do while (i <= n .and. options(i:i) <= " ")
                i = i + 1
            end do
            if (i > n) exit
            j = i
            do while (j <= n .and. options(j:j) > " ")
                j = j + 1
            end do
            tok = options(i:j-1)
            i = j

            ! Handle two-token "-fp-model <mode>"
            if (trim(tok) == "-fp-model") then
                k = i
                do while (k <= n .and. options(k:k) <= " ")
                    k = k + 1
                end do
                if (k <= n) then
                    m = k
                    do while (m <= n .and. options(m:m) > " ")
                        m = m + 1
                    end do
                    next_tok = options(k:m-1)
                    tok = trim(tok)//" "//trim(next_tok)
                    i = m
                end if
            end if

            keep = flag_matches(trim(tok))
            if (keep) then
                if (len_trim(out_flags) == 0) then
                    out_flags = trim(tok)
                else
                    out_flags = trim(out_flags)//" "//trim(tok)
                end if
            end if
        end do

        if (len_trim(out_flags) == 0) out_flags = U_EMDASH
    end subroutine filter_display_flags

    pure logical function flag_matches(tok)
        character(len=*), intent(in) :: tok
        integer :: i, l
        character(len=16), parameter :: prefixes(21) = [ &
            "-O        ", "/O        ", "-g        ", "-ipo      ", "-flto     ", &
            "-march    ", "-mcpu     ", "-mtune    ", "-K        ", "-fast     ", &
            "--fast    ", "-fp-      ", "/fp:      ", "-ffp-     ", "-ffast-   ", &
            "--no-fast-", "-mp       ", "-fopenmp  ", "-qopenmp  ", "/Qopenmp  ", &
            "--openmp  " ]
        ! Note: matches plot.py groups (plus --openmp is omitted in plot.py; keep exact parity!)
        flag_matches = .false.
        do i = 1, 20
            l = len_trim(prefixes(i))
            if (len(tok) >= l) then
                if (tok(1:l) == prefixes(i)(1:l)) then
                    flag_matches = .true.
                    return
                end if
            end if
        end do
    end function flag_matches

    subroutine parse_int(s, val, path)
        character(len=*), intent(in) :: s, path
        integer, intent(out) :: val
        integer :: ios
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid integer value '"//trim(s)//"'")
    end subroutine parse_int

    subroutine parse_i64(s, val, path)
        character(len=*), intent(in) :: s, path
        integer(i64), intent(out) :: val
        integer :: ios
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid integer value '"//trim(s)//"'")
    end subroutine parse_i64

    subroutine parse_real(s, val, path)
        character(len=*), intent(in) :: s, path
        real(dp), intent(out) :: val
        integer :: ios
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid numeric value '"//trim(s)//"'")
    end subroutine parse_real

    subroutine read_run(path, run)
        character(len=*), intent(in) :: path
        type(run_t), intent(out) :: run
        integer :: u, ios, n_hdr, n_f, line_num, col_idx(24)
        character(len=8192) :: line
        character(len=4096) :: hdr(MAX_COLS), fields(MAX_COLS)
        character(len=256) :: col_names(24)
        character(len=256) :: comp_desc
        character(len=4096) :: comp_opts
        type(settings_t) :: cur_s
        logical :: has_meta
        integer :: iv, ia, rep, frame, n_reps, n_frames, r
        real(dp) :: scale_val, elapsed, render_t, rss
        integer(i64) :: pts, quads
        real(dp) :: rep_sum(2, 2, MAX_REPS), total_sum(2, 2)
        integer :: rep_cnt(2, 2, MAX_REPS), total_cnt(2, 2)
        real(dp) :: pass_fps, mn, mx

        col_names = [ character(len=256) :: &
            "compiler", "options", "view", "action", "rep", "frame", &
            "elapsed_ms", "render_ms", "peak_mib", "start_scale", &
            "projected_points", "display_quads", "project", "studio_version", &
            "omp_num_threads", "width", "height", "visible_curves", &
            "visible_surfaces", "visible_volumes", "mesh_visible", &
            "repeats", "frames_per_action", "samples_per_pixel" ]

        open(newunit=u, file=path, status="old", action="read", iostat=ios)
        if (ios /= 0) call fail("Cannot open CSV file: "//path)

        read(u, "(a)", iostat=ios) line
        if (ios /= 0) call fail(path//": empty CSV file")
        ! Strip UTF-8 BOM if present
        if (len_trim(line) >= 3) then
            if (iachar(line(1:1)) == 239 .and. iachar(line(2:2)) == 187 .and. iachar(line(3:3)) == 191) then
                line = line(4:)
            end if
        end if

        call parse_csv_line(line, hdr, n_hdr)
        col_idx = 0
        do r = 1, 24
            do iv = 1, n_hdr
                if (trim(hdr(iv)) == trim(col_names(r))) then
                    col_idx(r) = iv
                    exit
                end if
            end do
            if (col_idx(r) == 0) call fail(path//": missing column "//trim(col_names(r)))
        end do

        has_meta = .false.
        rep_sum = 0.0_dp
        rep_cnt = 0
        total_sum = 0.0_dp
        total_cnt = 0
        run%peak = 0.0_dp
        line_num = 1

        do
            read(u, "(a)", iostat=ios) line
            if (ios /= 0) exit
            if (len_trim(line) == 0) cycle
            line_num = line_num + 1
            call parse_csv_line(line, fields, n_f)
            if (n_f /= n_hdr) call fail(path//": malformed CSV row "//trim(int_to_str(line_num)))

            cur_s%project = trim(fields(col_idx(13)))
            cur_s%studio_version = trim(fields(col_idx(14)))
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

            if (.not. has_meta) then
                comp_desc = trim(fields(col_idx(1)))
                comp_opts = trim(fields(col_idx(2)))
                run%settings = cur_s
                has_meta = .true.
            else
                if (trim(fields(col_idx(1))) /= trim(comp_desc) .or. &
                    trim(fields(col_idx(2))) /= trim(comp_opts) .or. &
                    .not. settings_equal(cur_s, run%settings)) then
                    call fail(path//": inconsistent project, compiler or settings")
                end if
            end if

            select case (trim(fields(col_idx(3))))
            case ("fit");   iv = 1
            case ("close"); iv = 2
            case default;   call fail(path//": unknown view "//trim(fields(col_idx(3))))
            end select

            select case (trim(fields(col_idx(4))))
            case ("orbit"); ia = 1
            case ("zoom");  ia = 2
            case default;   call fail(path//": unknown action "//trim(fields(col_idx(4))))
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
            if (.not. run%has_view(iv)) then
                run%has_view(iv) = .true.
                run%scales(iv) = scale_val
            else if (abs(run%scales(iv) - scale_val) > 1.0e-9_dp) then
                call fail(path//": inconsistent starting zoom")
            end if

            if (.not. ieee_is_finite(elapsed) .or. .not. ieee_is_finite(render_t) .or. &
                .not. ieee_is_finite(rss) .or. elapsed <= 0.0_dp .or. render_t < 0.0_dp) then
                call fail(path//": invalid timing or memory value")
            end if

            if (rep < 1 .or. rep > MAX_REPS) call fail(path//": repeat index out of range")
            if (pts < 0_i64 .or. quads < 0_i64) call fail(path//": negative render count")

            run%work_points(iv) = run%work_points(iv) + pts
            run%work_quads(iv)  = run%work_quads(iv)  + quads
            rep_sum(iv, ia, rep) = rep_sum(iv, ia, rep) + elapsed
            rep_cnt(iv, ia, rep) = rep_cnt(iv, ia, rep) + 1
            total_sum(iv, ia) = total_sum(iv, ia) + elapsed
            total_cnt(iv, ia) = total_cnt(iv, ia) + 1
            if (rss > run%peak) run%peak = rss
        end do
        close(u)

        if (.not. has_meta .or. len_trim(comp_desc) == 0) call fail(path//": no benchmark samples")
        if (len_trim(run%settings%project) == 0 .or. len_trim(run%settings%studio_version) == 0 .or. &
            min(run%settings%width, run%settings%height, run%settings%samples_per_pixel) < 1) then
            call fail(path//": missing project, version or viewport information")
        end if

        call detect_compiler(trim(comp_desc), trim(comp_opts), run%name, run%version)
        call filter_display_flags(trim(comp_opts), run%flags)

        n_reps = run%settings%repeats
        n_frames = run%settings%frames_per_action
        do iv = 1, 2
            if (.not. run%has_view(iv)) cycle
            do ia = 1, 2
                if (total_cnt(iv, ia) /= n_reps * n_frames) then
                    call fail(path//": incomplete samples for view/action")
                end if
                run%fps(iv, ia) = 1000.0_dp / (total_sum(iv, ia) / real(total_cnt(iv, ia), dp))
                mn = huge(1.0_dp)
                mx = 0.0_dp
                do r = 1, n_reps
                    if (rep_cnt(iv, ia, r) /= n_frames) then
                        call fail(path//": incomplete pass samples")
                    end if
                    pass_fps = 1000.0_dp / (rep_sum(iv, ia, r) / real(n_frames, dp))
                    if (pass_fps < mn) mn = pass_fps
                    if (pass_fps > mx) mx = pass_fps
                end do
                run%fps_min(iv, ia) = mn
                run%fps_max(iv, ia) = mx
            end do
        end do
    end subroutine read_run

    pure logical function settings_equal(a, b)
        type(settings_t), intent(in) :: a, b
        settings_equal = (trim(a%project) == trim(b%project)) .and. &
                         (trim(a%studio_version) == trim(b%studio_version)) .and. &
                         (trim(a%omp_num_threads) == trim(b%omp_num_threads)) .and. &
                         (a%width == b%width) .and. (a%height == b%height) .and. &
                         (a%visible_curves == b%visible_curves) .and. &
                         (a%visible_surfaces == b%visible_surfaces) .and. &
                         (a%visible_volumes == b%visible_volumes) .and. &
                         (a%mesh_visible == b%mesh_visible) .and. &
                         (a%repeats == b%repeats) .and. &
                         (a%frames_per_action == b%frames_per_action) .and. &
                         (a%samples_per_pixel == b%samples_per_pixel)
    end function settings_equal

    subroutine check_matching_runs(path1, r1, path2, r2)
        character(len=*), intent(in) :: path1, path2
        type(run_t), intent(in) :: r1, r2
        integer :: iv
        if (.not. settings_equal(r1%settings, r2%settings)) then
            call fail(path2//" differs from "//path1//" in benchmark settings")
        end if
        do iv = 1, 2
            if (r1%has_view(iv) .neqv. r2%has_view(iv)) then
                call fail("Use matching views and starting zoom levels.")
            end if
            if (r1%has_view(iv) .and. abs(r1%scales(iv) - r2%scales(iv)) > 1.0e-9_dp) then
                call fail("Use matching views and starting zoom levels.")
            end if
        end do
    end subroutine check_matching_runs

    subroutine wrap_text(text, max_width, res)
        character(len=*), intent(in) :: text
        integer, intent(in) :: max_width
        type(wrapped_lines_t), intent(out) :: res
        integer :: i, j, n
        character(len=256) :: word, cur

        res%n = 0
        cur = ""
        n = len_trim(text)
        i = 1
        do while (i <= n)
            do while (i <= n .and. text(i:i) <= " ")
                i = i + 1
            end do
            if (i > n) exit
            j = i
            do while (j <= n .and. text(j:j) > " ")
                j = j + 1
            end do
            word = text(i:j-1)
            i = j

            if (len_trim(cur) == 0) then
                cur = trim(word)
            else if (len_trim(cur) + 1 + len_trim(word) <= max_width) then
                cur = trim(cur)//" "//trim(word)
            else
                res%n = res%n + 1
                if (res%n <= MAX_LINES) res%lines(res%n) = trim(cur)
                cur = trim(word)
            end if
        end do
        if (len_trim(cur) > 0) then
            res%n = res%n + 1
            if (res%n <= MAX_LINES) res%lines(res%n) = trim(cur)
        end if
        if (res%n == 0) then
            res%n = 1
            res%lines(1) = ""
        end if
    end subroutine wrap_text

    subroutine build_workload_str(s, res)
        type(settings_t), intent(in) :: s
        character(len=128), intent(out) :: res
        integer :: counts(3), n_vis, i
        character(len=16) :: kinds(3)
        character(len=128) :: part

        counts = [s%visible_curves, s%visible_surfaces, s%visible_volumes]
        kinds  = ["curve  ", "surface", "volume "]
        n_vis = 0
        do i = 1, 3
            if (counts(i) > 0) n_vis = n_vis + 1
        end do

        if (n_vis == 0) then
            if (s%mesh_visible /= 0) then
                res = "Mesh only"
            else
                res = "Empty viewport"
            end if
            return
        else if (n_vis == 1) then
            do i = 1, 3
                if (counts(i) > 0) then
                    if (counts(i) == 1) then
                        res = trim(format_int_commas(int(counts(i), i64)))// &
                              " visible "//trim(kinds(i))//" patch"
                    else
                        res = trim(format_int_commas(int(counts(i), i64)))// &
                              " visible "//trim(kinds(i))//" patches"
                    end if
                    exit
                end if
            end do
        else
            res = "Visible   "
            n_vis = 0
            do i = 1, 3
                if (counts(i) > 0) then
                    if (counts(i) == 1) then
                        part = trim(format_int_commas(int(counts(i), i64)))//" "//trim(kinds(i))
                    else
                        part = trim(format_int_commas(int(counts(i), i64)))//" "//trim(kinds(i))//"s"
                    end if
                    if (n_vis > 0) res = trim(res)//"  "//U_DOT//"  "
                    res = trim(res)//trim(part)
                    n_vis = n_vis + 1
                end if
            end do
        end if

        if (s%mesh_visible /= 0) res = trim(res)//"  "//U_DOT//"  Mesh on"
    end subroutine build_workload_str

    function compiler_color(name, idx) result(col)
        character(len=*), intent(in) :: name
        integer, intent(in) :: idx
        character(len=7) :: col
        character(len=7), parameter :: palette(6) = [ &
            "#2263b6", "#008576", "#8053ad", "#ce5a19", "#b33865", "#537028" ]

        if (index(name, "GNU Fortran") == 1) then
            col = "#2263b6"
        else if (index(name, "Intel ifx") == 1) then
            col = "#008576"
        else if (index(name, "LLVM Flang") == 1) then
            col = "#8053ad"
        else if (index(name, "NVIDIA") == 1) then
            col = "#ce5a19"
        else if (index(name, "LFortran") == 1) then
            col = "#b33865"
        else
            col = palette(mod(idx - 1, 6) + 1)
        end if
    end function compiler_color

    subroutine draw_comparison(runs, out_dir)
        type(run_t), intent(in) :: runs(:)
        character(len=*), intent(in) :: out_dir

        integer :: n_runs, n_views, n_cases, i, j, iv, ia, c_idx
        integer :: view_ids(2), case_view(4), case_act(4)
        character(len=7) :: colors(MAX_RUNS)
        type(wrapped_lines_t) :: flag_lines(MAX_RUNS), proj_lines
        character(len=256) :: detail_labels(4), detail_lines(4, MAX_LINES)
        integer :: detail_n(4), total_flag_lines, total_detail_rows

        real(dp) :: heights(7), sum_h, fig_h, fig_w
        real(dp) :: gs_left, gs_right, gs_top, gs_bot, gs_wspace
        real(dp) :: dh(7), y_bot(7), W_avail, w_sum, gap, w0, w1
        real(dp) :: header_h, chart_b, chart_h
        type(axes) :: h_head, h_speed, h_mem, h_key, h_foot

        logical :: repeated, has_peak
        real(dp) :: rot, bar_w, group_w, ymax_speed, ymax_mem
        real(dp) :: x_pos(4), vals(4), err_lo(4), err_hi(4)
        real(dp) :: mem_x(MAX_RUNS), mem_y(MAX_RUNS), mem_w
        real(dp) :: tick_pos(4), x_lo, x_hi, center
        character(len=16) :: tick_labs(4)
        character(len=32) :: bar_labs(4), mem_labs(MAX_RUNS)
        character(len=128) :: view_names(2), title_str, geom_str, passes_str, tmp_str
        character(len=512) :: out_png, out_svg
        real(dp) :: points_mean, quads_mean, y_cur, total_key_h, total_foot_h, swatch_h, swatch_w
        integer(i64) :: sum_pts, sum_quads
        integer :: total_frames, frames_per_view, row_idx
        real(dp) :: empty_ticks(0)

        view_names(1) = "Opening view"
        view_names(2) = "Close-up"
        n_runs = size(runs)

        do i = 1, n_runs
            colors(i) = compiler_color(trim(runs(i)%name), i)
            call wrap_text(trim(runs(i)%flags), 87, flag_lines(i))
        end do

        n_views = 0
        n_cases = 0
        do iv = 1, 2
            if (runs(1)%has_view(iv)) then
                n_views = n_views + 1
                view_ids(n_views) = iv
                do ia = 1, 2
                    n_cases = n_cases + 1
                    case_view(n_cases) = iv
                    case_act(n_cases) = ia
                    tick_pos(n_cases) = real(n_cases - 1, dp)
                    if (ia == 1) then
                        tick_labs(n_cases) = "Orbit"
                    else
                        tick_labs(n_cases) = "Zoom"
                    end if
                end do
            end if
        end do

        ! Build footer details
        total_frames = n_cases * runs(1)%settings%repeats * runs(1)%settings%frames_per_action
        frames_per_view = n_runs * total_frames / n_views

        detail_labels(1) = "Project"
        call wrap_text(trim(runs(1)%settings%project), 86, proj_lines)
        call build_workload_str(runs(1)%settings, geom_str)
        if (proj_lines%n == 1 .and. len_trim(proj_lines%lines(1)) + len_trim(geom_str) < 100) then
            detail_n(1) = 1
            detail_lines(1, 1) = trim(proj_lines%lines(1))//"   "//U_DOT//"   "//trim(geom_str)
        else
            detail_n(1) = proj_lines%n + 1
            do j = 1, proj_lines%n
                detail_lines(1, j) = proj_lines%lines(j)
            end do
            detail_lines(1, proj_lines%n + 1) = trim(geom_str)
        end if

        detail_labels(2) = "Mean per frame"
        detail_n(2) = n_views
        do j = 1, n_views
            iv = view_ids(j)
            sum_pts = 0_i64
            sum_quads = 0_i64
            do i = 1, n_runs
                sum_pts = sum_pts + runs(i)%work_points(iv)
                sum_quads = sum_quads + runs(i)%work_quads(iv)
            end do
            points_mean = real(sum_pts, dp) / real(frames_per_view, dp)
            quads_mean  = real(sum_quads, dp) / real(frames_per_view, dp)
            detail_lines(2, j) = trim(view_names(iv))//"   "//U_DOT//"   "// &
                trim(format_int_commas(nint(points_mean, i64)))//" projected points   "//U_DOT//"   "// &
                trim(format_int_commas(nint(quads_mean, i64)))//" display quads"
        end do

        detail_labels(3) = "Viewport"
        detail_n(3) = 1
        detail_lines(3, 1) = trim(int_to_str(runs(1)%settings%width))//" "//U_TIMES//" "// &
            trim(int_to_str(runs(1)%settings%height))//" px   "//U_DOT//"   Presentation   "//U_DOT// &
            "   Shaded with edges   "//U_DOT//"   "// &
            trim(int_to_str(runs(1)%settings%samples_per_pixel))// &
            " samples per pixel   "//U_DOT//"   Fast Navigation off"

        detail_labels(4) = "Run"
        detail_n(4) = 1
        if (runs(1)%settings%repeats == 1) then
            passes_str = "1 pass"
        else
            passes_str = trim(int_to_str(runs(1)%settings%repeats))//" passes"
        end if
        detail_lines(4, 1) = trim(int_to_str(total_frames))//" frames per build   "//U_DOT//"   "// &
            trim(passes_str)//" per view   "//U_DOT//"   OMP_NUM_THREADS="//trim(runs(1)%settings%omp_num_threads)

        total_detail_rows = sum(detail_n)
        total_flag_lines = 0
        do i = 1, n_runs
            total_flag_lines = total_flag_lines + flag_lines(i)%n
        end do

        ! Exact GridSpec geometry matching benchmark/studio/plot.py
        heights = [ 0.76_dp, 0.93_dp, 2.85_dp, 0.98_dp, &
                    0.36_dp * real(1 + total_flag_lines, dp), 0.15_dp, &
                    0.32_dp * real(total_detail_rows, dp) + 0.24_dp ]
        sum_h = sum(heights)
        fig_w = 14.0_dp
        fig_h = sum_h + 0.28_dp

        gs_left = 0.055_dp
        gs_right = 0.955_dp
        gs_top = 1.0_dp
        gs_bot = 0.033_dp
        gs_wspace = 0.23_dp

        do i = 1, 7
            dh(i) = (gs_top - gs_bot) * heights(i) / sum_h
            if (i == 1) then
                y_bot(i) = gs_top - dh(i)
            else
                y_bot(i) = y_bot(i-1) - dh(i)
            end if
        end do

        W_avail = gs_right - gs_left
        w_sum = W_avail / (1.0_dp + 0.5_dp * gs_wspace)
        gap = W_avail - w_sum
        w0 = w_sum * (2.18_dp / 3.18_dp)
        w1 = w_sum * (1.00_dp / 3.18_dp)
        header_h = heights(1) / fig_h
        chart_b = y_bot(3)
        chart_h = dh(3)

        ! Configure figure matching mpl.rcParams
        call clf()
        call rc(text_color=INK, fontsize=11.0_dp, facecolor="white", parse_math=.false.)
        call figure(figsize=[fig_w, fig_h], dpi=175.0_dp)
        call axis("off")

        ! ------------------------------------------------------------------
        ! 1. Header banner
        ! ------------------------------------------------------------------
        h_head = add_axes([0.0_dp, 1.0_dp - header_h, 1.0_dp, header_h])
        call axis("off")
        call xlim(0.0_dp, 1.0_dp)
        call ylim(0.0_dp, 1.0_dp)
        call axhspan(0.0_dp, 1.0_dp, color=INK)
        call axhspan(0.0_dp, 0.04_dp, color=ACCENT_COLOR)
        if (n_runs > 1) then
            title_str = "Viewport performance by compiler"
        else
            title_str = "Viewport benchmark"
        end if
        call text(0.055_dp, 0.53_dp, trim(title_str), fontsize=21.0_dp, &
                  fontweight="bold", color="white", va="center")
        call text(0.955_dp, 0.53_dp, "ForCAD Studio v"//trim(runs(1)%settings%studio_version), &
                  fontsize=13.0_dp, fontweight="bold", color=SUBTITLE_COLOR, ha="right", va="center")

        ! ------------------------------------------------------------------
        ! 2. Navigation speed chart (left)
        ! ------------------------------------------------------------------
        repeated = (runs(1)%settings%repeats > 1)
        if (n_runs > 5) then
            rot = 90.0_dp
        else
            rot = 0.0_dp
        end if

        h_speed = add_axes([gs_left, chart_b, w0, chart_h])
        call title("Navigation speed", loc="left", fontsize=16.0_dp, fontweight="bold", pad=32.0_dp)
        call text(0.0_dp, 1.064_dp, "Frames per second (FPS)   "//U_DOT//"   Higher is better", &
                  transform="axes", fontsize=10.5_dp, color=MUTED)
        call spines(left=.false., right=.false., bottom=.false., top=.false.)
        call tick_params(length=0.0_dp, pad=7.0_dp, colors=MUTED, labelsize=10.0_dp)
        call set_axisbelow(.true.)
        call locator_params(axis="y", nbins=5, steps="maxn")
        call grid(.true., axis="y", color=GRID_COLOR, lw=0.8_dp)

        x_lo = -0.48_dp
        x_hi = real(n_cases, dp) - 0.52_dp
        call xlim(x_lo, x_hi)
        call xticks(tick_pos(1:n_cases), tick_labs(1:n_cases))

        ! Compute speed y-limit
        ymax_speed = 0.0_dp
        do i = 1, n_runs
            do c_idx = 1, n_cases
                iv = case_view(c_idx)
                ia = case_act(c_idx)
                if (repeated) then
                    ymax_speed = max(ymax_speed, runs(i)%fps_max(iv, ia))
                else
                    ymax_speed = max(ymax_speed, runs(i)%fps(iv, ia))
                end if
            end do
        end do
        if (ymax_speed <= 0.0_dp) ymax_speed = 1.0_dp
        if (rot > 0.0_dp) then
            ymax_speed = ymax_speed * 1.36_dp
        else
            ymax_speed = ymax_speed * 1.16_dp
        end if
        call ylim(0.0_dp, ymax_speed)

        call axhline(0.0_dp, color=BASELINE_COLOR, lw=1.0_dp)

        ! Below-axis group divider lines and labels using blended xaxis transform
        do j = 1, n_views
            iv = view_ids(j)
            center = 2.0_dp * real(j - 1, dp) + 0.5_dp
            call hlines([-0.14_dp], center - 0.92_dp, center + 0.92_dp, &
                        color=GRID_COLOR, lw=1.2_dp, transform="xaxis", clip_on=.false.)
            write(tmp_str, "(f8.2)") runs(1)%scales(iv)
            call text(center, -0.23_dp, trim(view_names(iv))//"   "//U_DOT//"   "//trim(adjustl(tmp_str))//U_TIMES, &
                      fontweight="bold", fontsize=10.5_dp, transform="xaxis", ha="center")
        end do

        group_w = min(0.83_dp / real(n_runs, dp), 0.36_dp)
        bar_w = group_w * 0.88_dp

        do i = 1, n_runs
            do c_idx = 1, n_cases
                iv = case_view(c_idx)
                ia = case_act(c_idx)
                x_pos(c_idx) = real(c_idx - 1, dp) + group_w * (real(i - 1, dp) - 0.5_dp * real(n_runs - 1, dp))
                vals(c_idx) = runs(i)%fps(iv, ia)
                err_lo(c_idx) = abs(runs(i)%fps(iv, ia) - runs(i)%fps_min(iv, ia))
                err_hi(c_idx) = abs(runs(i)%fps_max(iv, ia) - runs(i)%fps(iv, ia))
                bar_labs(c_idx) = format_fps_label(vals(c_idx))
            end do

            if (repeated) then
                call bar(x_pos(1:n_cases), vals(1:n_cases), width=bar_w, color=colors(i), &
                         yerr_lo=err_lo(1:n_cases), yerr_hi=err_hi(1:n_cases), &
                         ecolor=INK, capsize=3.0_dp, elinewidth=1.1_dp)
            else
                call bar(x_pos(1:n_cases), vals(1:n_cases), width=bar_w, color=colors(i))
            end if
            call bar_label(labels=bar_labs(1:n_cases), fontsize=10.0_dp, padding=4.0_dp, &
                           rotation=rot, color=INK, bbox_facecolor="white", &
                           bbox_edgecolor="none", bbox_pad=0.06_dp)
        end do

        if (repeated) then
            call text(1.0_dp, 1.064_dp, "Lines show the range across passes", &
                      ha="right", transform="axes", fontsize=10.0_dp, color=MUTED)
        end if

        ! ------------------------------------------------------------------
        ! 3. Peak memory chart (right)
        ! ------------------------------------------------------------------
        h_mem = add_axes([gs_left + w0 + gap, chart_b, w1, chart_h])
        call title("Peak memory", loc="left", fontsize=16.0_dp, fontweight="bold", pad=32.0_dp)
        call text(0.0_dp, 1.064_dp, "Resident memory (MiB)   "//U_DOT//"   Lower is better", &
                  transform="axes", fontsize=10.5_dp, color=MUTED)
        call spines(left=.false., right=.false., bottom=.false., top=.false.)
        call tick_params(length=0.0_dp, pad=7.0_dp, colors=MUTED, labelsize=10.0_dp)
        call set_axisbelow(.true.)
        call locator_params(axis="y", nbins=5, steps="maxn")
        call grid(.true., axis="y", color=GRID_COLOR, lw=0.8_dp)
        call tick_format("y", "comma")

        call xlim(-0.65_dp, real(n_runs, dp) - 0.35_dp)
        call xticks(empty_ticks)

        has_peak = .false.
        ymax_mem = 0.0_dp
        do i = 1, n_runs
            mem_x(i) = real(i - 1, dp)
            mem_y(i) = runs(i)%peak
            if (runs(i)%peak > 0.0_dp) then
                has_peak = .true.
                mem_labs(i) = format_real_commas_1(runs(i)%peak)
            else
                mem_labs(i) = "N/A"
            end if
            ymax_mem = max(ymax_mem, runs(i)%peak)
        end do

        if (.not. has_peak) then
            call yticks(empty_ticks)
            ymax_mem = 1.0_dp
        else if (rot > 0.0_dp) then
            ymax_mem = ymax_mem * 1.36_dp
        else
            ymax_mem = ymax_mem * 1.16_dp
        end if
        call ylim(0.0_dp, ymax_mem)

        call axhline(0.0_dp, color=BASELINE_COLOR, lw=1.0_dp)

        mem_w = min(0.66_dp, 0.22_dp * real(n_runs, dp))
        call bar(mem_x(1:n_runs), mem_y(1:n_runs), width=mem_w, colors=colors(1:n_runs))
        call bar_label(labels=mem_labs(1:n_runs), fontsize=10.0_dp, padding=4.0_dp, &
                       rotation=rot, color=INK, bbox_facecolor="white", &
                       bbox_edgecolor="none", bbox_pad=0.06_dp)

        call text(0.5_dp, -0.10_dp, "Process peak through the last measured frame", &
                  transform="axes", fontsize=9.5_dp, color=MUTED, ha="center")

        ! ------------------------------------------------------------------
        ! 4. Compiler key table
        ! ------------------------------------------------------------------
        h_key = add_axes([gs_left, y_bot(5), W_avail, dh(5)])
        call axis("off")
        total_key_h = real(1 + total_flag_lines, dp)
        call xlim(0.0_dp, 1.0_dp)
        call ylim(0.0_dp, total_key_h)

        ! Header band at top row: y in [total_key_h - 1, total_key_h]
        call axhspan(total_key_h - 1.0_dp, total_key_h, color=TABLE_HEADER_BG)
        y_cur = total_key_h - 0.5_dp
        call text(0.014_dp, y_cur, "Compiler", color=INK, fontsize=10.5_dp, fontweight="bold", va="center")
        call text(0.210_dp, y_cur, "Version", color=INK, fontsize=10.5_dp, fontweight="bold", va="center")
        call text(0.375_dp, y_cur, "Selected Fortran flags", color=INK, fontsize=10.5_dp, fontweight="bold", va="center")

        ! Compute square swatch dimensions in data coordinates
        ! Axes physical size: (W_avail * fig_w) x (dh(5) * fig_h) inches
        swatch_h = 0.36_dp
        swatch_w = swatch_h * (dh(5) * fig_h / total_key_h) / (W_avail * fig_w)

        row_idx = 1
        do i = 1, n_runs
            y_cur = total_key_h - (real(row_idx, dp) + 0.5_dp)
            call add_rectangle([0.020_dp - 0.5_dp * swatch_w, y_cur - 0.5_dp * swatch_h], &
                               swatch_w, swatch_h, facecolor=colors(i), edgecolor=colors(i), lw=0.0_dp)
            call text(0.040_dp, y_cur, trim(runs(i)%name), color=INK, fontsize=11.0_dp, fontweight="bold", va="center")
            call text(0.210_dp, y_cur, trim(runs(i)%version), color=INK, fontsize=10.5_dp, va="center")
            do j = 1, flag_lines(i)%n
                y_cur = total_key_h - (real(row_idx, dp) + 0.5_dp)
                call text(0.375_dp, y_cur, trim(flag_lines(i)%lines(j)), color=INK, &
                          fontsize=9.5_dp, va="center", fontfamily="monospace")
                row_idx = row_idx + 1
            end do
            call axhline(total_key_h - real(row_idx, dp), color=GRID_COLOR, lw=0.8_dp)
        end do

        ! ------------------------------------------------------------------
        ! 5. Metadata footer box
        ! ------------------------------------------------------------------
        h_foot = add_axes([gs_left, y_bot(7), W_avail, dh(7)])
        call axis("off")
        total_foot_h = real(total_detail_rows, dp) + 0.70_dp
        call xlim(0.0_dp, 1.0_dp)
        call ylim(0.0_dp, total_foot_h)
        call axhspan(0.0_dp, total_foot_h, color=FOOTER_BG)

        row_idx = 0
        do i = 1, 4
            y_cur = total_foot_h - 0.85_dp - real(row_idx, dp)
            call text(0.014_dp, y_cur, trim(detail_labels(i)), color=INK, fontsize=10.5_dp, fontweight="bold", va="center")
            do j = 1, detail_n(i)
                y_cur = total_foot_h - 0.85_dp - real(row_idx, dp)
                call text(0.165_dp, y_cur, trim(detail_lines(i, j)), color=MUTED, fontsize=10.5_dp, va="center")
                row_idx = row_idx + 1
            end do
        end do

        ! Save PNG and SVG
        out_png = trim(out_dir)//"/comparison.png"
        out_svg = trim(out_dir)//"/comparison.svg"
        call savefig(trim(out_png), dpi=175.0_dp)
        write(*, "(a)") trim(out_png)
        call savefig(trim(out_svg))
        write(*, "(a)") trim(out_svg)
    end subroutine draw_comparison

end program studio_plot
