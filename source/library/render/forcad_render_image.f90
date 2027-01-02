!> Tile scheduling and scene-linear accumulation for still images.
module forcad_render_image

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64, real32

    use fordebug, only: debug_warning

    use forcad_render_appearance, only: max_ray_depth
    use forcad_render_camera, only: output_ray, viewport_camera, project_vertex, camera_visible, projection_weight
    use forcad_render_diagnostics, only: debug, render_error
    use forcad_render_kinds, only: dp, pi
    use forcad_render_png, only: write_png
    use forcad_render_rgbe, only: write_rgbe, read_rgbe, valid_radiance, fits_hdr
    use forcad_render_shading, only: render_settings, render_context, diffuse_path, follow_ray, trace_guide, trace_counts, &
        primary_background
    use forcad_render_texture, only: raster_texture

    implicit none(type, external)
    private

    type :: primary_region
        integer :: left = 1, right = 0, top = 1, bottom = 0
        real(dp) :: background(3) = 0
    end type primary_region

    type, public :: image
        type(render_settings) :: settings
        real(real32), allocatable :: rgb(:, :, :)
        real(real32), allocatable :: alpha(:, :) !! When allocated, rgb holds premultiplied linear radiance.
        real(real32), allocatable, private :: variance(:, :)
        type(trace_guide), allocatable, private :: guides(:, :)
        integer, private, allocatable :: target(:, :)
        integer, private :: offset = 0, pilot_passes = 0
        integer :: passes = 0
        integer(int64) :: samples_taken = 0
        integer(int64) :: unresolved = 0 !! Uncertain direct intersections, including shadow segments.
        integer(int64), private :: spare = 0
        type(trace_counts), allocatable, private :: workers(:)
        integer, private :: last_pass = 0
        logical :: finished = .false., unsupported = .false.
        real(dp) :: error = 0
        real(dp), private :: sum_m2 = 0
    contains

        procedure :: initialize
        procedure :: advance
        procedure :: save => save_image
        procedure, non_overridable :: reconstruct
        procedure, nopass :: read_hdr => read_rgbe
        procedure, nopass :: write_hdr => write_rgbe
        procedure, nopass :: fits_hdr
        procedure, nopass :: valid_hdr => valid_radiance
        procedure, nopass :: measure => measure_rays
        procedure, non_overridable :: ready_rows
        procedure, non_overridable :: is_estimating
        procedure, non_overridable :: is_complete
        procedure, non_overridable :: progress
        procedure, non_overridable :: sample_target
        procedure :: uncertainty
        procedure :: workspace_bytes
        procedure :: handoff
    end type image

    type(image), parameter, public :: default_image = image(settings = render_settings())

contains

    !> Save the linear HDR buffer or transform a row at a time for PNG.
    subroutine save_image(self, path, ok, diagnostic, display)
        class(image), intent(in) :: self
        character(*), intent(in) :: path
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic

        type(render_settings), optional, intent(in) :: display
        type(render_settings) :: settings
        integer :: n

        ok = .false.
        if (.not. allocated(self%rgb)) then
            call render_error(diagnostic, 2473, "save", "The image is empty.", "Initialize and render the image first.")
            return
        end if
        n = len_trim(path)
        if (n >= 4) then
            if (path(n - 3:n - 3) == "." .and. index("Pp", path(n - 2:n - 2)) > 0 .and. index("Nn", &
                path(n - 1:n - 1)) > 0 .and. index("Gg", path(n:n)) > 0) then
                if (present(display)) settings = display
                call write_png(path, self%rgb, settings, ok, diagnostic, self%alpha)
                return
            end if
        end if
        call write_rgbe(path, self%rgb, ok, diagnostic)
    end subroutine save_image

    ! Transfer just the buffers at the end of sampling, retaining progress on
    ! the submitting thread. No per-pixel copies and no shared mutable pixels.
    subroutine handoff(self, dest, history)
        class(image), intent(inout) :: self
        type(image), intent(out) :: dest
        logical, optional, intent(in) :: history
        dest%settings = self%settings
        dest%passes = self%passes
        dest%pilot_passes = self%pilot_passes
        dest%finished = self%finished
        dest%unsupported = self%unsupported
        dest%unresolved = self%unresolved
        dest%spare = self%spare
        if (self%finished .and. allocated(self%workers)) deallocate(self%workers)
        dest%samples_taken = self%samples_taken
        dest%error = self%error
        dest%offset = self%offset
        dest%last_pass = self%last_pass
        dest%sum_m2 = self%sum_m2
        call move_alloc(self%rgb, dest%rgb)
        call move_alloc(self%alpha, dest%alpha)
        call move_alloc(self%guides, dest%guides)
        self%finished = .false.
        ! History uses color and identity guides only. Leave adaptive scratch
        ! on the submitting side for release when it starts the next frame.
        if (present(history)) then
            if (history) return
        end if
        call move_alloc(self%workers, dest%workers)
        call move_alloc(self%variance, dest%variance)
        call move_alloc(self%target, dest%target)
    end subroutine handoff

    ! A time limit can stop sampling before a complete pass is available.
    pure logical function is_complete(self)
        class(image), intent(in) :: self
        is_complete = self%finished .and. self%offset == 0 .and. self%passes > 0 .and. allocated(self%rgb)
    end function is_complete

    pure logical function is_estimating(self)
        class(image), intent(in) :: self
        is_estimating = self%pilot_passes < self%settings%pilot
    end function is_estimating

    ! Default to all publishable rows. Supply the previous pass count to
    ! request only rows that have been refreshed since the last publication.
    pure integer function ready_rows(self, previous) result(rows)
        class(image), intent(in) :: self
        integer, optional, intent(in) :: previous
        integer :: prior

        rows = 0
        if (.not. allocated(self%rgb) .or. self%is_estimating()) return
        prior = 0
        if (present(previous)) prior = previous
        rows = self%offset / size(self%rgb, 2)
        if (self%passes > prior .or. (self%finished .and. self%passes > 0)) rows = size(self%rgb, 3)
    end function ready_rows

    pure real(dp) function progress(self)
        class(image), intent(in) :: self
        real(dp) :: pixels

        progress = 0
        if (.not. allocated(self%rgb)) return
        pixels = real(size(self%rgb, kind = int64) / 3, dp)
        progress = (self%pilot_passes + self%passes + self%offset / pixels) / (self%settings%samples + self%settings%pilot)
        if (self%is_complete()) progress = 1
    end function progress

    elemental integer function sample_target(self, x, y) result(n)
        class(image), intent(in) :: self
        integer, intent(in) :: x, y

        n = 0
        if (.not. allocated(self%rgb) .or. self%is_estimating()) return
        if (x < 1 .or. y < 1 .or. x > size(self%rgb, 2) .or. y > size(self%rgb, 3)) return
        n = self%settings%samples
        if (allocated(self%target)) n = self%target(x, y)
    end function sample_target

    pure real(dp) function uncertainty(self, x, y) result(noise)
        class(image), intent(in) :: self
        integer, intent(in) :: x, y
        integer :: n

        n = self%passes
        noise = 0
        if (n == 0 .or. .not. allocated(self%rgb)) return
        if (x < 1 .or. y < 1 .or. x > size(self%rgb, 2) .or. y > size(self%rgb, 3)) return
        if ((y - 1) * size(self%rgb, 2) + x <= self%offset) n = n + 1
        if (allocated(self%target)) n = min(n, self%target(x, y))
        if (n > 1 .and. allocated(self%variance)) noise = sqrt(real(self%variance(x, y), dp) / (3.0_dp * n * (n - 1)))
    end function uncertainty

    subroutine initialize(self, settings, width, height, budget, ok, diagnostic)
        class(image), intent(out) :: self
        type(debug), optional, intent(out) :: diagnostic
        type(render_settings), intent(in) :: settings
        integer, intent(in) :: width, height
        integer(int64), intent(in) :: budget
        logical, intent(out) :: ok
        integer :: w, h, stat
        integer(int64) :: pixels

        ok = .false.
        if (.not. settings%is_valid() .or. min(width, height) < 1) then
            call render_error(diagnostic, 2470, "initialize", "Invalid render request.", &
                "Check dimensions and sampling settings.")
            return
        end if
        pixels = int(width, int64) * height
        if (pixels > huge(w) / settings%scale**2) then
            call render_error(diagnostic, 2471, "initialize", "Output extent is too large.", &
                "Reduce dimensions or scale.")
            return
        end if
        pixels = pixels * settings%scale**2
        ! Include the resolved 32-bit display buffer in the reservation.
        if (pixels > budget / settings%bytes_per_pixel()) then
            call render_error(diagnostic, 2472, "initialize", "The image exceeds its memory budget.", &
                "Reduce dimensions or increase the budget.")
            return
        end if
        w = width * settings%scale
        h = height * settings%scale
        allocate(self%rgb(3, w, h), stat = stat)
        if (stat /= 0) then
            call render_error(diagnostic, 2409, "initialize", "Could not allocate render storage.", &
                "Reduce the image or scene size.")
            return
        end if
        if (settings%tolerance > 0 .or. settings%guides) allocate(self%variance(w, h), stat = stat)
        if (stat == 0 .and. settings%pilot > 0) allocate(self%target(w, h), stat = stat)
        if (stat == 0 .and. settings%guides) allocate(self%guides(w, h), stat = stat)
        if (stat == 0 .and. settings%transparent_background) allocate(self%alpha(w, h), stat = stat)
        if (stat /= 0) then
            deallocate(self%rgb)
            if (allocated(self%variance)) deallocate(self%variance)
            if (allocated(self%target)) deallocate(self%target)
            if (allocated(self%guides)) deallocate(self%guides)
            call render_error(diagnostic, 2409, "initialize", "Cannot allocate sampling buffers.", &
                "Reduce image dimensions or disable filtering.")
            return
        end if
        self%last_pass = settings%samples
        self%spare = budget - pixels * settings%bytes_per_pixel()
        self%settings = settings
        ok = .true.
    end subroutine initialize

    ! In parallel projection every primary miss has exactly the same direction.
    ! Project the padded BVH root once per packet. Admit all boundary pixels
    ! (including subpixel jitter) and fall back for non-rigid or ill-scaled views.
    pure subroutine camera_region(light, scale, w, h, region)
        type(render_context), intent(in) :: light
        integer, intent(in) :: scale, w, h
        type(primary_region), intent(out) :: region
        real(dp) :: lower(3), upper(3), a(2), b(2), unit(3, 3), pad, s, ray(3)
        integer :: i
        logical :: valid

        region%right = w
        region%bottom = h
        associate (cam => light%camera)
            if (cam%distance /= 0) return
            call light%visibility%bounds(lower, upper, valid)
            if (.not. valid) return
            if (.not. all(ieee_is_finite([lower, upper, cam%center, cam%screen, cam%scale])) .or. &
                .not. all(ieee_is_finite(cam%basis))) return
            if (maxval(abs(cam%basis)) > 2 .or. cam%scale < 1.0e-100_dp .or. cam%scale > 1.0e100_dp) return
            unit = matmul(cam%basis, transpose(cam%basis))
            do i = 1, 3
                unit(i, i) = unit(i, i) - 1
            end do
            if (maxval(abs(unit)) > 32 * epsilon(1.0_dp)) return
            s = cam%scale * scale
            if (maxval(abs([lower, upper, cam%center, cam%screen])) > 1.0e100_dp) return
            pad = 2048 * epsilon(1.0_dp) * max(real(max(w, h), dp), maxval(abs(cam%screen)) * scale, &
                s * maxval(abs([lower, upper, cam%center])))
            if (pad > 1) return
            lower = lower - cam%center
            upper = upper - cam%center
            do i = 1, 2
                a(i) = scale * cam%screen(i) + s * dot_product(cam%basis(i, :), merge(lower, upper, cam%basis(i, &
                    :) > 0))
                b(i) = scale * cam%screen(i) + s * dot_product(cam%basis(i, :), merge(upper, lower, cam%basis(i, &
                    :) > 0))
            end do
            region%left = int(max(1.0_dp, min(real(w, dp), a(1) - 1)))
            region%right = int(max(1.0_dp, min(real(w, dp), b(1) + 2)))
            region%top = int(max(1.0_dp, min(real(h, dp), a(2) - 1)))
            region%bottom = int(max(1.0_dp, min(real(h, dp), b(2) + 2)))
            if (region%left == 1 .and. region%right == w .and. region%top == 1 .and. region%bottom == h) return
            ray = cam%basis(3, :)
            region%background = primary_background(light, -ray / norm2(ray))
        end associate
    end subroutine camera_region

    pure logical function outside(region, x, y)
        type(primary_region), intent(in) :: region
        integer, intent(in) :: x, y
        outside = x < region%left .or. x > region%right .or. y < region%top .or. y > region%bottom
    end function outside

    pure subroutine sample_pixel(light, images, settings, x, y, pixel, pass, front, rgb, unsupported, stats, guide, &
        strata, coverage)
        type(render_context), intent(in) :: light
        type(raster_texture), intent(in), optional :: images(:)
        type(render_settings), intent(in) :: settings
        integer, intent(in) :: x, y, pixel, pass
        real(dp), intent(in) :: front
        real(dp), intent(out) :: rgb(3)
        logical, intent(inout) :: unsupported
        type(trace_counts), optional, intent(inout) :: stats
        type(trace_guide), optional, intent(out) :: guide
        integer, optional, intent(in) :: strata
        real(dp), optional, intent(out) :: coverage
        type(diffuse_path) :: path
        real(dp) :: uv(2), lens(2), origin(3), ray(3), angle

        call path%initialize(settings, pixel, pass, strata)
        if (present(stats)) stats%primary = stats%primary + 1
        uv = 0.5_dp
        if (settings%samples > 1) call path%uniform(uv)
        uv = ([x - 1, y - 1] + uv) / settings%scale
        lens = 0
        if (light%camera%distance > 0 .and. settings%aperture > 0) then
            call path%uniform(lens)
            angle = 2 * pi * lens(2)
            lens = 0.5_dp * settings%aperture * sqrt(lens(1)) * [cos(angle), sin(angle)]
        end if
        call output_ray(light%camera, uv, front, lens, settings%focus, origin, ray)
        if (settings%transparent_background) then
            call follow_ray(light, origin, ray, max_ray_depth, images, rgb, unsupported, path, stats, guide, alpha = coverage)
        else
            call follow_ray(light, origin, ray, max_ray_depth, images, rgb, unsupported, path, stats, guide)
        end if
    end subroutine sample_pixel

    ! Deliberately serial accounting pass. Finish the whole workload even
    ! after an ambiguous boundary, so diagnostics count all affected rays.
    subroutine measure_rays(settings, light, width, height, stats, ok, images)
        class(render_settings), intent(in) :: settings
        type(render_context), intent(in) :: light
        integer, intent(in) :: width, height
        type(trace_counts), intent(out) :: stats
        logical, intent(out) :: ok
        type(raster_texture), intent(in), optional :: images(:)
        real(dp) :: front, rgb(3)
        integer :: i, j, n, w, h
        type(primary_region) :: region
        logical :: issue, ready

        ok = .false.
        if (.not. settings%is_valid() .or. min(width, height) < 1) return
        if (settings%pilot /= 0 .or. settings%seconds /= 0 .or. settings%tolerance /= 0) return
        if (int(width, int64) * height > huge(w) / settings%scale**2) return
        if (.not. associated(light%visibility) .or. .not. associated(light%scene)) return
        w = width * settings%scale
        h = height * settings%scale
        front = light%visibility%front_distance(light%camera%center, light%camera%basis(3, :))
        issue = .false.
        stats = trace_counts()
        call light%visibility%reserve(stats%work, ready)
        if (.not. ready) return
        call camera_region(light, settings%scale, w, h, region)
        do n = 1, settings%samples
            do j = 1, h
                do i = 1, w
                    if (outside(region, i, j)) then
                        stats%primary = stats%primary + 1
                        cycle
                    end if
                    call sample_pixel(light, images, settings, i, j, (j - 1) * w + i - 1, n, front, rgb, issue, stats)
                    if (.not. all(ieee_is_finite(rgb))) return
                end do
            end do
        end do
        ok = .not. issue .and. stats%rays%unresolved == 0
    end subroutine measure_rays

    ! The pilot estimates a sample count, never contributes to the final mean.
    ! Use the largest requirement in a 4x4 tile and keep edges at full budget.
    pure subroutine allocate_samples(self)
        class(image), intent(inout) :: self
        integer :: x, y, i, j, w, h, n, x1, y1, target
        real(dp) :: variance, threshold, level, lo(3), hi(3), rgb(3)

        w = size(self%rgb, 2)
        h = size(self%rgb, 3)
        n = self%settings%pilot
        self%last_pass = n
        do y = 1, h, 4
            y1 = min(h, y + 3)
            do x = 1, w, 4
                x1 = min(w, x + 3)
                target = n
                lo = huge(lo)
                hi = 0
                do j = y, y1
                    do i = x, x1
                        rgb = real(self%rgb(:, i, j), dp)
                        level = maxval(rgb)
                        lo = min(lo, rgb)
                        hi = max(hi, rgb)
                        variance = real(self%variance(i, j), dp) / (3 * (n - 1))
                        threshold = max(sqrt(tiny(1.0_dp)), self%settings%tolerance * max(1.0_dp, level))
                        if (.not. ieee_is_finite(variance) .or. variance >= 0.25_dp * self%settings%samples * &
                            threshold**2) then
                            target = self%settings%samples
                        else
                            target = max(target, ceiling(4 * variance / threshold**2))
                        end if
                    end do
                end do
                ! Equal peaks can hide a change of hue. Include the immediate
                ! neighbors so an edge on a tile boundary is protected on both sides.
                if (target < self%settings%samples) then
                    if (x > 1) call include_border(self%rgb(:, x - 1, y:y1), lo, hi)
                    if (x1 < w) call include_border(self%rgb(:, x1 + 1, y:y1), lo, hi)
                    if (y > 1) call include_border(self%rgb(:, x:x1, y - 1), lo, hi)
                    if (y1 < h) call include_border(self%rgb(:, x:x1, y1 + 1), lo, hi)
                    if (any(hi - lo > self%settings%tolerance * max(1.0_dp, hi))) target = self%settings%samples
                end if
                self%target(x:x1, y:y1) = target
                self%last_pass = max(self%last_pass, target)
            end do
        end do

    contains

        pure subroutine include_border(border, lower, upper)
            real(real32), intent(in) :: border(:, :)
            real(dp), intent(inout) :: lower(3), upper(3)
            integer :: k
            do k = 1, size(border, 2)
                lower = min(lower, real(border(:, k), dp))
                upper = max(upper, real(border(:, k), dp))
            end do
        end subroutine include_border
    end subroutine allocate_samples

    pure integer(int64) function workspace_bytes(self) result(bytes)
        class(image), intent(in) :: self
        integer :: i

        bytes = 0
        if (.not. allocated(self%workers)) return
        do i = 1, size(self%workers)
            associate (worker => self%workers(i))
                bytes = bytes + worker%work%bytes() + (storage_size(worker) - storage_size(worker%work)) / 8
            end associate
        end do
    end function workspace_bytes

    ! A worker owns one stack over all tiles and bounces. Charge the whole
    ! team against the remaining image budget before allocating any scratch.
    subroutine prepare_workers(self, light, threads, ready)
        class(image), intent(inout) :: self
        type(render_context), intent(in) :: light
        integer, intent(in) :: threads
        logical, intent(out) :: ready
        integer :: i, stat
        integer(int64) :: bytes
        logical :: valid

        ready = .false.
        if (allocated(self%workers)) then
            if (size(self%workers) >= threads) then
                ready = .true.
                return
            end if
            deallocate(self%workers)
        end if
        bytes = light%visibility%workspace_bytes() + (storage_size(self%workers) - storage_size(self%workers%work)) / 8
        if (self%spare / threads < bytes) return
        allocate(self%workers(threads), stat = stat)
        if (stat /= 0) return
        do i = 1, threads
            associate (worker => self%workers(i))
                call light%visibility%reserve(worker%work, valid)
                if (.not. valid) exit
            end associate
        end do
        ready = i > threads
        if (.not. ready) deallocate(self%workers)
    end subroutine prepare_workers

    subroutine advance(self, light, images, packet, threads, elapsed, diagnostic)
        !! The caller owns a read-only scene for one bounded packet. Return
        !! before servicing cancellation, edits or deallocation on the GUI thread.
        class(image), intent(inout) :: self
        type(render_context), intent(in) :: light
        type(raster_texture), optional, intent(in) :: images(:)
        integer, intent(in) :: packet, threads
        real(dp), intent(in) :: elapsed
        type(debug), optional, intent(out) :: diagnostic
        integer :: w, h, i, x, y, n, last, sample, worked, strata, worker, team
        logical :: pilot, ready
        type(trace_counts), allocatable, target :: workers(:)
        type(trace_counts), pointer :: stats
        type(primary_region) :: region
        real(dp) :: front, value(3), delta(3), coverage
        logical :: issue
        interface
            function omp_get_thread_num() bind(c, name="omp_get_thread_num") result(id)
                use, intrinsic :: iso_c_binding, only: c_int
                implicit none(type, external)
                integer(c_int) :: id
            end function omp_get_thread_num
        end interface

        if (self%finished) return
        if (.not. allocated(self%rgb) .or. packet < 1 .or. .not. ieee_is_finite(elapsed) .or. elapsed < 0) then
            call render_error(diagnostic, 2473, "advance", "Invalid image or sampling packet.", &
                "Initialize the image and supply a positive packet size and valid elapsed time.")
            return
        end if
        if (.not. associated(light%visibility) .or. .not. associated(light%scene)) then
            call render_error(diagnostic, 2474, "advance", "The scene is unavailable.", &
                "Attach both the visibility index and material table before sampling.")
            return
        end if
        if (self%settings%seconds > 0 .and. elapsed >= self%settings%seconds) then
            self%finished = .true.
            return
        end if
        w = size(self%rgb, 2)
        h = size(self%rgb, 3)
        last = self%offset + min(packet, w * h - self%offset)
        pilot = self%is_estimating()
        n = merge(self%pilot_passes, self%passes, pilot) + 1
        sample = merge(self%settings%samples + n, n, pilot)
        call camera_region(light, self%settings%scale, w, h, region)
        if (allocated(self%alpha)) region%background = 0
        worked = 0
        front = light%visibility%front_distance(light%camera%center, light%camera%basis(3, :))
        issue = .false.
        team = 1
        !$ if (packet >= 128) team = max(1, threads)
        if (light%visibility%direct_count() > 0) then
            call prepare_workers(self, light, team, ready)
            if (.not. ready) then
                call render_error(diagnostic, 2472, "advance", "Cannot reserve CAD ray workspaces.", &
                    "Increase the memory budget or reduce the image size or worker count.")
                return
            end if
        end if
        ! Keep pointer targets local to this packet. Transfer the worker array
        ! by descriptor so each thread can borrow its scratch without copying.
        if (allocated(self%workers)) call move_alloc(self%workers, workers)
        !$omp parallel default(shared) private(x,y,value,delta,strata,worker,stats,coverage) reduction(.or.:issue) &
        !$omp reduction(+:worked) num_threads(team) if(team>1)
        nullify(stats)
        if (allocated(workers)) then
            worker = 1
            !$ worker = 1 + omp_get_thread_num()
            stats => workers(worker)
        end if
        !$omp do schedule(dynamic,32)
        do i = self%offset, last - 1
            x = mod(i, w) + 1
            y = i / w + 1
            strata = merge(self%settings%pilot, self%settings%samples, pilot)
            if (allocated(self%target) .and. .not. pilot) then
                strata = self%target(x, y)
                if (n > self%target(x, y)) cycle
            end if
            if (outside(region, x, y)) then
                value = region%background
                coverage = 0
                if (allocated(self%guides) .and. n == 1 .and. .not. pilot) self%guides(x, y) = trace_guide()
            else if (allocated(self%guides) .and. n == 1 .and. .not. pilot) then
                call sample_pixel(light, images, self%settings, x, y, i, sample, front, value, issue, &
                    stats, self%guides(x, y), strata, coverage)
            else
                call sample_pixel(light, images, self%settings, x, y, i, sample, front, value, issue, &
                    stats, strata = strata, coverage = coverage)
            end if
            worked = worked + 1
            if (n == 1) then
                self%rgb(:, x, y) = real(value, real32)
                if (allocated(self%alpha)) self%alpha(x, y) = real(coverage, real32)
                if (allocated(self%variance)) self%variance(x, y) = 0
            else
                delta = value - real(self%rgb(:, x, y), dp)
                self%rgb(:, x, y) = self%rgb(:, x, y) + real(delta / n, real32)
                if (allocated(self%alpha)) self%alpha(x, y) = self%alpha(x, y) + real((coverage - self%alpha(x, y)) / n, real32)
                if (allocated(self%variance)) self%variance(x, y) = self%variance(x, y) + real(sum(delta**2) * (n - &
                    1) / n, real32)
            end if
        end do
        !$omp end do
        !$omp end parallel
        if (allocated(workers)) then
            call move_alloc(workers, self%workers)
            do worker = 1, team
                self%unresolved = self%unresolved + self%workers(worker)%rays%unresolved
                self%workers(worker)%rays%unresolved = 0
            end do
            issue = issue .or. self%unresolved > 0
        end if
        ! Reduce just this packet, in pixel order. Avoid scanning the entire
        ! image at a pass boundary on the UI thread.
        self%samples_taken = self%samples_taken + worked
        if (allocated(self%target)) then
            ! At the final pass each pixel has an independent sample count.
            ! Count only retained draws, in the same order for every packet size.
            if (.not. pilot .and. n == self%last_pass) then
                do i = self%offset, last - 1
                    x = mod(i, w) + 1
                    y = i / w + 1
                    strata = self%target(x, y)
                    self%sum_m2 = self%sum_m2 + real(self%variance(x, y), dp) / (real(strata, dp) * (strata - 1))
                end do
            end if
        else if (self%settings%tolerance > 0 .and. n >= 4) then
            do i = self%offset, last - 1
                self%sum_m2 = self%sum_m2 + self%variance(1 + mod(i, w), 1 + i / w)
            end do
        end if
        ! A warning is attached to the first affected packet, independently
        ! of worker order. A time limit or a valid miss is normal completion.
        if (present(diagnostic) .and. issue .and. .not. self%unsupported) then
            if (self%unresolved > 0) then
                call diagnostic%set(debug_warning, 2476, "render", "Some CAD ray intersections were unresolved.", &
                    "advance", "Check the geometry for singularities and coincident surfaces.")
            else
                call diagnostic%set(debug_warning, 2475, "render", "Some material boundaries are ambiguous.", "advance", &
                    "Check overlapping or non-closed transparent surfaces.")
            end if
        end if
        self%unsupported = self%unsupported .or. issue
        self%offset = last
        if (last < w * h) return
        self%offset = 0
        if (pilot) then
            self%pilot_passes = n
            if (n == self%settings%pilot) call allocate_samples(self)
            return
        end if
        self%passes = n
        self%finished = n >= self%last_pass
        if (allocated(self%target)) then
            if (self%finished) self%error = sqrt(self%sum_m2 / (3.0_dp * w * h))
        else if (self%settings%tolerance > 0 .and. n >= 4) then
            ! RMS standard error across RGB channels, in scene-linear units.
            self%error = sqrt(self%sum_m2 / (3.0_dp * w * h * n * (n - 1)))
            self%sum_m2 = 0
            self%finished = self%finished .or. self%error <= self%settings%tolerance
        end if
    end subroutine advance

    ! Filter into separate storage, using only the previous raw frame.
    pure logical function compatible(a, b, width) result(ok)
        type(trace_guide), intent(in) :: a, b
        real(dp), intent(in) :: width
        ok = a%kind > 0 .and. a%kind == b%kind .and. a%object == b%object .and. a%part == b%part .and. &
            a%face == b%face .and. a%material == b%material
        if (.not. ok) return
        ok = dot_product(a%normal, b%normal) > 0.98_real32 .and. maxval(abs(a%albedo - b%albedo)) < 0.025_real32 .and. &
            maxval(abs(a%point - b%point)) < 3 * width .and. abs(dot_product(a%point - b%point, real(a%normal, &
            dp))) < 0.25_dp * width
    end function compatible

    subroutine reconstruct(self, camera, result, ok, previous, prior_camera, same_scene, diagnostic, threads, used_history)
        class(image), intent(in) :: self
        type(viewport_camera), intent(in) :: camera
        real(real32), allocatable, intent(out) :: result(:, :, :)
        logical, intent(out) :: ok
        type(image), optional, intent(in) :: previous
        type(viewport_camera), optional, intent(in) :: prior_camera
        logical, optional, intent(in) :: same_scene
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, intent(in) :: threads
        integer :: workers
        logical, optional, intent(out) :: used_history
        logical :: history
        integer :: x, y, w, h, stat

        if (present(used_history)) used_history = .false.
        ok = .false.
        if (.not. ready(self) .or. .not. usable(camera)) then
            call render_error(diagnostic, 2481, "reconstruct", "No complete guided image.", &
                "Finish sampling with guides enabled and supply the matching camera.")
            return
        end if
        w = size(self%rgb, 2)
        h = size(self%rgb, 3)
        history = present(previous) .and. present(prior_camera) .and. present(same_scene)
        if (history) history = same_scene .and. ready(previous) .and. usable(prior_camera)
        if (history) history = all(shape(previous%rgb) == shape(self%rgb)) .and. &
            previous%settings%scale == self%settings%scale
        allocate(result(3, w, h), stat = stat)
        if (stat /= 0) then
            call render_error(diagnostic, 2409, "reconstruct", "Insufficient storage for filter output.", &
                "Reduce image size.")
            return
        end if
        workers = 1
        if (present(threads)) workers = max(1, threads)
        !$omp parallel do schedule(static) if(workers>1.and.w*h>=16384) private(x) num_threads(workers)
        do y = 1, h
            do x = 1, w
                call pixel(x, y, result(:, x, y))
            end do
        end do
        !$omp end parallel do
        ok = .true.
        if (present(used_history)) used_history = history

    contains

        pure logical function ready(source)
            type(image), intent(in) :: source
            ready = source%is_complete() .and. allocated(source%guides) .and. .not. source%unsupported .and. &
                source%settings%scale > 0
            if (ready) ready = size(source%rgb, 1) == 3 .and. all(shape(source%guides) == [size(source%rgb, 2), &
                size(source%rgb, 3)])
        end function ready

        pure logical function usable(view)
            type(viewport_camera), intent(in) :: view
            usable = view%scale > 0 .and. view%distance >= 0 .and. (view%distance == 0 .or. view%near > 0) .and. &
                all(ieee_is_finite([view%scale, view%screen, view%center, view%distance, view%near])) .and. &
                all(ieee_is_finite(view%basis))
        end function usable

        pure subroutine pixel(u, v, filtered)
            integer, intent(in) :: u, v
            real(real32), intent(out) :: filtered(3)
            integer :: i, j
            real(dp) :: base(3), total(3), lo(3), hi(3), sample(3), weight, sumw, sigma, width, q(3), limit, diff
            associate (g => self%guides(u, v))
                filtered = self%rgb(:, u, v)
                if (g%kind == 0) return
                sigma = self%uncertainty(u, v)
                if (.not. ieee_is_finite(sigma) .or. sigma <= 0) return
                base = real(filtered, dp)
                if (.not. all(ieee_is_finite(base))) return
                if (camera%distance == 0) then
                    width = 1.0_dp / (camera%scale * self%settings%scale)
                else
                    q = project_vertex(camera, g%point)
                    if (.not. camera_visible(camera, q(3))) return
                    width = projection_weight(camera, q(3)) / (camera%scale * self%settings%scale)
                end if
                total = base
                sumw = 1
                lo = base
                hi = base
                limit = min(2 * sigma, 0.12_dp * max(0.01_dp, maxval(base)))
                do j = max(1, v - 1), min(h, v + 1)
                    do i = max(1, u - 1), min(w, u + 1)
                        if (i == u .and. j == v) cycle
                        if (.not. compatible(g, self%guides(i, j), width)) cycle
                        sample = real(self%rgb(:, i, j), dp)
                        diff = maxval(abs(sample - base))
                        if (.not. (diff < limit) .or. .not. all(ieee_is_finite(sample))) cycle
                        ! A smooth cutoff avoids suppressing nearly identical
                        ! samples. Keep the same strict radiance and guide gates.
                        weight = (1 - (diff / limit)**2)**2 / real((u - i)**2 + (v - j)**2, dp)
                        total = total + weight * sample
                        sumw = sumw + weight
                        lo = min(lo, sample)
                        hi = max(hi, sample)
                    end do
                end do
                filtered = real(total / sumw, real32)
                if (.not. history .or. sumw <= 1) return
                q = project_vertex(prior_camera, g%point)
                if (.not. all(ieee_is_finite(q)) .or. .not. camera_visible(prior_camera, q(3))) return
                q(:2) = q(:2) * self%settings%scale
                if (any(q(:2) < 0) .or. q(1) >= w .or. q(2) >= h) return
                i = 1 + int(q(1))
                j = 1 + int(q(2))
                if (.not. compatible(g, previous%guides(i, j), width)) return
                sample = real(previous%rgb(:, i, j), dp)
                if (.not. all(ieee_is_finite(sample)) .or. maxval(abs(sample - base)) > limit) return
                filtered = real((total + min(hi, max(lo, sample))) / (sumw + 1), real32)
            end associate
        end subroutine pixel
    end subroutine reconstruct
end module forcad_render_image
