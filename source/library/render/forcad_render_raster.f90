!> Rasterize native faces, lines and grids into depth, coverage and display buffers.
module forcad_render_raster

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real32

    use forcolormap, only: Colormap, wp, colormaps_list
    use forcad_core, only: cad_grid => grid, coordinate_frame => frame
    use forcad_render_appearance, only: raster_mapping, texture_binding, texture_quad, detail_frame, prepare_detail
    use forcad_render_camera, only: viewport_camera, default_camera, projection_weight, camera_visible, camera_ray, &
        projected_bounds, projected_hull, clip_projected_segment, clip_projected_polygon, projected_fraction
    use forcad_render_environment, only: environment_cache
    use forcad_render_kinds, only: dp
    use forcad_render_scene, only: projected_quad, quad_map, cross2, quad_point
    use forcad_render_shading, only: surface_response, prepare_surface, shade_grid_colors, lit_vertex, shade_fragment, &
        quad_shading, interpolate_shading, projected_face_light, mesh_shadow_color, display_key, display_transform, &
        display_parameters, apply_gain, encode_display, display_input, display_color, render_context, transfer_srgb, &
        trace_counts
    use forcad_render_texture, only: raster_texture

    implicit none(type, external)
    private

    public :: display_rgb_row

    integer, parameter :: strip_width = 24
    type, public :: prepared_grid
        private
        integer :: width = 0, nodes = 0
        real(dp), allocatable :: row_bounds(:, :), box(:, :, :)
        type(surface_response) :: surface
    end type prepared_grid

    integer, parameter :: edge_block = 64
    type, public :: prepared_edges
        private
        integer :: nodes = 0
        real(dp), allocatable :: bounds(:, :)
    end type prepared_edges

    type, public :: radiance_pixel
        private
        real(real32) :: rgba(4) = 0 !! Premultiplied scene radiance and fractional coverage.
        integer(int32) :: overlay = 0 !! Premultiplied display colors for selection, lines and mesh.
    end type radiance_pixel

    integer, parameter, public :: raster_sample_counts(*) = [1, 2, 4, 8, 16, 32, 64]
    integer, parameter :: max_samples = maxval(raster_sample_counts)
    real(dp), parameter :: empty_depth = -huge(1.0_dp)

    type, public :: raster_order
        integer :: index = 0
        integer, private, allocatable :: owner(:, :, :)
        ! Optional band-local visibility buffer. Keep the winning cell and
        ! the first sample that would have shaded it in the immediate path.
        integer, private, allocatable :: head(:)
        integer, private, allocatable :: cells(:, :, :)
        integer(int8), private, allocatable :: trigger(:, :, :)
        integer, private :: base = 0
        logical, private :: resolve = .false.
    contains

        procedure :: pending => pending_grid
    end type raster_order

    ! Slot indices keep mappings valid when a complete workspace is copied.
    ! Grids are allocated only for strips large enough for a shared prepass.
    type :: grid_batch
        type(prepared_grid), allocatable :: prepared
        integer :: mapping = 0
    end type grid_batch

    type, public :: face_raster
        private
        logical, public :: unsupported_boundary = .false.
        type(grid_batch), allocatable :: batches(:)
        type(texture_binding), allocatable :: bindings(:)
        type(prepared_edges), allocatable :: edges(:)
        type(raster_order), public, allocatable :: order
        type(radiance_pixel), public, allocatable :: pixels(:, :)
        ! Hints are local to the current raster band. Lights sharing a slot
        ! can only cause an extra test, never a shared visibility result.
        integer :: blocker(8) = 0
        ! Direct shadows and reflections reuse the same private scratch for a raster band.
        type(trace_counts), allocatable :: worker
        real(dp), allocatable :: depth(:, :, :)
        integer(int32), allocatable :: colors(:, :, :)
        real(real32), allocatable :: radiance(:, :, :, :)
        type(display_transform) :: display = display_transform()
        type(viewport_camera) :: camera = default_camera
        real(dp) :: principal(2) = 0
        integer :: samples = 0, pixel_step = 1, sample_rows = 1, samples_per_row = 1
        real(dp) :: offsets(2, max_samples) = 0.0_dp, sample_margin = 0.0_dp
        integer :: origin(2) = [0, 0], extent(2) = [0, 0], first(2) = [1, 1], last(2) = [0, 0]
    contains

        procedure :: initialize
        procedure :: is_ready => ready
        procedure, nopass :: can_prepare_grid
        procedure :: cover_full_frame
        procedure :: shaded_grid
        procedure :: shaded_quad
        procedure :: section_polygon
        procedure :: save_depth
        procedure :: restore_depth
        procedure :: clear_ink
        procedure :: flat_grid
        procedure :: flat_quad
        procedure, nopass :: field_palette, field_palettes
        procedure :: field
        procedure :: line
        procedure :: polyline
        procedure :: grid_edges
        procedure :: image_bounds
        procedure :: resolve_row
        procedure :: depth_at
        procedure, non_overridable, pass(self) :: prepare_order => prepare_raster_order
        procedure, non_overridable, pass(self) :: may_cover => quad_may_cover_sample
        procedure, non_overridable, pass(self) :: draw_grid => render_grid
        procedure, non_overridable :: bounds_occluded
        procedure, nopass :: display_color
        procedure, nopass :: display_input
        procedure, nopass :: display_rgb_row
        procedure, nopass :: display_row
        procedure, nopass :: environment_row
        procedure, nopass :: group_visible_samples
        procedure, nopass :: mesh_shadow_color
        procedure, non_overridable :: prepare_batches
        procedure, non_overridable :: bind_grid
        procedure, non_overridable :: is_mapped
        procedure, non_overridable :: prepare_edges
        procedure, non_overridable :: prepare_grid
        procedure, nopass :: projected_face_hit
        procedure, nopass :: projected_face_light
        procedure, nopass :: shade_grid_colors
    end type face_raster

    type(face_raster), parameter, public :: default_raster = face_raster()

contains

    pure logical function can_prepare_grid(width)
        integer, intent(in) :: width
        can_prepare_grid = width > 2 * strip_width
    end function can_prepare_grid

    subroutine initialize(self, width, height, x_origin, y_origin, multisample, pixel_step, rows, sample_count, &
        display, camera, diagnostic)
        use forcad_render_diagnostics, only: debug, render_error
        type(debug), optional, intent(out) :: diagnostic
        class(face_raster), intent(out) :: self
        integer, intent(in) :: width, height
        integer, intent(in), optional :: x_origin, y_origin, pixel_step
        logical, intent(in), optional :: multisample
        integer, intent(in), optional :: rows(2)
        integer, intent(in), optional :: sample_count
        class(display_key), intent(in), optional :: display
        type(viewport_camera), intent(in), optional :: camera
        integer :: allocation_status, first, last, x, y, lane

        if (width <= 0 .or. height <= 0) then
            call render_error(diagnostic, 2450, "face_raster%initialize", "Invalid raster dimensions.", &
                "Supply a positive width and height.")
            return
        end if
        if (present(camera)) self%camera = camera
        if (present(pixel_step)) self%pixel_step = max(1, pixel_step)
        self%extent = 1 + ([width, height] - 1) / self%pixel_step
        first = 1
        last = self%extent(2)
        if (present(rows)) then
            first = max(first, rows(1))
            last = min(last, rows(2))
            if (first > last) then
                call render_error(diagnostic, 2450, "face_raster%initialize", "Empty raster band.", &
                    "Choose rows within the raster extent.")
                return
            end if
        end if
        self%sample_margin = 8.0_dp * spacing(real(maxval(self%extent), dp))
        self%samples = 4
        if (present(multisample)) then
            if (.not. multisample) self%samples = 1
        end if
        if (present(sample_count)) self%samples = sample_count
        if (.not. any(self%samples == raster_sample_counts)) then
            call render_error(diagnostic, 2450, "face_raster%initialize", "Unsupported raster sample count.", &
                "Select a count from raster_sample_counts.")
            return
        end if
        select case (self%samples)
        case (2, 4)
            self%sample_rows = 2
        case (8, 16)
            self%sample_rows = 4
        case (32, 64)
            self%sample_rows = 8
        case default
            self%sample_rows = 1
        end select
        self%samples_per_row = self%samples / self%sample_rows
        lane = 0
        do y = 0, self%sample_rows - 1
            do x = 0, self%sample_rows - 1
                if (self%samples_per_row < self%sample_rows .and. mod(x + y, 2) /= 0) cycle
                lane = lane + 1
                self%offsets(:, lane) = ([x, y] + 0.5_dp) / self%sample_rows
            end do
        end do
        allocate(self%depth(self%samples, self%extent(1), first:last), stat = allocation_status)
        if (allocation_status /= 0) then
            call render_error(diagnostic, 2450, "face_raster%initialize", "Raster depth allocation failed.", &
                "Reduce band height or sample count.")
            return
        end if
        allocate(self%colors(self%samples, self%extent(1), first:last), stat = allocation_status)
        if (allocation_status /= 0) then
            deallocate(self%depth)
            call render_error(diagnostic, 2450, "face_raster%initialize", "Raster color allocation failed.", &
                "Reduce band height or sample count.")
            return
        end if
        if (present(display)) then
            if (display%hdr) then
                allocate(self%radiance(4, self%samples, self%extent(1), first:last), stat = allocation_status)
                if (allocation_status /= 0) then
                    deallocate(self%depth, self%colors)
                    call render_error(diagnostic, 2450, "face_raster%initialize", &
                        "Raster radiance allocation failed.", "Reduce band height or sample count.")
                    return
                end if
                self%radiance = 0
                self%display = display_parameters(display)
            end if
        end if
        self%depth = empty_depth
        self%colors = 0_int32
        if (present(x_origin)) self%origin(1) = x_origin
        if (present(y_origin)) self%origin(2) = y_origin
        self%principal = (self%camera%screen - self%origin) / self%pixel_step
        self%first = [self%extent(1), last]
    end subroutine initialize

    logical function ready(self)
        class(face_raster), intent(in) :: self

        ready = allocated(self%depth)
    end function ready

    subroutine cover_full_frame(self)
        class(face_raster), intent(inout) :: self

        if (.not. self%is_ready()) return
        self%first = [1, lbound(self%depth, 3)]
        self%last = [self%extent(1), ubound(self%depth, 3)]
    end subroutine cover_full_frame

    pure logical function quad_may_cover_sample(self, points) result(covered)
        class(face_raster), intent(in) :: self
        real(dp), intent(in) :: points(3, 4)
        real(dp) :: bounds(4)

        if (self%camera%distance > 0) then
            bounds = projected_bounds(self%camera, points)
            covered = .false.
            if (any(bounds(:2) > bounds(3:))) return
        else
            bounds = [minval(points(1, :)), minval(points(2, :)), maxval(points(1, :)), maxval(points(2, :))]
        end if
        covered = bounds_may_cover_sample(self, bounds(:2), bounds(3:))
    end function quad_may_cover_sample

    pure logical function bounds_may_cover_sample(self, lo, hi) result(covered)
        class(face_raster), intent(in) :: self
        real(dp), intent(in) :: lo(2), hi(2)
        real(dp) :: lower, upper, sample_step, first_sample
        integer :: axis

        ! At full resolution sample rows are spaced at exact binary fractions.
        ! Index the last candidate center directly, without dividing per axis.
        if (self%pixel_step == 1) then
            covered = .false.
            do axis = 1, 2
                if (.not. ((hi(axis) - lo(axis)) * self%sample_rows < 1)) cycle
                lower = max(0.0_dp, lo(axis) - self%origin(axis) - self%sample_margin)
                upper = min(real(self%extent(axis), dp), hi(axis) - self%origin(axis) + self%sample_margin)
                if (lower > upper) return
                if (int(upper * self%sample_rows + 0.5_dp, int64) < lower * self%sample_rows + 0.5_dp) return
            end do
            covered = .true.
            return
        end if
        sample_step = real(self%pixel_step, dp) / self%sample_rows
        covered = .false.
        do axis = 1, 2
            lower = lo(axis) - self%origin(axis)
            upper = hi(axis) - self%origin(axis)
            if (.not. (upper - lower < sample_step)) cycle
            first_sample = self%offsets(axis, 1) * self%pixel_step
            lower = max(0.0_dp, lower - self%sample_margin * self%pixel_step)
            upper = min(real(self%extent(axis), dp) * self%pixel_step, upper + self%sample_margin * self%pixel_step)
            if (lower > upper) return
            if (first_sample + sample_step * ceiling((lower - first_sample) / sample_step, kind = int64) > upper) return
        end do
        covered = .true.
    end function bounds_may_cover_sample

    pure subroutine environment_row(environment, camera, light, y, pixels)
        !! Background rays leave the model's coverage, depth and picking buffers untouched.
        type(environment_cache), intent(in) :: environment
        type(viewport_camera), intent(in) :: camera
        class(display_key), intent(in) :: light
        integer, intent(in) :: y
        integer(int32), intent(out) :: pixels(:)
        type(display_transform) :: output
        real(dp) :: origin(3), toward_eye(3), ray(3), rgb(3)
        integer :: x

        output = display_parameters(light)
        if (.not. light%hdr) then
            output%gain = 2.0_dp**light%exposure
            output%compression = 1
            output%transfer = transfer_srgb
        end if
        call camera_ray(camera, [0.5_dp, y - 0.5_dp], origin, toward_eye)
        do x = 1, size(pixels)
            ray = -toward_eye / norm2(toward_eye)
            rgb = apply_gain(environment%sky(ray), output)
            pixels(x) = packed_rgba(nint(encode_display(rgb, output%compression, output%transfer)), 255)
            if (camera%distance <= 0) then
                pixels(2:) = pixels(1)
                return
            end if
            toward_eye = toward_eye - camera%basis(1, :) / (camera%scale * camera%distance)
        end do
    end subroutine environment_row

    ! Before the perspective divide, each corner has a linear screen numerator.
    ! Subtracting the ray at each depth gives two bilinear equations in native UV.
    ! This still works for a folded quad and corners beyond the near plane.
    pure subroutine undo_divide(camera, points, principal, linear)
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: points(:, :), principal(2)
        real(dp), intent(out) :: linear(3, size(points, 2))
        integer :: i

        do i = 1, size(points, 2)
            linear(:2, i) = (points(:2, i) - principal) * projection_weight(camera, points(3, i))
            linear(3, i) = points(3, i)
        end do
    end subroutine undo_divide

    pure subroutine perspective_sample(map, camera, offset, uv, depth, hit)
        type(projected_quad), intent(in) :: map
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: offset(2)
        real(dp), intent(out) :: uv(2), depth
        logical, intent(out) :: hit
        type(projected_quad) :: ray

        ray = map
        ray%origin(:2) = map%origin(:2) - offset * ((camera%distance - map%origin(3)) / camera%distance)
        ray%u(:2) = map%u(:2) + offset * (map%u(3) / camera%distance)
        ray%v(:2) = map%v(:2) + offset * (map%v(3) / camera%distance)
        ray%uv(:2) = map%uv(:2) + offset * (map%uv(3) / camera%distance)
        ray%a = cross2(ray%uv(:2), ray%u(:2))
        ray%det = cross2(ray%u(:2), ray%v(:2))
        call quad_point(ray, [0.0_dp, 0.0_dp], uv, depth, hit, .true., camera%distance - camera%near)
    end subroutine perspective_sample

    pure subroutine projected_face_hit(points, xy, weights, depth, hit, camera)
        type(viewport_camera), optional, intent(in) :: camera
        real(dp), intent(in) :: points(:, :), xy(2)
        real(dp), intent(out) :: weights(:), depth
        logical, intent(out) :: hit
        real(dp) :: relative(3, size(weights))
        integer :: i

        hit = .false.
        weights = 0
        depth = -huge(1.0_dp)
        if (size(points, 1) /= 3 .or. size(points, 2) /= size(weights) .or. size(weights) < 3) return
        if (.not. all(ieee_is_finite(xy)) .or. .not. all(ieee_is_finite(points))) return
        if (present(camera)) then
            if (camera%distance > 0) then
                if (.not. camera_visible(camera, minval(points(3, :)))) return
                call undo_divide(camera, points, camera%screen, relative)
                do i = 1, size(weights)
                    relative(:2, i) = relative(:2, i) - (xy - camera%screen) * ((camera%distance - points(3, &
                        i)) / camera%distance)
                end do
                call face_hit(relative, [0.0_dp, 0.0_dp], weights, depth, hit, camera%distance - camera%near)
                return
            end if
        end if
        call face_hit(points, xy, weights, depth, hit)
    end subroutine projected_face_hit

    pure subroutine face_hit(points, xy, weights, depth, hit, limit)
        real(dp), optional, intent(in) :: limit
        real(dp), intent(in) :: points(:, :), xy(2)
        real(dp), intent(out) :: weights(:), depth
        logical, intent(out) :: hit
        real(dp) :: uv(2), x(size(weights)), t(size(weights)), fraction, edge(2), relative(2), scale, edge_depth
        integer :: edges(size(weights)), i, j, k, pair, count

        hit = .false.
        weights = 0
        depth = -huge(1.0_dp)
        if (any(xy < minval(points(:2, :), dim = 2)) .or. any(xy > maxval(points(:2, :), dim = 2))) return
        if (size(weights) == 4) then
            call quad_point(quad_map(points), xy, uv, depth, hit, .false., limit)
            if (hit) weights = [(1 - uv(1)) * (1 - uv(2)), uv(1) * (1 - uv(2)), uv(1) * uv(2), (1 - uv(1)) * uv(2)]
        else
            call polygon_crossings(points, xy(2), edges, x, t, count)
            do pair = 1, count - 1, 2
                if (x(pair + 1) <= x(pair) .or. xy(1) < x(pair) .or. xy(1) > x(pair + 1)) cycle
                fraction = (xy(1) - x(pair)) / (x(pair + 1) - x(pair))
                do k = pair, pair + 1
                    i = edges(k)
                    j = mod(i, size(weights)) + 1
                    weights(i) = weights(i) + (1 - t(k)) * merge(1 - fraction, fraction, k == pair)
                    weights(j) = weights(j) + t(k) * merge(1 - fraction, fraction, k == pair)
                end do
                depth = dot_product(points(3, :), weights)
                if (present(limit)) then
                    if (depth > limit) then
                        depth = -huge(1.0_dp)
                        weights = 0
                        cycle
                    end if
                end if
                hit = .true.
                return
            end do
        end if
        if (hit) return
        scale = 8 * epsilon(1.0_dp) * max(1.0_dp, maxval(abs(points(:2, :))))
        do i = 1, size(weights)
            j = mod(i, size(weights)) + 1
            edge = points(:2, j) - points(:2, i)
            relative = xy - points(:2, i)
            fraction = 0
            if (dot_product(edge, edge) > tiny(scale)) fraction = max(0.0_dp, min(1.0_dp, dot_product(relative, &
                edge) / dot_product(edge, edge)))
            if (maxval(abs(relative - fraction * edge)) > scale) cycle
            edge_depth = points(3, i) + fraction * (points(3, j) - points(3, i))
            if (edge_depth < depth) cycle
            if (present(limit)) then
                if (edge_depth > limit) cycle
            end if
            weights = 0
            weights(i) = 1 - fraction
            weights(j) = fraction
            depth = edge_depth
            hit = .true.
        end do
    end subroutine face_hit

    pure subroutine polygon_crossings(points, y, edges, x, t, count)
        real(dp), intent(in) :: points(:, :), y
        integer, intent(out) :: edges(:), count
        real(dp), intent(out) :: x(:), t(:)
        integer :: i, j, k
        real(dp) :: f, at

        count = 0
        do i = 1, size(points, 2)
            j = mod(i, size(points, 2)) + 1
            if (y <= min(points(2, i), points(2, j)) .or. y > max(points(2, i), points(2, j))) cycle
            f = (y - points(2, i)) / (points(2, j) - points(2, i))
            at = points(1, i) + f * (points(1, j) - points(1, i))
            k = count
            do while (k > 0)
                if (x(k) <= at) exit
                x(k + 1) = x(k)
                t(k + 1) = t(k)
                edges(k + 1) = edges(k)
                k = k - 1
            end do
            x(k + 1) = at
            t(k + 1) = f
            edges(k + 1) = i
            count = count + 1
        end do
    end subroutine polygon_crossings

    pure function raster_rows(self, rows) result(active)
        class(face_raster), intent(in) :: self
        integer, intent(in), optional :: rows(2)
        integer :: active(2)

        active = [lbound(self%depth, 3), ubound(self%depth, 3)]
        if (present(rows)) then
            active(1) = max(active(1), rows(1))
            active(2) = min(active(2), rows(2))
        end if
    end function raster_rows

    subroutine prepare_raster_order(self, order, rows, batches)
        class(face_raster), intent(in) :: self
        integer, optional, intent(in) :: batches
        type(raster_order), allocatable, intent(out) :: order
        integer, intent(in), optional :: rows(2)
        integer :: active(2), status

        if (.not. self%is_ready()) return
        active = raster_rows(self, rows)
        if (active(1) > active(2)) return
        allocate(order)
        allocate(order%owner(self%samples, self%extent(1), active(1):active(2)), stat = status)
        if (status /= 0) then
            deallocate(order)
            return
        end if
        order%owner = 0
        ! Opt in only for opaque grids with stable, unique indices. If this
        ! extra allocation fails, retain normal depth testing and shading.
        if (.not. present(batches)) return
        if (batches < 1 .or. size(order%owner, kind = int64) > huge(0)) return
        allocate(order%cells(self%samples, self%extent(1), active(1):active(2)), stat = status)
        if (status /= 0) return
        allocate(order%trigger(self%samples, self%extent(1), active(1):active(2)), stat = status)
        if (status == 0) allocate(order%head(batches), stat = status)
        if (status /= 0) then
            deallocate(order%cells)
            if (allocated(order%trigger)) deallocate(order%trigger)
            return
        end if
        ! Negative marks an immediate grid, zero a deferred grid with no winners.
        order%head = -1
    end subroutine prepare_raster_order

    pure logical function pending_grid(self, group) result(pending)
        class(raster_order), intent(in) :: self
        integer, intent(in) :: group

        pending = .false.
        if (.not. self%resolve) return
        if (group > 0 .and. group <= size(self%head)) pending = self%head(group) > 0
    end function pending_grid

    subroutine group_visible_samples(order)
        !! Finish opaque coverage before shading the same grids. Reuse the
        !! tie-breaker array as links, in scanline order within each grid.
        type(raster_order), intent(inout) :: order
        integer :: x, y, s, i, group

        if (.not. allocated(order%head) .or. order%resolve) return
        if (all(order%head < 0)) return
        order%resolve = .true.
        i = size(order%owner)
        do y = ubound(order%owner, 3), lbound(order%owner, 3), -1
            do x = size(order%owner, 2), 1, -1
                do s = size(order%owner, 1), 1, -1
                    group = order%owner(s, x, y)
                    if (group > 0 .and. group <= size(order%head)) then
                        if (order%head(group) >= 0) then
                            order%owner(s, x, y) = order%head(group)
                            order%head(group) = i
                        end if
                    end if
                    i = i - 1
                end do
            end do
        end do
    end subroutine group_visible_samples

    pure subroutine visible_sample(order, x, y, s)
        type(raster_order), intent(in) :: order
        integer, intent(out) :: x, y, s
        integer :: pixel, i

        i = order%head(order%index) - 1
        s = mod(i, size(order%owner, 1)) + 1
        pixel = i / size(order%owner, 1)
        x = mod(pixel, size(order%owner, 2)) + 1
        y = pixel / size(order%owner, 2) + lbound(order%owner, 3)
    end subroutine visible_sample

    subroutine shaded_grid(self, points, colors, width, rows, order)
        class(face_raster), intent(inout) :: self
        real(dp), contiguous, intent(in) :: points(:, :), colors(:, :)
        integer, intent(in) :: width
        integer, intent(in), optional :: rows(2)
        type(raster_order), optional, intent(inout) :: order

        call render_grid(self, points, width, rows, order, colors = colors)
    end subroutine shaded_grid

    pure subroutine strip_bounds(points, width, strip, end_cell, lo, hi)
        real(dp), contiguous, intent(in) :: points(:, :)
        integer, intent(in) :: width, strip, end_cell
        real(dp), intent(out) :: lo(3), hi(3)
        integer :: k

        lo = points(:, strip)
        hi = lo
        do k = strip, end_cell + 1
            lo = min(lo, points(:, k), points(:, k + width))
            hi = max(hi, points(:, k), points(:, k + width))
        end do
    end subroutine strip_bounds

    ! A shared workspace is immutable while bands use it. Missing optional
    ! caches fall back to the same grid and edge traversal without a prepass.
    subroutine prepare_batches(self, grids, mappings, edges)
        class(face_raster), intent(inout) :: self
        integer, intent(in) :: grids, mappings, edges
        integer :: stat

        if (allocated(self%batches)) deallocate(self%batches)
        if (allocated(self%bindings)) deallocate(self%bindings)
        if (allocated(self%edges)) deallocate(self%edges)
        stat = 0
        if (grids > 0) allocate(self%batches(grids), stat = stat)
        if (stat /= 0) return
        if (mappings > 0 .and. grids > 0) allocate(self%bindings(mappings), stat = stat)
        if (stat /= 0) return
        if (edges > 0) allocate(self%edges(edges), stat = stat)
        if (stat /= 0) return
    end subroutine prepare_batches

    subroutine bind_grid(self, batch, slot, image, mapping, counts, source_counts, camera, highlight, face, attachment, field)
        class(face_raster), intent(inout) :: self
        integer, intent(in) :: batch, slot, image, counts(2), source_counts(2), face
        type(raster_mapping), intent(in) :: mapping
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: highlight(3)
        type(coordinate_frame), intent(in) :: attachment
        logical, intent(in) :: field

        if (.not. allocated(self%batches) .or. .not. allocated(self%bindings)) return
        if (batch < 1 .or. batch > size(self%batches) .or. slot < 1 .or. slot > size(self%bindings)) return
        call self%bindings(slot)%bind(image, mapping, counts, source_counts, camera%center, camera%basis, camera%screen, &
            camera%scale, highlight, face, attachment, camera, field)
        self%batches(batch)%mapping = merge(slot, 0, self%bindings(slot)%image > 0)
    end subroutine bind_grid

    pure logical function is_mapped(self, batch)
        class(face_raster), intent(in) :: self
        integer, intent(in) :: batch

        is_mapped = .false.
        if (.not. allocated(self%batches)) return
        if (batch < 1 .or. batch > size(self%batches)) return
        is_mapped = self%batches(batch)%mapping > 0
    end function is_mapped

    ! Workers resolve a read-only batch by index. No pointer to a worker's
    ! input or another raster escapes the call.
    pure subroutine batch_inputs(workspace, batch, mapping, prepared)
        type(face_raster), optional, intent(in) :: workspace
        integer, optional, intent(in) :: batch
        integer, intent(out) :: mapping
        logical, optional, intent(out) :: prepared

        mapping = 0
        if (present(prepared)) prepared = .false.
        if (.not. present(workspace) .or. .not. present(batch)) return
        if (.not. allocated(workspace%batches)) return
        if (batch < 1 .or. batch > size(workspace%batches)) return
        associate (entry => workspace%batches(batch))
            mapping = entry%mapping
            if (present(prepared)) prepared = allocated(entry%prepared)
        end associate
    end subroutine batch_inputs

    ! Build only for wide grids traversed by several bands. The owner must use the
    ! same immutable projected points and lighting until all band workers finish.
    ! Storage grows with strips, independent of sample count and number of bands.
    pure subroutine prepare_grid(self, batch, points, width, lighting, ok)
        class(face_raster), intent(inout) :: self
        integer, intent(in) :: batch
        logical, optional, intent(out) :: ok
        type(prepared_grid), allocatable :: prepared
        real(dp), contiguous, intent(in) :: points(:, :)
        integer, intent(in) :: width
        type(render_context), intent(in) :: lighting
        integer :: status, rows, columns, row, column, start, strip, end_cell
        real(dp) :: lo(3), hi(3)

        if (present(ok)) ok = .false.
        if (.not. allocated(self%batches)) return
        if (batch < 1 .or. batch > size(self%batches)) return
        if (allocated(self%batches(batch)%prepared)) deallocate(self%batches(batch)%prepared)
        if (.not. can_prepare_grid(width) .or. size(points, 1) /= 3) return
        if (mod(size(points, 2), width) /= 0 .or. lighting%pixels_per_unit <= 0) return
        rows = size(points, 2) / width - 1
        if (rows < 1) return
        columns = 1 + (width - 2) / strip_width
        allocate(prepared, stat = status)
        if (status /= 0) return
        allocate(prepared%row_bounds(3, rows), stat = status)
        if (status == 0) allocate(prepared%box(6, columns, rows), stat = status)
        if (status /= 0) then
            deallocate(prepared)
            return
        end if
        prepared%width = width
        prepared%nodes = size(points, 2)
        do row = 1, rows
            start = 1 + (row - 1) * width
            do column = 1, columns
                strip = start + (column - 1) * strip_width
                end_cell = min(strip + strip_width - 1, start + width - 2)
                call strip_bounds(points, width, strip, end_cell, lo, hi)
                prepared%box(:, column, row) = [lo, hi]
            end do
            prepared%row_bounds(:, row) = [minval(prepared%box(2, :, row)), maxval(prepared%box(5, :, row)), &
                maxval(prepared%box(6, :, row))]
        end do
        call prepare_surface(lighting, prepared%surface, points)
        call move_alloc(prepared, self%batches(batch)%prepared)
        if (present(ok)) ok = .true.
    end subroutine prepare_grid

    subroutine render_grid(self, points, width, rows, order, lighting, colors, texture, images, ticks, workspace, batch)
        ! Optional worker-local clock ticks for coverage/fill and vertex shading respectively.
        integer(int64), optional, intent(inout) :: ticks(2)
        integer(int64) :: started, finished, lit_start, lit_end, shading
        type(texture_binding), optional, intent(in) :: texture
        type(face_raster), optional, intent(in) :: workspace
        integer, optional, intent(in) :: batch
        integer :: binding
        type(raster_texture), optional, intent(in) :: images(:)
        class(face_raster), intent(inout) :: self
        real(dp), contiguous, intent(in) :: points(:, :)
        real(dp), optional, contiguous, intent(in) :: colors(:, :)
        type(render_context), optional, intent(in) :: lighting
        integer :: row, column
        integer, intent(in) :: width
        integer, intent(in), optional :: rows(2)
        type(raster_order), optional, intent(inout) :: order
        integer, parameter :: slots = 256
        integer :: strip, end_cell
        real(dp) :: lo(3), hi(3)
        logical :: defer, resolve
        integer :: ix, iy, sample, bucket, last_bucket, heads(0:255), link
        integer :: offsets(4), column_offsets(4), cache_offsets(4), start, base, vertices(4), active(2), keys(slots), &
            k, slot
        real(dp) :: cache(3, slots), pos(3, 4), lower(2), upper(2)
        integer :: first(2), last(2)
        real(dp) :: ymin, ymax, quad(3, 4), rgb(3, 4), xmin, xmax, bounds(4), limit
        integer(int32) :: overlay

        type(surface_response) :: local_surface
        logical :: indexed

        if (.not. self%is_ready()) return
        if (width < 2 .or. size(points, 1) /= 3) return
        if (mod(size(points, 2), width) /= 0) return
        call batch_inputs(workspace, batch, binding, indexed)
        if (indexed) then
            associate (grid => workspace%batches(batch)%prepared)
                indexed = grid%width == width .and. grid%nodes == size(points, 2)
            end associate
        end if
        if (present(lighting)) then
            if (lighting%pixels_per_unit <= 0) return
            if (indexed) then
                call rasterize(workspace%batches(batch)%prepared%surface)
                return
            end if
            call prepare_surface(lighting, local_surface, points)
        else
            if (.not. present(colors)) return
            if (any(shape(points) /= shape(colors))) return
            local_surface%shadows = .false.
            local_surface%detailed = .false.
        end if
        call rasterize(local_surface)

    contains

        ! Borrow the immutable response and its light indices for the whole grid.
        subroutine rasterize(surface)
            type(surface_response), intent(in) :: surface
            if (binding > 0) then
                call draw_grid(surface, workspace%bindings(binding))
            else
                call draw_grid(surface, texture)
            end if
        end subroutine rasterize

        subroutine draw_grid(surface, mapping)
            type(surface_response), intent(in) :: surface
            type(texture_binding), optional, intent(in) :: mapping
            if (present(lighting)) keys(:min(slots, size(points, 2))) = 0
            active = raster_rows(self, rows)
            if (active(1) > active(2)) return
            if (present(order)) then
                if (.not. allocated(order%owner)) return
                if (size(order%owner, 1) /= self%samples .or. size(order%owner, 2) /= self%extent(1)) return
                if (lbound(order%owner, 3) > active(1) .or. ubound(order%owner, 3) < active(2)) return
            end if
            resolve = .false.
            defer = .false.
            if (present(order)) then
                resolve = order%resolve
                if (resolve) then
                    if (.not. order%pending(order%index)) return
                    if (.not. (surface%shadows .or. surface%detailed)) return
                else if (allocated(order%head)) then
                    ! Keep variable opacity and transmission on the immediate path.
                    ! Hidden transmissive surfaces may report unsupported boundaries.
                    defer = surface%shadows .or. surface%detailed
                    if (order%index < 1 .or. order%index > size(order%head)) defer = .false.
                    if (surface%detailed) then
                        if (lighting%detail%channel(3) > 0 .or. lighting%detail%transmission > 0) defer = .false.
                    end if
                    if (defer) order%head(order%index) = 0
                end if
            end if
            if (present(ticks)) then
                shading = 0
                call system_clock(started)
            end if
            overlay = 0
            if (allocated(self%radiance)) overlay = selection_ink(lighting, 255)
            offsets = cad_grid%quad_offsets(width)
            ! Compute columns once per grid instead of dividing at each vertex cache miss.
            column_offsets = offsets - merge(width, 0, offsets >= width)
            ! Separate adjacent rows when their vertices would repeatedly evict
            ! one another. The cache key is still the exact vertex index.
            cache_offsets = offsets
            if (mod(width + 1, slots) <= 2) then
                where (offsets >= width) cache_offsets = column_offsets + slots / 2
            end if
            xmin = self%origin(1)
            xmax = xmin + self%extent(1) * real(self%pixel_step, dp)
            ymin = self%origin(2) + (active(1) - 1) * real(self%pixel_step, dp)
            ymax = self%origin(2) + active(2) * real(self%pixel_step, dp)
            limit = huge(1.0_dp)
            if (self%camera%distance > 0) limit = self%camera%distance - self%camera%near
            if (resolve) then
                ! Coverage and ties are final. Relink only this grid's opaque
                ! samples by cell so each run shares the map, detail frame and
                ! corner setup. Hash collisions just split runs. The exact cell
                ! ID, original trigger, depth and sample location remain intact.
                ! Subpixel grids have little reuse across scanlines. Keep
                ! their original traversal to preserve locality.
                if (present(mapping) .and. size(points, 2) > 4 .and. size(points, 2, &
                    kind = int64) <= product(int(self%extent, int64))) then
                    heads = 0
                    last_bucket = ubound(heads, 1)
                    do while (order%head(order%index) > 0)
                        link = order%head(order%index)
                        call visible_sample(order, ix, iy, sample)
                        base = order%cells(sample, ix, iy)
                        bucket = iand(ieor(base, ishft(base, -8)), last_bucket)
                        order%head(order%index) = order%owner(sample, ix, iy)
                        order%owner(sample, ix, iy) = heads(bucket)
                        heads(bucket) = link
                    end do
                else
                    last_bucket = 0
                    heads(0) = order%head(order%index)
                end if
                do bucket = 0, last_bucket
                    order%head(order%index) = heads(bucket)
                    do while (order%head(order%index) > 0)
                        call visible_sample(order, ix, iy, sample)
                        base = order%cells(sample, ix, iy)
                        if (base < 1 .or. base >= size(points, 2) - width) return
                        start = base - mod(base - 1, width)
                        vertices = base + offsets
                        quad = points(:, vertices)
                        call local_quad(self, quad, pos)
                        lower = 0
                        upper = 0
                        first = 1
                        last = 1
                        order%base = base
                        call paint_cell(surface, mapping)
                    end do
                end do
            else
                row = 0
                do start = 1, size(points, 2) - width, width
                    row = row + 1
                    if (indexed) then
                        if (workspace%batches(batch)%prepared%row_bounds(3, row) <= limit) then
                            if (workspace%batches(batch)%prepared%row_bounds(2, row) < ymin .or. &
                                workspace%batches(batch)%prepared%row_bounds(1, row) > ymax) cycle
                        end if
                    else if (all(points(2, start:start + 2 * width - 1) < ymin) .or. all(points(2, &
                        start:start + 2 * width - 1) > ymax)) then
                        if (self%camera%distance <= 0) cycle
                        if (maxval(points(3, start:start + 2 * width - 1)) <= limit) cycle
                    end if
                    ! Test whole strips before individual quads on wide refined grids.
                    ! No reordering, and near-plane crossings retain per-cell clipping.
                    column = 0
                    do strip = start, start + width - 2, strip_width
                        column = column + 1
                        end_cell = min(strip + strip_width - 1, start + width - 2)
                        if (can_prepare_grid(width) .and. end_cell - strip >= 7) then
                            if (indexed) then
                                lo = workspace%batches(batch)%prepared%box(:3, column, row)
                                hi = workspace%batches(batch)%prepared%box(4:, column, row)
                            else
                                call strip_bounds(points, width, strip, end_cell, lo, hi)
                            end if
                            if (lo(3) > limit) cycle
                            if (hi(3) <= limit) then
                                if (hi(2) < ymin .or. lo(2) > ymax .or. hi(1) < xmin .or. lo(1) > xmax) cycle
                                if (bounds_occluded(self, lo, hi, rows)) cycle
                            end if
                        end if
                        do base = strip, end_cell
                            vertices = base + offsets
                            quad = points(:, vertices)
                            ! Reuse the screen bounds for band culling, sample coverage and rasterization.
                            if (self%camera%distance > 0 .and. maxval(quad(3, :)) > limit) then
                                if (minval(quad(3, :)) > limit) cycle
                                bounds = projected_bounds(self%camera, quad)
                                lower = bounds(:2)
                                upper = bounds(3:)
                                if (upper(2) < ymin .or. lower(2) > ymax) cycle
                            else
                                lower(2) = minval(quad(2, :))
                                upper(2) = maxval(quad(2, :))
                                if (upper(2) < ymin .or. lower(2) > ymax) cycle
                                lower(1) = minval(quad(1, :))
                                upper(1) = maxval(quad(1, :))
                            end if
                            if (upper(1) < xmin .or. lower(1) > xmax) cycle
                            ! With one sample, the span test below already checks the exact center.
                            if (self%samples > 1) then
                                if (.not. bounds_may_cover_sample(self, lower, upper)) cycle
                            end if
                            if (.not. visible_quad(self, quad, rows, pos, lower, upper, first, last)) cycle
                            if (defer) order%base = base
                            call paint_cell(surface, mapping)
                        end do
                    end do
                end do
            end if
            if (present(order)) order%base = 0
            if (present(ticks)) then
                call system_clock(finished)
                ticks = ticks + [finished - started - shading, shading]
            end if
        end subroutine draw_grid

        subroutine paint_cell(surface, mapping)
            type(surface_response), intent(in) :: surface
            type(texture_binding), optional, intent(in) :: mapping
            ! The coverage pass records only depth, cell and sample. Compute
            ! vertex normals once, when resolving the surviving samples.
            if (defer) then
                call fill_quad(self, pos, lower, upper, first, last, 255, [0.0_dp, 0.0_dp, 0.0_dp], overlay, &
                    order = order)
                return
            end if
            if (present(lighting)) then
                if (present(ticks)) call system_clock(lit_start)
                do k = 1, 4
                    slot = 1 + mod(base - 1 + cache_offsets(k), slots)
                    if (keys(slot) /= vertices(k)) then
                        cache(:, slot) = lit_vertex(points, vertices(k), base - start + column_offsets(k), width, &
                            lighting, surface, surface%shadows .or. surface%detailed)
                        keys(slot) = vertices(k)
                    end if
                    rgb(:, k) = cache(:, slot)
                end do
                if (present(ticks)) then
                    call system_clock(lit_end)
                    shading = shading + (lit_end - lit_start)
                end if
            else
                rgb = colors(:, vertices)
            end if
            if (.not. resolve .and. .not. all(ieee_is_finite(rgb))) return
            if (present(mapping) .and. present(images)) then
                call textured_fill(self, pos, lower, upper, first, last, 255, rgb, mapping, images, quad, base, &
                    overlay, order, lighting, surface)
            else
                call fill_quad(self, pos, lower, upper, first, last, 255, rgb(:, 1), overlay, rgb, order, &
                    lighting = lighting, surface = surface, images = images)
            end if
        end subroutine paint_cell
    end subroutine render_grid

    pure real(dp) function depth_ceiling(lo, hi) result(ceiling)
        real(dp), intent(in) :: lo, hi

        real(dp) :: margin

        margin = sqrt(epsilon(hi)) * max(1.0_dp, abs(lo), abs(hi))
        ceiling = huge(hi)
        if (hi <= huge(hi) - margin) ceiling = hi + margin
    end function depth_ceiling

    pure logical function bounds_occluded(self, lo, hi, rows) result(hidden)
        class(face_raster), intent(in) :: self
        real(dp), intent(in) :: lo(3), hi(3)
        integer, intent(in), optional :: rows(2)
        integer :: first(2), last(2), active(2)
        real(dp) :: lower(2), upper(2)

        hidden = .false.
        if (.not. allocated(self%depth)) return
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (any(lo > hi)) return
        if (self%camera%distance > 0) then
            if (.not. camera_visible(self%camera, hi(3))) return
        end if
        lower = (lo(:2) - self%origin) / self%pixel_step - self%offsets(:, self%samples) - self%sample_margin
        upper = (hi(:2) - self%origin) / self%pixel_step - self%offsets(:, 1) + self%sample_margin
        if (.not. all(ieee_is_finite(lower)) .or. .not. all(ieee_is_finite(upper))) return
        lower = max(lower, 0.0_dp)
        upper = min(upper, real(self%extent - 1, dp))
        active = raster_rows(self, rows)
        lower(2) = max(lower(2), real(active(1) - 1, dp))
        upper(2) = min(upper(2), real(active(2) - 1, dp))
        hidden = .true.
        if (any(lower > upper)) return
        first = 1 + ceiling(lower)
        last = 1 + floor(upper)
        if (any(first > last)) return
        hidden = span_occluded(self, first, last, lo(3), hi(3))
    end function bounds_occluded

    pure logical function span_occluded(self, first, last, lo, hi) result(hidden)
        class(face_raster), intent(in) :: self
        integer, intent(in) :: first(2), last(2)
        real(dp), intent(in) :: lo, hi
        real(dp) :: nearest
        integer :: x, y

        hidden = .false.
        if (self%depth(1, first(1), first(2)) <= hi) return
        if (self%depth(1, last(1), last(2)) <= hi) return
        nearest = depth_ceiling(lo, hi)
        if (self%samples == 2) then
            ! Keep the two diagonal samples in the same inner loop.
            do y = first(2), last(2)
                do x = first(1), last(1)
                    if (min(self%depth(1, x, y), self%depth(2, x, y)) <= nearest) return
                end do
            end do
        else if (self%samples > 1) then
            do y = first(2), last(2)
                do x = first(1), last(1)
                    if (.not. all(self%depth(:, x, y) > nearest)) return
                end do
            end do
        else
            do y = first(2), last(2)
                if (.not. all(self%depth(1, first(1):last(1), y) > nearest)) return
            end do
        end if
        hidden = .true.
    end function span_occluded

    subroutine shaded_quad(self, points, colors, opacity, rows, texture, base, images, lighting, workspace, batch)
        type(render_context), optional, intent(in) :: lighting
        type(texture_binding), optional, intent(in) :: texture
        type(face_raster), optional, intent(in) :: workspace
        integer, optional, intent(in) :: batch
        integer :: binding
        type(raster_texture), optional, intent(in) :: images(:)
        integer, optional, intent(in) :: base
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(3, 4), colors(3, 4)
        integer, intent(in) :: opacity
        integer, optional, intent(in) :: rows(2)

        if (.not. all(ieee_is_finite(colors))) return
        call batch_inputs(workspace, batch, binding)
        if (binding > 0) then
            call draw_quad(self, points, opacity, colors(:, 1), rows, colors, workspace%bindings(binding), &
                base, images, lighting)
        else
            call draw_quad(self, points, opacity, colors(:, 1), rows, colors, texture, base, images, lighting)
        end if
    end subroutine shaded_quad

    subroutine save_depth(self, samples)
        !! Store the opaque samples of this band without resolving visibility.
        class(face_raster), intent(in) :: self
        real(dp), intent(out) :: samples(:, :, :)

        if (self%is_ready()) then
            if (all(shape(samples) == shape(self%depth))) then
                samples = self%depth
                return
            end if
        end if
        samples = empty_depth
    end subroutine save_depth

    subroutine restore_depth(self, samples, origin)
        !! A highlight tile can extend beyond the bounds of the underlying scene.
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: samples(:, :, :)
        integer, intent(in) :: origin(2)
        integer :: lo(2), hi(2), offset(2)

        if (.not. self%is_ready()) return
        if (size(samples, 1) /= self%samples .or. self%pixel_step /= 1) return
        offset = self%origin - origin
        lo = max([1, lbound(self%depth, 3)], 1 - offset)
        hi = min([self%extent(1), ubound(self%depth, 3)], [size(samples, 2), size(samples, 3)] - offset)
        if (any(lo > hi)) return
        ! A cropped scanline starts its depth recurrence at a different x.
        ! Allow the accumulated roundoff only on the unlit copy. The source
        ! and the independent geometric pick remain exact.
        associate (tile => self%depth(:, lo(1):hi(1), lo(2):hi(2)))
            tile = samples(:, lo(1) + offset(1):hi(1) + offset(1), lo(2) + offset(2):hi(2) + offset(2))
            where (tile > empty_depth)
                tile = tile - (size(samples, 2) * epsilon(1.0_dp)) * max(1.0_dp, abs(tile))
            end where
        end associate
    end subroutine restore_depth

    subroutine clear_ink(self)
        !! Keep occlusion for a second, unlit pass.
        class(face_raster), intent(inout) :: self

        if (allocated(self%colors)) self%colors = 0
        if (allocated(self%radiance)) self%radiance = 0
    end subroutine clear_ink

    subroutine flat_grid(self, points, counts, rgb, opacity)
        !! Reuse the native quad coverage and perspective rules for unlit overlays.
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(:, :), rgb(3)
        integer, intent(in) :: counts(2), opacity
        integer :: row, col, a, b

        if (opacity <= 0 .or. any(counts < 2) .or. size(points, 1) /= 3) return
        if (size(points, 2) / counts(1) < counts(2)) return
        do row = 1, counts(2) - 1
            do col = 1, counts(1) - 1
                a = col + (row - 1) * counts(1)
                b = a + counts(1)
                call self%flat_quad(points(:, [a, a + 1, b + 1, b]), rgb, opacity)
            end do
        end do
    end subroutine flat_grid

    pure function field_palettes() result(names)
        character(len(colormaps_list)) :: names(size(colormaps_list))

        names = colormaps_list
    end function field_palettes

    !> Prepare once per scale. The built-in maps can have different native level counts.
    pure subroutine field_palette(name, colors, ok)
        character(*), intent(in) :: name
        integer, intent(out) :: colors(:, :)
        logical, intent(out) :: ok
        type(Colormap) :: map
        integer :: i, levels

        colors = 0
        levels = size(colors, 2)
        ok = size(colors, 1) == 3 .and. levels > 1 .and. any(colormaps_list == name)
        if (.not. ok) return
        call map%set(name, 0.0_wp, 1.0_wp)
        ok = map%get_name() == name
        if (.not. ok) return
        do i = 1, levels
            call map%compute_RGB(real(i - 1, wp) / (levels - 1), colors(1, i), colors(2, i), colors(3, i))
        end do
    end subroutine field_palette

    pure function field_rgb(value, limits, palette) result(rgb)
        real(dp), intent(in) :: value, limits(2)
        integer, intent(in) :: palette(:, :)
        integer :: rgb(3), n
        real(dp) :: fraction

        n = size(palette, 2)
        if (limits(2) == limits(1)) then
            fraction = 0.5_dp
        else if (value <= limits(1)) then
            fraction = 0
        else if (value >= limits(2)) then
            fraction = 1
        else if (limits(1) < 0 .and. limits(2) > huge(value) + min(limits(1), 0.0_dp)) then
            fraction = (value/2 - limits(1)/2) / (limits(2)/2 - limits(1)/2)
        else
            fraction = (value - limits(1)) / (limits(2) - limits(1))
        end if
        rgb = max(0, min(255, palette(:, 1 + nint(fraction * (n - 1)))))
    end function field_rgb

    !> Draw one projected native segment, quad or section polygon. Supply one
    !> scalar per vertex or a single constant per cell. Map after interpolation
    !> so clipping the color scale never changes the underlying field gradient.
    subroutine field(self, points, values, limits, colors, rows, width)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(:, :), limits(2)
        real(dp), intent(in) :: values(:)
        integer, intent(in) :: colors(:, :)
        integer, optional, intent(in) :: rows(2)
        real(dp), optional, intent(in) :: width
        real(dp) :: rgb(3), stroke
        integer :: n

        n = size(points, 2)
        if (.not. self%is_ready() .or. size(points, 1) /= 3 .or. n < 2) return
        if (size(values) /= 1 .and. size(values) /= n) return
        if (size(colors, 1) /= 3 .or. size(colors, 2) < 2) return
        if (.not. all(ieee_is_finite(values)) .or. .not. all(ieee_is_finite(limits))) return
        if (limits(1) > limits(2) .or. .not. all(ieee_is_finite(points))) return
        rgb = real(field_rgb(values(1), limits, colors), dp)
        if (n == 2) then
            stroke = 1.0_dp
            if (present(width)) stroke = width
            if (.not. ieee_is_finite(stroke) .or. stroke <= 0) return
            call raster_line(self, points(:, 1), points(:, 2), 255, fragment_color(rgb, 255), &
                stroke_radius(self, stroke), 0.0_dp, .true., rows, values, limits, colors)
        else if (all(values == values(1))) then
            call draw_polygon(self, points, rgb, rows)
        else if (n == 4) then
            call draw_quad(self, points, 255, rgb, rows, field_data=values, limits=limits, palette=colors)
        else
            call draw_polygon(self, points, rgb, rows, values, limits, colors)
        end if
    end subroutine field

    subroutine flat_quad(self, points, rgb, opacity, rows)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(3, 4), rgb(3)
        integer, intent(in) :: opacity
        integer, optional, intent(in) :: rows(2)

        call draw_quad(self, points, opacity, rgb, rows)
    end subroutine flat_quad

    pure integer(int32) function selection_ink(lighting, alpha) result(overlay)
        type(render_context), optional, intent(in) :: lighting
        integer, intent(in) :: alpha

        overlay = 0
        if (.not. present(lighting)) return
        if (.not. ieee_is_finite(lighting%amount) .or. .not. all(ieee_is_finite(lighting%tint))) return
        if (lighting%amount > 0) overlay = fragment_color(lighting%tint, nint(alpha * min(1.0_dp, lighting%amount)))
    end function selection_ink

    pure subroutine store_sample(z, color, s, x, y, depth, fragment, alpha, order, stored)
        real(dp), intent(inout) :: z
        integer(int32), intent(inout) :: color
        integer, intent(in) :: s, x, y, alpha
        real(dp), intent(in) :: depth
        integer(int32), intent(in) :: fragment
        type(raster_order), optional, intent(inout) :: order
        logical, optional, intent(out) :: stored

        if (alpha == 255) then
            if (present(order)) then
                if (depth == z) then
                    if (order%index < order%owner(s, x, y)) then
                        if (present(stored)) stored = .false.
                        return
                    end if
                end if
                order%owner(s, x, y) = order%index
            end if
            z = depth
            color = fragment
        else
            color = blend_sample(fragment, color, alpha)
        end if
        if (present(stored)) stored = .true.
    end subroutine store_sample

    subroutine store_radiance(self, s, x, y, depth, fragment, alpha, order, linear)
        class(face_raster), intent(inout) :: self
        integer, intent(in) :: s, x, y, alpha
        real(dp), intent(in) :: depth
        integer(int32), intent(in) :: fragment
        type(raster_order), optional, intent(inout) :: order
        real(dp), intent(in), optional :: linear(3)
        real(real32) :: weight
        logical :: stored

        call store_sample(self%depth(s, x, y), self%colors(s, x, y), s, x, y, depth, fragment, alpha, order, stored)
        if (.not. stored) return
        ! Coverage is split between linear light and display-space overlays.
        ! Both layers occlude the old sample by the full foreground opacity.
        associate (rgba => self%radiance(:, s, x, y))
            if (alpha == 255) then
                rgba = 0
            else
                rgba = rgba * (real(255 - alpha, real32) / 255)
            end if
            if (present(linear)) then
                weight = real(alpha - ibits(fragment, 24, 8), real32) / 255
                rgba(:3) = rgba(:3) + weight * real(max(0.0_dp, min(real(huge(weight), dp), linear)), real32)
                rgba(4) = rgba(4) + weight
            end if
        end associate
    end subroutine store_radiance

    subroutine convex_fill(self, pos, first, last, slope, alpha, fragment, map, planar, shading, order, pattern, texels)
        logical, intent(in) :: planar
        type(texture_quad), intent(in), optional :: pattern
        integer(int32), intent(in), optional, contiguous :: texels(:, :)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: pos(3, 4), slope(2)
        integer, intent(in) :: first(2), last(2), alpha
        integer(int32), intent(in) :: fragment
        type(projected_quad), intent(in) :: map
        type(quad_shading), intent(in), optional :: shading
        type(raster_order), optional, intent(inout) :: order
        real(dp) :: uv(2), hit_depth, sample_depth, shade(3)
        integer(int32) :: ink
        logical :: hit
        real(dp) :: sx(2), sy, d, lo, hi, depth_limit, until
        integer :: row, lane, s, x, y, first_x, last_x, side, next, sides(4), n, k
        real(dp) :: ymin(4), ymax(4), dxdy(4), xmin(4), pad, zmax, span_pad

        zmax = maxval(pos(3, :))
        depth_limit = depth_ceiling(minval(pos(3, :)), zmax)
        pad = self%sample_margin + 128 * epsilon(1.0_dp) * maxval(abs(pos(:2, :)))
        do side = 1, 4
            next = mod(side, 4) + 1
            if (pos(2, side) <= pos(2, next)) then
                ymin(side) = pos(2, side)
                ymax(side) = pos(2, next)
                xmin(side) = pos(1, side)
            else
                ymin(side) = pos(2, next)
                ymax(side) = pos(2, side)
                xmin(side) = pos(1, next)
            end if
            dxdy(side) = 0
            if (ymax(side) > ymin(side)) dxdy(side) = (pos(1, next) - pos(1, side)) / (pos(2, next) - pos(2, side))
        end do
        until = -huge(1.0_dp)
        n = 0
        do y = first(2), last(2)
            do row = 1, self%samples, self%samples_per_row
                sy = y - 1 + self%offsets(2, row)
                ! Reuse the two active edges until the scanline crosses a vertex.
                if (sy > until) then
                    n = 0
                    until = huge(sy)
                    do side = 1, 4
                        if (sy > ymax(side)) cycle
                        if (sy <= ymin(side)) then
                            until = min(until, ymin(side))
                            cycle
                        end if
                        n = n + 1
                        sides(n) = side
                        until = min(until, ymax(side))
                    end do
                end if
                if (.not. planar .and. any(abs(sy - pos(2, :)) <= pad)) then
                    ! A nearly horizontal edge or a vertex can belong to either
                    ! scanline. Test the whole row with the native quad solver.
                    lo = first(1) - 1
                    hi = last(1)
                else
                    if (n /= 2) cycle
                    do k = 1, 2
                        side = sides(k)
                        sx(k) = xmin(side) + (sy - ymin(side)) * dxdy(side)
                    end do
                    lo = minval(sx)
                    hi = maxval(sx)
                    if (.not. planar) then
                        span_pad = pad * (1 + maxval(abs(dxdy(sides(:2)))))
                        lo = lo - span_pad
                        hi = hi + span_pad
                    end if
                end if
                do lane = 0, self%samples_per_row - 1
                    s = row + lane
                    if (.not. planar) then
                        ! For warped faces the span only rejects outside samples.
                        ! Retain bilinear depth, edge ownership and interpolation.
                        first_x = 1 + ceiling(max(real(first(1) - 1, dp), min(real(last(1), dp), lo - self%offsets(1, &
                            s))))
                        last_x = 1 + floor(max(real(first(1) - 2, dp), min(real(last(1) - 1, dp), hi - self%offsets(1, &
                            s))))
                        do x = first_x, last_x
                            if (self%depth(s, x, y) > zmax) cycle
                            call quad_point(map, [x - 1 + self%offsets(1, s), sy], uv, hit_depth, hit, .true.)
                            if (.not. hit .or. hit_depth < self%depth(s, x, y)) cycle
                            ink = fragment
                            if (present(shading)) ink = fragment_color(interpolate_shading(shading, uv), alpha)
                            call store_sample(self%depth(s, x, y), self%colors(s, x, y), s, x, y, hit_depth, ink, &
                                alpha, order)
                        end do
                        cycle
                    end if
                    ! For a single column the half-open span is just a sample
                    ! test. Subtract the same offsets as the general scanline.
                    if (first(1) == last(1)) then
                        first_x = first(1)
                        if (lo - self%offsets(1, s) >= first_x - 1 .or. hi - self%offsets(1, s) < first_x - 1) cycle
                        last_x = first_x
                    else
                        first_x = 2 + floor(max(real(first(1) - 2, dp), min(real(last(1), dp), lo - self%offsets(1, &
                            s))))
                        last_x = 1 + floor(max(real(first(1) - 2, dp), min(real(last(1) - 1, dp), hi - self%offsets(1, &
                            s))))
                        if (first_x > last_x) cycle
                    end if
                    d = pos(3, 1) + (first_x - 1 + self%offsets(1, s) - pos(1, 1)) * slope(1) + (sy - pos(2, &
                        1)) * slope(2)
                    if (present(shading)) then
                        do x = first_x, last_x
                            sample_depth = min(d, depth_limit)
                            d = d + slope(1)
                            if (sample_depth < self%depth(s, x, y)) cycle
                            call quad_point(map, [x - 1 + self%offsets(1, s), sy], uv, hit_depth, hit, .false.)
                            if (.not. hit) cycle
                            shade = interpolate_shading(shading, uv)
                            if (present(pattern)) shade = pattern%color(texels, uv, shade, &
                                linear_light = allocated(self%radiance))
                            if (allocated(self%radiance)) then
                                call store_radiance(self, s, x, y, sample_depth, fragment, alpha, order, shade)
                            else
                                ink = fragment_color(shade, alpha)
                                call store_sample(self%depth(s, x, y), self%colors(s, x, y), s, x, y, sample_depth, &
                                    ink, alpha, order)
                            end if
                        end do
                        cycle
                    end if
                    ! Test the output mode once per span for solid mesh and CAD colors.
                    if (allocated(self%radiance)) then
                        do x = first_x, last_x
                            sample_depth = min(d, depth_limit)
                            d = d + slope(1)
                            if (sample_depth < self%depth(s, x, y)) cycle
                            call store_radiance(self, s, x, y, sample_depth, fragment, alpha, order)
                        end do
                    else
                        do x = first_x, last_x
                            sample_depth = min(d, depth_limit)
                            d = d + slope(1)
                            if (sample_depth < self%depth(s, x, y)) cycle
                            call store_sample(self%depth(s, x, y), self%colors(s, x, y), s, x, y, sample_depth, &
                                fragment, alpha, order)
                        end do
                    end if
                end do
            end do
        end do
    end subroutine convex_fill

    logical function visible_quad(self, points, rows, pos, lower, upper, first, last) result(visible)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(3, 4)
        integer, intent(in), optional :: rows(2)
        real(dp), intent(inout) :: lower(2), upper(2)
        real(dp), intent(out) :: pos(3, 4)
        integer, intent(out) :: first(2), last(2)

        visible = .false.
        if (.not. all(ieee_is_finite(points))) return
        lower = lower - self%origin
        upper = upper - self%origin
        if (self%pixel_step /= 1) then
            lower = lower / self%pixel_step
            upper = upper / self%pixel_step
        end if
        call face_sample_span(self, lower, upper, first, last, rows)
        if (any(first > last)) return
        if (span_occluded(self, first, last, minval(points(3, :)), maxval(points(3, :)))) return
        visible = .true.
        call local_quad(self, points, pos)
    end function visible_quad

    pure subroutine local_quad(self, points, pos)
        class(face_raster), intent(in) :: self
        real(dp), intent(in) :: points(3, 4)
        real(dp), intent(out) :: pos(3, 4)
        pos(1, :) = points(1, :) - self%origin(1)
        pos(2, :) = points(2, :) - self%origin(2)
        pos(3, :) = points(3, :)
        if (self%pixel_step /= 1) pos(:2, :) = pos(:2, :) / self%pixel_step
    end subroutine local_quad

    subroutine draw_quad(self, points, opacity, rgb, rows, colors, texture, base, images, lighting, &
        field_data, limits, palette)
        real(dp), optional, intent(in) :: field_data(:), limits(2)
        integer, optional, intent(in) :: palette(:, :)
        type(render_context), optional, intent(in) :: lighting
        type(texture_binding), optional, intent(in) :: texture
        type(raster_texture), optional, intent(in) :: images(:)
        integer, optional, intent(in) :: base
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(3, 4), rgb(3)
        integer, intent(in) :: opacity
        integer, optional, intent(in) :: rows(2)
        real(dp), optional, intent(in) :: colors(3, 4)
        real(dp) :: pos(3, 4), lower(2), upper(2), bounds(4)
        integer :: first(2), last(2)
        integer(int32) :: overlay

        type(surface_response) :: surface

        if (opacity <= 0 .or. .not. self%is_ready()) return
        if (.not. all(ieee_is_finite(rgb))) return
        overlay = 0
        if (allocated(self%radiance)) overlay = selection_ink(lighting, min(opacity, 255))
        if (self%camera%distance > 0) then
            bounds = projected_bounds(self%camera, points)
            lower = bounds(:2)
            upper = bounds(3:)
            if (any(lower > upper)) return
        else
            lower = [minval(points(1, :)), minval(points(2, :))]
            upper = [maxval(points(1, :)), maxval(points(2, :))]
        end if
        if (.not. visible_quad(self, points, rows, pos, lower, upper, first, last)) return
        surface%shadows = .false.
        surface%detailed = .false.
        if (present(lighting) .and. present(colors)) then
            if (associated(lighting%detail)) call prepare_surface(lighting, surface, points)
        end if
        if (present(texture) .and. present(images) .and. present(base) .and. present(colors)) then
            call textured_fill(self, pos, lower, upper, first, last, min(opacity, 255), colors, texture, images, &
                points, base, overlay, lighting = lighting, surface = surface)
        else
            call fill_quad(self, pos, lower, upper, first, last, min(opacity, 255), rgb, overlay, colors, &
                lighting = lighting, surface = surface, images = images, &
                field_data = field_data, limits = limits, palette = palette)
        end if
    end subroutine draw_quad

    ! Keep texture setup and its array descriptor out of the ordinary CAD path.
    subroutine textured_fill(self, pos, lower, upper, first, last, alpha, colors, texture, images, points, base, &
        overlay, order, lighting, surface)
        type(render_context), optional, intent(in) :: lighting
        type(surface_response), optional, intent(in) :: surface
        integer(int32), intent(in) :: overlay
        type(raster_texture), intent(in) :: images(:)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: pos(3, 4), lower(2), upper(2), colors(3, 4), points(3, 4)
        integer, intent(in) :: first(2), last(2), alpha, base
        type(texture_binding), intent(in) :: texture
        type(raster_order), optional, intent(inout) :: order
        type(texture_quad) :: pattern
        integer :: level, id

        call texture%map_quad(images, points, base, self%pixel_step, pattern, level)
        select case (level)
        case (-1)
            call fill_quad(self, pos, lower, upper, first, last, alpha, colors(:, 1), overlay, colors, order, &
                lighting = lighting, surface = surface, images = images)
        case (0)
            call fill_quad(self, pos, lower, upper, first, last, alpha, colors(:, 1), overlay, colors, order, pattern, &
                images(texture%image)%pixels, lighting, surface, images = images)
        case default
            ! Pass allocatable components directly. An associate name can trigger
            ! a full texture copy per quad for contiguous dummy arguments.
            id = texture%image
            if (allocated(images(id)%mips(level)%data)) then
                call fill_quad(self, pos, lower, upper, first, last, alpha, colors(:, 1), overlay, colors, order, &
                    pattern, images(id)%mips(level)%pixels, lighting, surface, images(id)%mips(level)%data, images)
            else
                ! Fall back to the original numeric channels if the filter cache is full.
                call fill_quad(self, pos, lower, upper, first, last, alpha, colors(:, 1), overlay, colors, order, &
                    pattern, images(id)%mips(level)%pixels, lighting, surface, images(id)%pixels, images)
            end if
        end select
    end subroutine textured_fill

    pure subroutine hull_span(hull, ymin, ymax, lo, hi)
        ! A clipped, possibly folded quad is contained in the convex hull of
        ! its projected candidates. Every extreme in this row is a vertex or
        ! the intersection of a segment between two candidates with a row edge.
        real(dp), intent(in) :: hull(:, :), ymin, ymax
        real(dp), intent(out) :: lo, hi
        integer :: i, j
        real(dp) :: x, y, dy, other, t

        lo = huge(lo)
        hi = -huge(hi)
        do i = 1, size(hull, 2)
            y = hull(2, i)
            if (y >= ymin .and. y <= ymax) then
                lo = min(lo, hull(1, i))
                hi = max(hi, hull(1, i))
                cycle
            end if
            other = merge(ymin, ymax, y < ymin)
            do j = 1, size(hull, 2)
                if (y < ymin .and. hull(2, j) < ymin) cycle
                if (y > ymax .and. hull(2, j) > ymax) cycle
                dy = hull(2, j) - y
                t = (other - y) / dy
                x = (1 - t) * hull(1, i) + t * hull(1, j)
                lo = min(lo, x)
                hi = max(hi, x)
            end do
        end do
    end subroutine hull_span

    subroutine fill_quad(self, pos, lo_bounds, hi_bounds, first, last, alpha, rgb, overlay, colors, order, pattern, &
        texels, lighting, surface, data, images, field_data, limits, palette)
        real(dp), optional, intent(in) :: field_data(:), limits(2)
        integer, optional, intent(in) :: palette(:, :)
        real(dp) :: scalar
        type(raster_texture), optional, intent(in) :: images(:)
        integer(int32), optional, contiguous, intent(in) :: data(:, :)
        type(render_context), optional, intent(in) :: lighting
        type(surface_response), optional, intent(in) :: surface
        integer(int32), intent(in) :: overlay
        type(texture_quad), intent(in), optional :: pattern
        integer(int32), intent(in), optional, contiguous :: texels(:, :)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: pos(3, 4), rgb(3), lo_bounds(2), hi_bounds(2)
        integer, intent(in) :: alpha, first(2), last(2)
        real(dp), optional, intent(in) :: colors(3, 4)
        type(raster_order), optional, intent(inout) :: order
        type(projected_quad) :: map, linear_map
        real(dp) :: linear(3, 4)
        type(quad_shading) :: shading
        real(dp) :: uv(2), depth, xy(2), zmax, slope(2), jac(4), vdet, shade(3)
        real(dp) :: axis(2), diagonal(2), offsets(4), strip_min, strip_max, strip_pad, offset
        logical :: use_strip, perspective, crossing, planar
        real(dp) :: lower(2), upper(2), padding(2)
        real(dp) :: t(4), span(4), sy, lo, hi
        integer :: edges(4), ix, jx, k, scan_rows, count, n
        type(viewport_camera) :: local
        real(dp) :: hull(2, 6)
        integer :: x, y, s
        integer(int32) :: fragment
        logical :: hit, smooth, per_pixel, lit, detailed, recording, resolve, stored
        integer :: trigger, prev_x, prev_y
        real(dp) :: illumination(3), opacity, points(3, 4)
        integer :: coverage, status
        logical :: ready
        integer(int32) :: ink
        type(detail_frame) :: frame

        detailed = .false.
        per_pixel = .false.
        if (present(surface)) then
            detailed = surface%detailed
            per_pixel = surface%shadows .or. detailed
        end if
        if (per_pixel .and. present(lighting)) then
            if (associated(lighting%visibility)) then
                if (lighting%visibility%direct_count() > 0) then
                    if (.not. allocated(self%worker)) then
                        allocate(self%worker, stat = status)
                        if (status /= 0) then
                            self%unsupported_boundary = .true.
                            return
                        end if
                    end if
                    call lighting%visibility%reserve(self%worker%work, ready)
                    if (.not. ready) then
                        self%unsupported_boundary = .true.
                        return
                    end if
                end if
            end if
        end if
        recording = .false.
        resolve = .false.
        if (present(order)) then
            resolve = order%resolve
            recording = order%base > 0 .and. .not. resolve .and. .not. present(colors)
        end if
        coverage = alpha
        ink = overlay
        if (detailed) then
            points = pos
            points(:2, :) = pos(:2, :) * self%pixel_step + spread(self%origin, 2, 4)
            call prepare_detail(frame, points, lighting%camera, lighting%pixels_per_unit)
        end if

        zmax = maxval(pos(3, :))
        lower = lo_bounds
        upper = hi_bounds
        map = quad_map(pos)
        smooth = .false.
        if (present(colors)) then
            shading%base = rgb
            shading%u = colors(:, 2) - rgb
            shading%v = colors(:, 4) - rgb
            shading%uv = colors(:, 3) - colors(:, 4) - shading%u
            smooth = any(shading%u /= 0) .or. any(shading%v /= 0) .or. any(shading%uv /= 0)
            if (per_pixel .or. present(pattern) .or. allocated(self%radiance)) then
                smooth = .true.
            else if (smooth .and. maxval(upper - lower) >= 1.5_dp) then
                smooth = .not. uniform_display_color(colors)
            end if
        end if
        if (.not. smooth .and. .not. recording) fragment = fragment_color(rgb, alpha)
        perspective = self%camera%distance > 0
        crossing = .false.
        if (perspective) then
            crossing = .not. camera_visible(self%camera, zmax)
            call undo_divide(self%camera, pos, self%principal, linear)
            linear_map = quad_map(linear)
        else if (.not. recording .and. .not. per_pixel .and. map%det /= 0 .and. .not. present(field_data)) then
            slope = [map%u(3) * map%v(2) - map%v(3) * map%u(2), map%u(1) * map%v(3) - map%v(1) * map%u(3)] / map%det
            planar = abs(map%uv(3) - dot_product(slope, map%uv(:2))) <= 64 * epsilon(1.0_dp) * maxval(abs(pos(3, :)))
            if (planar .or. (last(1) - first(1) >= 3 .and. .not. present(pattern) .and. &
                .not. allocated(self%radiance))) then
                vdet = cross2(map%uv(:2), map%v(:2))
                jac = [map%det, map%det - map%a, map%det + vdet, map%det - map%a + vdet]
                if (all(jac >= 0) .or. all(jac <= 0)) then
                    ! Leave nearly collapsed warped projections to the general path.
                    if (planar .or. minval(abs(jac)) > sqrt(epsilon(1.0_dp)) * maxval(abs(jac))) then
                        if (smooth) then
                            call convex_fill(self, pos, first, last, slope, alpha, overlay, map, planar, shading, &
                                order, pattern, texels)
                        else
                            call convex_fill(self, pos, first, last, slope, alpha, fragment, map, planar, order = order)
                        end if
                        return
                    end if
                end if
            end if
        end if
        if (resolve) then
            ! A later grid may cover the first subsample but leave others
            ! visible. Reconstruct illumination at the original location.
            prev_x = 0
            prev_y = 0
            do while (order%head(order%index) > 0)
                call visible_sample(order, x, y, s)
                if (order%cells(s, x, y) /= order%base) exit
                order%head(order%index) = order%owner(s, x, y)
                if (x /= prev_x .or. y /= prev_y) then
                    trigger = order%trigger(s, x, y)
                    xy = real([x - 1, y - 1], dp) + self%offsets(:, trigger)
                    call sample_position()
                    call illuminate()
                    prev_x = x
                    prev_y = y
                end if
                shade = illumination
                ! Plain albedo varies across the pixel even when light is shared.
                if (present(pattern) .and. .not. detailed) then
                    xy = real([x - 1, y - 1], dp) + self%offsets(:, s)
                    call sample_position()
                    shade = pattern%color(texels, uv, shade, linear_light = allocated(self%radiance))
                end if
                if (allocated(self%radiance)) then
                    depth = self%depth(s, x, y)
                    call store_radiance(self, s, x, y, depth, ink, 255, linear = shade)
                else
                    self%colors(s, x, y) = fragment_color(shade, 255)
                end if
            end do
            return
        end if
        padding = self%sample_margin + 128 * epsilon(1.0_dp) * max(abs(lower), abs(upper))
        lower = lower - padding
        upper = upper + padding
        scan_rows = 0
        n = 0
        ! A near-plane crossing can span the whole screen while covering
        ! only a few samples. Bound the row, leaving hit and depth tests intact.
        if (last(1) - first(1) > 12 .and. crossing) then
            local = self%camera
            local%screen = self%principal
            call projected_hull(local, pos, hull, n)
        else if (last(1) - first(1) > 12) then
            vdet = cross2(map%uv(:2), map%v(:2))
            jac = [map%det, map%det - map%a, map%det + vdet, map%det - map%a + vdet]
            if (all(jac >= 0) .or. all(jac <= 0)) scan_rows = self%sample_rows
        end if
        use_strip = .not. crossing .and. all(last - first >= 2) .and. maxval(max(abs(lower), &
            abs(upper))) < sqrt(huge(1.0_dp)) / 8
        if (use_strip) then
            diagonal = pos(:2, 3) - pos(:2, 1)
            axis = pos(:2, 4) - pos(:2, 2)
            if (sum(abs(axis)) > sum(abs(diagonal))) diagonal = axis
            axis = [-diagonal(2), diagonal(1)]
            offsets = axis(1) * (pos(1, :) - pos(1, 1)) + axis(2) * (pos(2, :) - pos(2, 1))
            strip_pad = dot_product(abs(axis), padding)
            strip_min = minval(offsets) - strip_pad
            strip_max = maxval(offsets) + strip_pad
        end if
        do y = first(2), last(2)
            ix = first(1)
            jx = last(1)
            if (n > 0) then
                call hull_span(hull(:, :n), y - 1 - padding(2), y + padding(2), lo, hi)
                if (lo > hi .or. lo - padding(1) > jx .or. hi + padding(1) < ix - 1) cycle
                ix = max(ix, 1 + floor(max(0.0_dp, lo - padding(1))))
                jx = min(jx, 1 + ceiling(min(real(jx, dp), hi + padding(1))))
            else if (scan_rows > 0) then
                lo = huge(lo)
                hi = -huge(hi)
                do k = 1, scan_rows
                    sy = y - 1 + self%offsets(2, 1 + (k - 1) * self%samples_per_row)
                    call polygon_crossings(pos, sy, edges, span, t, count)
                    if (count < 2) cycle
                    lo = min(lo, span(1))
                    hi = max(hi, span(count))
                end do
                if (lo <= hi) then
                    ix = max(ix, 1 + floor(max(0.0_dp, min(real(jx, dp), lo - 1))))
                    jx = min(jx, 1 + ceiling(max(0.0_dp, min(real(jx, dp), hi))))
                end if
            end if
            do x = ix, jx
                lit = .false.
                trigger = 0
                do s = 1, self%samples
                    if (self%depth(s, x, y) > zmax) cycle
                    xy = real([x - 1, y - 1], dp) + self%offsets(:, s)
                    if (any(xy < lower) .or. any(xy > upper)) cycle
                    if (use_strip) then
                        offset = dot_product(axis, xy - pos(:2, 1))
                        if (offset < strip_min .or. offset > strip_max) cycle
                    end if
                    call sample_position()
                    if (.not. hit .or. depth < self%depth(s, x, y)) cycle
                    if (recording) then
                        if (trigger == 0) trigger = s
                        call store_sample(self%depth(s, x, y), self%colors(s, x, y), s, x, y, depth, 0_int32, 255, &
                            order, stored)
                        if (.not. stored) cycle
                        order%cells(s, x, y) = order%base
                        order%trigger(s, x, y) = int(trigger, int8)
                        cycle
                    end if
                    if (present(field_data)) then
                        associate(v => field_data)
                            scalar = (1 - uv(2)) * ((1 - uv(1)) * v(1) + uv(1) * v(2)) + &
                                uv(2) * ((1 - uv(1)) * v(4) + uv(1) * v(3))
                        end associate
                        fragment = packed_rgba(field_rgb(scalar, limits, palette), 255)
                        if (allocated(self%radiance)) self%radiance(:, s, x, y) = 0
                    else if (smooth) then
                        if (per_pixel) then
                            ! Evaluate the finish and visibility together once per pixel and quad.
                            ! Coverage, depth and geometric picking keep the original samples.
                            if (.not. lit) then
                                call illuminate()
                                if (detailed) then
                                    coverage = nint(alpha * opacity)
                                    if (overlay /= 0) ink = selection_ink(lighting, coverage)
                                end if
                                lit = .true.
                            end if
                            if (coverage == 0) cycle
                            shade = illumination
                        else
                            shade = interpolate_shading(shading, uv)
                        end if
                        if (present(pattern) .and. .not. detailed) then
                            shade = pattern%color(texels, uv, shade, linear_light = allocated(self%radiance))
                        end if
                        if (allocated(self%radiance)) then
                            call store_radiance(self, s, x, y, depth, ink, coverage, order, shade)
                            cycle
                        end if
                        fragment = fragment_color(shade, coverage)
                    else if (allocated(self%radiance)) then
                        call store_radiance(self, s, x, y, depth, fragment, alpha, order)
                        cycle
                    end if
                    call store_sample(self%depth(s, x, y), self%colors(s, x, y), s, x, y, depth, fragment, coverage, &
                        order)
                end do
            end do
        end do

    contains

        subroutine sample_position()
            if (perspective) then
                call perspective_sample(linear_map, self%camera, xy - self%principal, uv, depth, hit)
            else
                call quad_point(map, xy, uv, depth, hit, .true.)
            end if
        end subroutine sample_position

        subroutine illuminate()
            call shade_fragment(shading, uv, [self%origin + xy * self%pixel_step, depth], surface, lighting, frame, &
                pattern, texels, data, illumination, opacity, images, self%unsupported_boundary, self%blocker, &
                self%worker)
        end subroutine illuminate
    end subroutine fill_quad

    subroutine section_polygon(self, points, rgb)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(:, :), rgb(3)

        call draw_polygon(self, points, rgb)
    end subroutine section_polygon

    subroutine draw_polygon(self, points, rgb, rows, field_data, limits, palette)
        integer, optional, intent(in) :: rows(2)
        real(dp), optional, intent(in) :: field_data(:), limits(2)
        integer, optional, intent(in) :: palette(:, :)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(:, :), rgb(3)
        real(dp) :: values(2 * size(points, 2)), edge_values(2), scalar
        real(dp) :: pos(3, 2 * size(points, 2)), sx, key(2 * size(points, 2)), f(2 * size(points, 2)), z(2), d, t
        integer :: x, y, s, first(2), last(2), edges(2 * size(points, 2)), next(2), pair, count, nodes(2), n, k
        logical :: perspective
        integer(int32) :: fragment

        if (size(points, 1) /= 3 .or. size(points, 2) < 3 .or. .not. self%is_ready()) return
        if (.not. all(ieee_is_finite(points)) .or. .not. all(ieee_is_finite(rgb))) return
        if (size(points, 2) == 4) then
            call self%flat_quad(points, rgb, 255, rows)
            return
        end if
        perspective = self%camera%distance > 0
        if (perspective) then
            if (present(field_data)) then
                call clip_projected_polygon(self%camera, points, pos, n, field_data, values)
            else
                call clip_projected_polygon(self%camera, points, pos, n)
            end if
            if (n < 3) return
        else
            n = size(points, 2)
            pos(:, :n) = points
            if (present(field_data)) values(:n) = field_data
        end if
        pos(1, :n) = pos(1, :n) - self%origin(1)
        pos(2, :n) = pos(2, :n) - self%origin(2)
        if (self%pixel_step /= 1) pos(:2, :n) = pos(:2, :n) / self%pixel_step
        call face_sample_span(self, minval(pos(:2, :n), dim = 2), maxval(pos(:2, :n), dim = 2), first, last, rows)
        fragment = fragment_color(rgb, 255)
        do y = first(2), last(2)
            do s = 1, self%samples
                call polygon_crossings(pos(:, :n), y - 1 + self%offsets(2, s), edges, key, f, count)
                do pair = 1, count - 1, 2
                    if (key(pair) >= key(pair + 1)) cycle
                    nodes = edges(pair:pair + 1)
                    next = mod(nodes, n) + 1
                    if (perspective) then
                        do k = 1, 2
                            f(pair + k - 1) = projected_fraction(self%camera, pos(3, nodes(k)), pos(3, next(k)), &
                                f(pair + k - 1))
                        end do
                    end if
                    z = pos(3, nodes) + f(pair:pair + 1) * (pos(3, next) - pos(3, nodes))
                    if (present(field_data)) edge_values = (1 - f(pair:pair + 1)) * values(nodes) + f(pair:pair + 1) * values(next)
                    do x = first(1), last(1)
                        sx = x - 1 + self%offsets(1, s)
                        if (sx <= key(pair) .or. sx > key(pair + 1)) cycle
                        if (perspective) then
                            t = projected_fraction(self%camera, z(1), z(2), (sx - key(pair)) / (key(pair + 1) - &
                                key(pair)))
                            d = z(1) + t * (z(2) - z(1))
                        else
                            d = z(1) + (sx - key(pair)) * (z(2) - z(1)) / (key(pair + 1) - key(pair))
                        end if
                        if (d < self%depth(s, x, y)) cycle
                        if (present(field_data)) then
                            if (.not. perspective) t = (sx - key(pair)) / (key(pair + 1) - key(pair))
                            scalar = (1 - t) * edge_values(1) + t * edge_values(2)
                            fragment = packed_rgba(field_rgb(scalar, limits, palette), 255)
                        end if
                        self%depth(s, x, y) = d
                        self%colors(s, x, y) = fragment
                        if (allocated(self%radiance)) self%radiance(:, s, x, y) = 0
                    end do
                end do
            end do
        end do
    end subroutine draw_polygon

    subroutine face_sample_span(self, lower, upper, first, last, rows)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: lower(2), upper(2)
        integer, intent(out) :: first(2), last(2)
        integer, optional, intent(in) :: rows(2)
        real(dp) :: lo(2), hi(2)
        integer :: active(2)

        lo = lower - self%offsets(:, self%samples) - self%sample_margin
        hi = upper - self%offsets(:, 1) + self%sample_margin
        first = 1
        last = 0
        if (any(hi < 0) .or. any(lo > real(self%extent - 1, dp))) return
        first = ceiling(max(lo, 0.0_dp)) + 1
        last = floor(min(hi, real(self%extent - 1, dp))) + 1
        active = raster_rows(self, rows)
        first(2) = max(first(2), active(1))
        last(2) = min(last(2), active(2))
        if (.not. present(rows) .and. all(first <= last)) then
            self%first = min(self%first, first)
            self%last = max(self%last, last)
        end if
    end subroutine face_sample_span

    subroutine line(self, first, last, rgb, opacity, width, bias, rows)
        integer, optional, intent(in) :: rows(2)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: first(3), last(3), rgb(3), width
        integer, intent(in) :: opacity
        real(dp), intent(in), optional :: bias
        real(dp) :: depth_offset
        integer :: alpha

        alpha = min(opacity, 255)
        if (.not. self%is_ready() .or. alpha <= 0 .or. width <= 0.0_dp) return
        if (.not. ieee_is_finite(width) .or. .not. all(ieee_is_finite(rgb))) return
        depth_offset = 0.0_dp
        if (present(bias)) depth_offset = bias
        if (.not. ieee_is_finite(depth_offset)) return
        call raster_line(self, first, last, alpha, fragment_color(rgb, alpha), stroke_radius(self, width), &
            depth_offset, alpha == 255 .and. .not. present(bias), rows)
    end subroutine line

    subroutine polyline(self, points, rgb, opacity, width, bias, rows)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: points(:, :), rgb(3), width, bias
        integer, intent(in) :: opacity
        integer, optional, intent(in) :: rows(2)
        integer(int32) :: fragment
        integer :: alpha, node, active(2)
        real(dp) :: radius, ymin, ymax, xmin, xmax

        alpha = min(opacity, 255)
        if (.not. self%is_ready() .or. alpha <= 0 .or. width <= 0.0_dp .or. size(points, 2) == 0) return
        if (.not. ieee_is_finite(width) .or. .not. ieee_is_finite(bias) .or. .not. all(ieee_is_finite(rgb))) return
        fragment = fragment_color(rgb, alpha)
        radius = stroke_radius(self, width)
        if (size(points, 2) == 1) call raster_line(self, points(:, 1), points(:, 1), alpha, fragment, radius, bias, &
            .false., rows)
        active = raster_rows(self, rows)
        ymin = self%origin(2) + (active(1) - 1 - radius - 1.0_dp) * self%pixel_step
        ymax = self%origin(2) + (active(2) + radius + 1.0_dp) * self%pixel_step
        xmin = self%origin(1) - (radius + 1) * self%pixel_step
        xmax = self%origin(1) + (self%extent(1) + radius + 1) * self%pixel_step
        do node = 1, size(points, 2) - 1
            if (max(points(2, node), points(2, node + 1)) < ymin .or. min(points(2, node), points(2, &
                node + 1)) > ymax .or. max(points(1, node), points(1, node + 1)) < xmin .or. min(points(1, node), &
                points(1, node + 1)) > xmax) then
                if (self%camera%distance <= 0) cycle
                if (camera_visible(self%camera, max(points(3, node), points(3, node + 1)))) cycle
            end if
            call raster_line(self, points(:, node), points(:, node + 1), alpha, fragment, radius, bias, .false., rows)
        end do
    end subroutine polyline

    ! The same node ordering and topology are shared by all bands of one frame.
    ! Store three scalars for a consecutive run rather than duplicating edges.
    pure subroutine prepare_edges(self, part, points, edges, strides, targets)
        class(face_raster), intent(inout) :: self
        integer, intent(in) :: part
        real(dp), contiguous, intent(in) :: points(:, :)
        integer(int8), contiguous, intent(in) :: edges(:, :)
        integer, intent(in) :: strides(:)
        integer, optional, contiguous, intent(in) :: targets(:, :)
        integer :: nodes, status, first, block, axis, node, last
        real(dp) :: ymin, ymax, zmax

        if (.not. allocated(self%edges)) return
        if (part < 1 .or. part > size(self%edges)) return
        if (allocated(self%edges(part)%bounds)) deallocate(self%edges(part)%bounds)
        self%edges(part)%nodes = 0
        nodes = size(points, 2)
        if (nodes < edge_block .or. size(points, 1) /= 3 .or. any(shape(edges) /= [size(strides), nodes])) return
        if (present(targets)) then
            if (any(shape(targets) /= shape(edges))) return
        end if
        allocate(self%edges(part)%bounds(3, 1 + (nodes - 1) / edge_block), stat = status)
        if (status /= 0) return
        self%edges(part)%nodes = nodes
        do block = 1, size(self%edges(part)%bounds, 2)
            first = 1 + (block - 1) * edge_block
            ymin = huge(ymin)
            ymax = -huge(ymax)
            zmax = -huge(zmax)
            do node = first, min(nodes, first + edge_block - 1)
                do axis = 1, size(strides)
                    if (edges(axis, node) == 0) cycle
                    if (present(targets)) then
                        last = targets(axis, node)
                    else
                        last = node + strides(axis)
                    end if
                    if (last < 1 .or. last > nodes) cycle
                    ymin = min(ymin, points(2, node), points(2, last))
                    ymax = max(ymax, points(2, node), points(2, last))
                    zmax = max(zmax, points(3, node), points(3, last))
                end do
            end do
            self%edges(part)%bounds(:, block) = [ymin, ymax, zmax]
        end do
    end subroutine prepare_edges

    subroutine grid_edges(self, points, edges, strides, rgb, opacities, width, bias, rows, targets, workspace, part)
        type(face_raster), optional, intent(in) :: workspace
        integer, optional, intent(in) :: part
        integer, optional, contiguous, intent(in) :: targets(:, :)
        integer, optional, intent(in) :: rows(2)
        class(face_raster), intent(inout) :: self
        real(dp), contiguous, intent(in) :: points(:, :)
        real(dp), intent(in) :: rgb(3), width, bias
        integer(int8), contiguous, intent(in) :: edges(:, :)
        integer, intent(in) :: strides(:), opacities(:)
        integer(int32) :: fragments(size(opacities))
        real(dp) :: radius, ymin, ymax
        integer :: i, node, axis, weight, last, active(2), first, block
        logical :: indexed

        if (.not. self%is_ready() .or. width <= 0.0_dp) return
        if (.not. ieee_is_finite(width) .or. .not. ieee_is_finite(bias) .or. .not. all(ieee_is_finite(rgb))) return
        radius = stroke_radius(self, width)
        do i = 1, size(opacities)
            fragments(i) = fragment_color(rgb, opacities(i))
        end do
        ! Packed exterior nodes preserve order but have variable strides.
        if (present(targets)) then
            if (any(shape(targets) /= shape(edges))) return
        end if
        active = raster_rows(self, rows)
        ymin = self%origin(2) + (active(1) - 2 - radius) * self%pixel_step
        ymax = self%origin(2) + (active(2) + 1 + radius) * self%pixel_step
        indexed = .false.
        if (present(workspace) .and. present(part)) then
            if (allocated(workspace%edges)) then
                if (part >= 1 .and. part <= size(workspace%edges)) then
                    indexed = workspace%edges(part)%nodes == size(points, 2)
                end if
            end if
        end if
        block = 0
        do first = 1, size(points, 2), edge_block
            block = block + 1
            if (indexed) then
                ! A clipped segment may project beyond both original endpoints.
                if (camera_visible(self%camera, workspace%edges(part)%bounds(3, block))) then
                    if (workspace%edges(part)%bounds(2, block) < ymin .or. &
                        workspace%edges(part)%bounds(1, block) > ymax) cycle
                end if
            end if
            do node = first, min(size(points, 2), first + edge_block - 1)
                do axis = 1, size(strides)
                    weight = int(edges(axis, node))
                    if (weight == 0) cycle
                    if (present(targets)) then
                        last = targets(axis, node)
                        if (last < 1 .or. last > size(points, 2)) cycle
                    else
                        last = node + strides(axis)
                    end if
                    if (self%camera%distance <= 0) then
                        if (max(points(2, node), points(2, last)) < ymin .or. min(points(2, node), points(2, &
                            last)) > ymax) cycle
                    end if
                    call raster_line(self, points(:, node), points(:, last), opacities(weight), fragments(weight), &
                        radius, bias, .false., rows)
                end do
            end do
        end do
    end subroutine grid_edges

    pure real(dp) function stroke_radius(self, width) result(radius)
        class(face_raster), intent(in) :: self
        real(dp), intent(in) :: width

        radius = 0.5_dp * width
        if (self%pixel_step > 1) radius = max(0.5_dp, radius / self%pixel_step)
    end function stroke_radius

    subroutine raster_line(self, first, last, alpha, fragment, radius, depth_offset, store_depth, rows, field_data, limits, palette)
        real(dp), optional, intent(in) :: field_data(:), limits(2)
        integer, optional, intent(in) :: palette(:, :)
        real(dp) :: fractions(2), scalar, values(2)
        integer, optional, intent(in) :: rows(2)
        class(face_raster), intent(inout) :: self
        real(dp), intent(in) :: first(3), last(3), radius, depth_offset
        integer, intent(in) :: alpha
        integer(int32), intent(in) :: fragment
        logical, intent(in) :: store_depth
        real(dp) :: start(2), finish(2), delta(2), v(2), length_squared, pixel_fraction, depth
        real(dp) :: max_depth
        real(dp) :: t_start, t_end, low_t, high_t, lower_x, upper_x, first_sample, last_sample, margin(2), &
            radius_squared
        integer :: x, y, sample, lo, hi, row_lo, row_hi, active(2)
        logical :: narrow, visible, perspective
        real(dp) :: a(3), b(3)

        if (.not. all(ieee_is_finite(first)) .or. .not. all(ieee_is_finite(last))) return
        a = first
        b = last
        perspective = self%camera%distance > 0
        fractions = [0, 1]
        if (perspective) then
            call clip_projected_segment(self%camera, a, b, visible, fractions)
            if (.not. visible) return
        end if
        if (present(field_data)) values = (1 - fractions) * field_data(1) + fractions * field_data(size(field_data))
        start = a(:2) - real(self%origin, dp)
        finish = b(:2) - real(self%origin, dp)
        if (self%pixel_step > 1) then
            start = start / self%pixel_step
            finish = finish / self%pixel_step
        end if
        delta = finish - start
        length_squared = sum(delta**2)
        if (.not. ieee_is_finite(length_squared)) return
        radius_squared = radius**2
        first_sample = self%offsets(1, 1)
        last_sample = self%offsets(1, self%samples)
        ! Cull against the actual sample centers even when one raster pixel
        ! covers several screen pixels. Keep the final distance test unchanged.
        margin = (abs(start) + abs(finish) + radius + 1.0_dp) * (16.0_dp * epsilon(1.0_dp))
        call line_sample_span(min(start(2), finish(2)) - radius, max(start(2), finish(2)) + radius, first_sample, &
            last_sample, self%extent(2), margin(2), lo, hi)

        active = raster_rows(self, rows)
        lo = max(lo, active(1))
        hi = min(hi, active(2))
        if (lo > hi) return
        max_depth = max(a(3), b(3)) + depth_offset
        max_depth = max_depth + 8 * epsilon(1.0_dp) * max(1.0_dp, abs(a(3)), abs(b(3)), abs(depth_offset))
        ! A steep stroke can use the same narrow column range on every row.
        ! Sample distance and depth still use the original segment.
        narrow = abs(delta(1)) <= 2.0_dp
        row_lo = 1
        row_hi = self%extent(1)
        if (narrow) then
            call line_sample_span(min(start(1), finish(1)) - radius, max(start(1), finish(1)) + radius, first_sample, &
                last_sample, self%extent(1), margin(1), row_lo, row_hi)
        end if
        do y = lo, hi
            if (.not. narrow) then
                low_t = 0.0_dp
                high_t = 1.0_dp
                if (abs(delta(2)) > tiny(1.0_dp)) then
                    t_start = (real(y - 1, dp) + first_sample - radius - margin(2) - start(2)) / delta(2)
                    t_end = (real(y - 1, dp) + last_sample + radius + margin(2) - start(2)) / delta(2)
                    low_t = max(0.0_dp, min(t_start, t_end))
                    high_t = min(1.0_dp, max(t_start, t_end))
                    if (low_t > high_t) cycle
                end if
                lower_x = start(1) + min(low_t * delta(1), high_t * delta(1)) - radius
                upper_x = start(1) + max(low_t * delta(1), high_t * delta(1)) + radius
                call line_sample_span(lower_x, upper_x, first_sample, last_sample, self%extent(1), margin(1), row_lo, &
                    row_hi)
            end if
            if (row_lo > row_hi) cycle
            if (.not. present(rows)) then
                self%first = min(self%first, [row_lo, y])
                self%last = max(self%last, [row_hi, y])
            end if
            do x = row_lo, row_hi
                do sample = 1, self%samples
                    if (self%depth(sample, x, y) > max_depth) cycle
                    v = [real(x - 1, dp), real(y - 1, dp)] + self%offsets(:, sample) - start
                    pixel_fraction = 0.0_dp
                    if (length_squared > tiny(1.0_dp)) pixel_fraction = max(0.0_dp, min(1.0_dp, dot_product(v, &
                        delta) / length_squared))
                    if (sum((v - pixel_fraction * delta)**2) > radius_squared) cycle
                    if (perspective) pixel_fraction = projected_fraction(self%camera, a(3), b(3), pixel_fraction)
                    depth = (1.0_dp - pixel_fraction) * a(3) + pixel_fraction * b(3) + depth_offset
                    if (depth < self%depth(sample, x, y)) cycle
                    if (present(field_data)) then
                        scalar = (1 - pixel_fraction) * values(1) + pixel_fraction * values(2)
                        self%colors(sample, x, y) = packed_rgba(field_rgb(scalar, limits, palette), 255)
                    else if (alpha == 255) then
                        self%colors(sample, x, y) = fragment
                    else
                        self%colors(sample, x, y) = blend_sample(fragment, self%colors(sample, x, y), alpha)
                    end if
                    if (allocated(self%radiance)) self%radiance(:, sample, x, y) = self%radiance(:, sample, x, &
                        y) * (real(255 - alpha, real32) / 255)
                    if (store_depth) self%depth(sample, x, y) = depth
                end do
            end do
        end do
    end subroutine raster_line

    pure subroutine line_sample_span(lower, upper, first_sample, last_sample, extent, margin, first, last)
        real(dp), intent(in) :: lower, upper, first_sample, last_sample, margin
        integer, intent(in) :: extent
        integer, intent(out) :: first, last
        real(dp) :: lo, hi

        first = 1
        last = 0
        lo = lower - last_sample - margin
        hi = upper - first_sample + margin
        if (hi < 0.0_dp .or. lo > real(extent - 1, dp)) return
        first = ceiling(max(lo, 0.0_dp)) + 1
        last = floor(min(hi, real(extent - 1, dp))) + 1
    end subroutine line_sample_span

    pure integer(int32) function packed_rgba(rgb, alpha) result(color)
        integer, intent(in) :: rgb(3), alpha

        color = ior(shiftl(int(alpha, int32), 24), ior(shiftl(int(rgb(1), int32), 16), ior(shiftl(int(rgb(2), int32), &
            8), int(rgb(3), int32))))
    end function packed_rgba

    pure logical function uniform_display_color(colors) result(uniform)
        real(dp), intent(in) :: colors(3, 4)
        real(dp) :: lo, hi, channel, margin
        integer :: i

        uniform = .false.
        do i = 1, 3
            lo = minval(colors(i, :))
            hi = maxval(colors(i, :))
            if (lo < 0.0_dp .or. hi > 255.0_dp) return
            channel = anint(lo)
            margin = 32 * epsilon(1.0_dp) * max(1.0_dp, hi)
            if (lo <= channel - 0.5_dp + margin .or. hi >= channel + 0.5_dp - margin) return
        end do
        uniform = .true.
    end function uniform_display_color

    pure integer(int32) function fragment_color(rgb, alpha) result(color)
        real(dp), intent(in) :: rgb(3)
        integer, intent(in) :: alpha
        integer :: channels(3)
        real(dp) :: scaled(3)

        scaled = max(0.0_dp, min(255.0_dp, rgb))
        channels = shiftr(int(2 * scaled) + 1, 1)
        if (alpha < 255) channels = (channels * alpha + 127) / 255
        color = packed_rgba(channels, alpha)
    end function fragment_color

    pure integer(int32) function blend_sample(front, back, alpha) result(color)
        integer(int32), value :: front, back
        integer, value :: alpha
        integer :: channels(3), a

        channels = [ibits(front, 16, 8), ibits(front, 8, 8), ibits(front, 0, 8)] + ([ibits(back, 16, 8), ibits(back, &
            8, 8), ibits(back, 0, 8)] * (255 - alpha) + 127) / 255
        a = ibits(front, 24, 8) + (ibits(back, 24, 8) * (255 - alpha) + 127) / 255
        color = packed_rgba(channels, a)
    end function blend_sample

    pure subroutine image_bounds(self, origin, extent, step)
        class(face_raster), intent(in) :: self
        integer, intent(out) :: origin(2), extent(2), step

        step = self%pixel_step
        extent = max(0, self%last - self%first + 1)
        origin = self%origin + (self%first - 1) * step
    end subroutine image_bounds

    pure integer(int32) function output_pixel(pixel, output) result(packed)
        type(radiance_pixel), intent(in) :: pixel
        type(display_transform), intent(in) :: output
        integer(int32) :: ink
        real(dp) :: weight, rgb(3)
        integer :: alpha, channels(3)

        ink = pixel%overlay
        packed = ink
        weight = pixel%rgba(4)
        if (weight <= 0) return
        rgb = real(pixel%rgba(:3), dp) * (output%gain / weight)
        rgb = encode_display(rgb, output%compression, output%transfer)
        alpha = min(255, nint(weight * 255) + ibits(ink, 24, 8))
        channels = nint(weight * rgb) + [ibits(ink, 16, 8), ibits(ink, 8, 8), ibits(ink, 0, 8)]
        packed = packed_rgba(min(alpha, channels), alpha)
    end function output_pixel

    pure subroutine display_rgb_row(linear, light, pixels)
        !! Opaque scene-linear output uses the same display transform as HDR.
        real(real32), intent(in) :: linear(:, :)
        class(display_key), intent(in) :: light
        integer(int32), intent(out) :: pixels(:)
        type(display_transform) :: output
        integer :: i

        output = display_parameters(light)
        do i = 1, size(pixels)
            pixels(i) = packed_rgba(nint(encode_display(apply_gain(real(linear(:, i), dp), output), &
                output%compression, output%transfer)), 255)
        end do
    end subroutine display_rgb_row

    pure subroutine display_row(linear, light, pixels)
        !! Re-display a resolved row without sampling, lighting or depth tests.
        type(radiance_pixel), intent(in) :: linear(:)
        class(display_key), intent(in) :: light
        integer(int32), intent(out) :: pixels(:)
        type(display_transform) :: output
        integer :: i

        if (size(pixels) /= size(linear)) then
            pixels = 0
            return
        end if
        output = display_parameters(light)
        do i = 1, size(linear)
            pixels(i) = output_pixel(linear(i), output)
        end do
    end subroutine display_row

    pure subroutine sample_sums(samples, alpha, rgb)
        integer(int32), intent(in) :: samples(:)
        integer, intent(out) :: alpha, rgb(3)
        integer(int32), parameter :: mask = int(z"00ff00ff", int32)
        integer(int32) :: rb, ag
        integer :: i

        ! Each 16-bit lane sums at most 64 * 255 = 16320. No carry
        ! between channels and the packed sum fits signed int32.

        rb = 0
        ag = 0
        do i = 1, size(samples)
            rb = rb + iand(samples(i), mask)
            ag = ag + iand(shiftr(samples(i), 8), mask)
        end do
        alpha = shiftr(ag, 16)
        rgb = [shiftr(rb, 16), iand(ag, 65535_int32), iand(rb, 65535_int32)]
    end subroutine sample_sums

    pure subroutine resolve_linear(self, y, pixels, linear)
        class(face_raster), intent(in) :: self
        integer, intent(in) :: y
        integer(int32), intent(out) :: pixels(:)
        type(radiance_pixel), optional, intent(out) :: linear(:)
        type(radiance_pixel) :: pixel
        integer :: x, i, s, n, alpha, rgb(3)
        real(dp) :: total(4)

        n = self%samples
        do i = 1, size(pixels)
            x = self%first(1) + i - 1
            total = 0
            do s = 1, n
                total = total + self%radiance(:, s, x, y)
            end do
            pixel%rgba = real(total / n, real32)
            associate (ink => self%colors(:, x, y))
                pixel%overlay = ink(1)
                if (any(ink /= ink(1))) then
                    call sample_sums(ink, alpha, rgb)
                    pixel%overlay = packed_rgba((rgb + n / 2) / n, (alpha + n / 2) / n)
                end if
            end associate
            if (present(linear)) linear(i) = pixel
            pixels(i) = output_pixel(pixel, self%display)
        end do
    end subroutine resolve_linear

    pure subroutine resolve_row(self, row, pixels, linear)
        type(radiance_pixel), optional, intent(out) :: linear(:)
        class(face_raster), intent(in) :: self
        integer, intent(in) :: row
        integer(int32), intent(out) :: pixels(:)
        integer(int32) :: pixel, a, b
        integer :: y, x, i, alpha, rgb(3), width

        width = self%last(1) - self%first(1) + 1
        y = self%first(2) + row - 1
        if (.not. allocated(self%colors) .or. width /= size(pixels) .or. row < 1 .or. y > self%last(2)) then
            pixels = 0
            return
        end if
        if (allocated(self%radiance)) then
            if (present(linear)) then
                if (size(linear) /= width) then
                    pixels = 0
                    return
                end if
            end if
            call resolve_linear(self, y, pixels, linear)
            return
        end if
        if (self%samples == 1) then
            pixels = self%colors(1, self%first(1):self%last(1), y)
            return
        end if
        do i = 1, width
            x = self%first(1) + i - 1
            associate (samples => self%colors(:, x, y))
                pixel = samples(1)
                if (self%samples == 2) then
                    a = pixel
                    b = samples(2)
                    ! Opaque pairs need no unpremultiplication. Round each
                    ! channel up on a half, without carries between bytes.
                    if (ibits(iand(a, b), 24, 8) == 255) then
                        pixels(i) = ior(a, b) - shiftr(iand(ieor(a, b), int(z"00FEFEFE", int32)), 1)
                        cycle
                    end if
                end if
                if (all(samples == pixel)) then
                    pixels(i) = pixel
                else
                    call sample_sums(samples, alpha, rgb)
                    rgb = (255 * rgb + alpha / 2) / alpha
                    alpha = (alpha + self%samples / 2) / self%samples
                    pixels(i) = packed_rgba((rgb * alpha + 127) / 255, alpha)
                end if
            end associate
        end do
    end subroutine resolve_row

    real(dp) function depth_at(self, x, y) result(depth)
        class(face_raster), intent(in) :: self
        real(dp), intent(in) :: x, y
        real(dp) :: local(2)
        integer :: pixel(2)

        depth = empty_depth
        if (.not. self%is_ready()) return
        local = ([x, y] - real(self%origin, dp)) / self%pixel_step
        if (.not. all(ieee_is_finite(local))) return
        if (any(local < 0.0_dp) .or. any(local >= real(self%extent, dp))) return
        pixel = floor(local) + 1
        if (pixel(2) < lbound(self%depth, 3) .or. pixel(2) > ubound(self%depth, 3)) return
        depth = maxval(self%depth(:, pixel(1), pixel(2)))
    end function depth_at
end module forcad_render_raster
