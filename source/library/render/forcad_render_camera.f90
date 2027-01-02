!> World-to-screen projection for native faces, display grids and pointer rays.
!! Screen Y points down. Depth is in model units and increases toward the eye.
module forcad_render_camera

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use forcad_core, only: rk, transform
    use forcad_render_diagnostics, only: debug, render_error
    use forcad_render_kinds, only: dp, pi

    implicit none(type, external)
    private

    ! Scalar projection kernels shared by rasterization and ray tracing.

    public :: project_vertex, view_position, unproject_vertex, camera_ray, output_ray
    public :: projection_weight, camera_visible, projected_fraction, projected_bounds
    public :: projected_hull, clip_projected_segment, clip_projected_polygon

    type, public :: viewport_camera
        real(dp) :: center(3) = 0, screen(2) = 0, radius = 1, scale = 1
        real(dp) :: basis(3, 3) = reshape(real([1, 0, 0, 0, -1, 0, 0, 0, 1], dp), [3, 3])
        real(dp) :: distance = 0 !! Zero selects parallel rays.
        real(dp) :: near = 0 !! Distance of the clipping plane from the eye.
    contains

        ! Lens, pose and navigation
        procedure, nopass :: pose
        procedure, nopass :: field_of_view
        procedure, nopass :: focal_length
        procedure :: look_at
        procedure :: orthographic
        procedure, non_overridable :: perspective
        procedure :: orbit_about
        procedure :: pan
        procedure :: zoom
        procedure :: fit

        ! Projection and clipping
        procedure, non_overridable :: project => project_vertex
        procedure, non_overridable :: project_points
        procedure, non_overridable :: project_view
        procedure, non_overridable :: view_position
        procedure, non_overridable :: unproject => unproject_vertex
        procedure, non_overridable :: projected_axes
        procedure, non_overridable :: projected_bounds
        procedure, non_overridable :: projected_fraction
        procedure, non_overridable :: projection_weight
        procedure, non_overridable :: is_visible => camera_visible
        procedure, non_overridable :: clip_polygon => clip_projected_polygon
        procedure, non_overridable :: clip_segment => clip_projected_segment

        ! Picking and rendering
        procedure, non_overridable :: drag_in_frame
        procedure, non_overridable :: ray => camera_ray
        procedure, non_overridable :: output_ray
    end type viewport_camera

    type(viewport_camera), parameter, public :: default_camera = viewport_camera()

contains

    !> Set an eye, target and up vector. Retain the lens and principal point.
    pure subroutine look_at(self, eye, target, up, ok, diagnostic)
        class(viewport_camera), intent(inout) :: self
        real(dp), intent(in) :: eye(3), target(3), up(3)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        real(dp) :: basis(3, 3), distance, scale

        call pose(eye, target, up, basis, distance, ok, diagnostic)
        if (.not. ok) return
        if (self%distance > 0) then
            scale = self%scale * (self%distance / distance)
            ok = distance > self%near .and. ieee_is_finite(scale) .and. scale > 0
            if (.not. ok) then
                call render_error(diagnostic, 2401, "look_at", "Target is outside the lens range.", &
                    "Increase the eye distance or reduce the near plane.")
                return
            end if
            self%scale = scale
            self%distance = distance
        end if
        self%center = target
        self%basis = basis
    end subroutine look_at

    pure subroutine orthographic(self)
        class(viewport_camera), intent(inout) :: self
        self%distance = 0
        self%near = 0
    end subroutine orthographic

    !> Rotate about a world axis through the target. Angles are in radians.
    pure subroutine orbit_about(self, axis, angle, ok)
        class(viewport_camera), intent(inout) :: self
        real(dp), intent(in) :: axis(3), angle
        logical, intent(out) :: ok
        type(transform) :: placement

        call placement%set_axis_rotation(real(axis, rk), real(angle, rk), ok)
        if (ok) self%basis = matmul(self%basis, transpose(real(placement%linear, dp)))
    end subroutine orbit_about

    pure subroutine pan(self, pixels, ok)
        class(viewport_camera), intent(inout) :: self
        real(dp), intent(in) :: pixels(2)
        logical, intent(out) :: ok
        ok = all(ieee_is_finite(self%screen + pixels))
        if (ok) self%screen = self%screen + pixels
    end subroutine pan

    !> Magnify about a fixed pixel or the current principal point.
    pure subroutine zoom(self, factor, ok, anchor)
        class(viewport_camera), intent(inout) :: self
        real(dp), intent(in) :: factor
        logical, intent(out) :: ok
        real(dp), optional, intent(in) :: anchor(2)
        real(dp) :: screen(2), scale

        screen = self%screen
        if (present(anchor)) screen = anchor + factor * (screen - anchor)
        scale = self%scale * factor
        ok = all(ieee_is_finite([screen, scale])) .and. scale > 0
        if (.not. ok) return
        self%scale = scale
        self%screen = screen
    end subroutine zoom

    !> Fit a world box inside a pixel rectangle. Preserve orientation, lens
    !! type and clipping distance. Reject bounds crossing the near plane.
    pure subroutine fit(self, lower, upper, window, ok)
        class(viewport_camera), intent(inout) :: self
        real(dp), intent(in) :: lower(3), upper(3), window(4)
        logical, intent(out) :: ok
        real(dp) :: half(3), view(3), extent(2), size_px(2), scale
        integer :: i

        ok = .false.
        if (.not. all(ieee_is_finite([lower, upper, window]))) return
        if (any(upper < lower) .or. any(window(3:) <= window(:2))) return
        half = 0.5_dp * upper - 0.5_dp * lower
        size_px = 0.5_dp * window(3:) - 0.5_dp * window(:2)
        extent = 0
        do i = 0, 7
            view = matmul(self%basis, merge(half, -half, btest(i, [0, 1, 2])))
            if (.not. self%is_visible(view(3))) return
            extent = max(extent, abs(view(:2)) / self%projection_weight(view(3)))
        end do
        scale = maxval(extent / size_px)
        if (.not. ieee_is_finite(scale) .or. scale < tiny(scale)) return
        self%scale = 1 / scale
        self%center = lower + half
        self%screen = window(:2) + size_px
        self%radius = norm2(half)
        ok = .true.
    end subroutine fit

    pure real(dp) function field_of_view(sensor, focal) result(angle)
        !! Horizontal angle in radians. Zero indicates an invalid lens.
        real(dp), intent(in) :: sensor, focal
        angle = 0
        if (.not. all(ieee_is_finite([sensor, focal]))) return
        if (min(sensor, focal) <= 0) return
        angle = 2 * atan2(sensor * 0.5_dp, focal)
    end function field_of_view

    pure real(dp) function focal_length(sensor, angle) result(focal)
        real(dp), intent(in) :: sensor, angle
        real(dp) :: slope

        focal = 0
        if (.not. all(ieee_is_finite([sensor, angle]))) return
        if (sensor <= 0 .or. angle <= 0 .or. angle >= pi) return
        slope = tan(angle / 2)
        if (slope <= max(tiny(slope), 0.5_dp * sensor / huge(sensor))) return
        focal = (0.5_dp * sensor) / slope
    end function focal_length

    pure subroutine pose(eye, target, up, basis, distance, valid, diagnostic)
        !! Construct an orthonormal right, down, backward basis. Only the
        !! direction of up matters, so oblique up vectors are accepted.
        real(dp), intent(in) :: eye(3), target(3), up(3)
        type(debug), optional, intent(out) :: diagnostic
        real(dp), intent(out) :: basis(3, 3), distance
        logical, intent(out) :: valid
        real(dp) :: z(3), x(3), v(3), length

        valid = .false.
        validate: block
            if (.not. all(ieee_is_finite([eye, target, up]))) exit validate
            if (any(abs(eye) > huge(1.0_dp) - abs(target) .and. (eye < 0 .neqv. target < 0))) exit validate
            z = eye - target
            distance = norm2(z)
            length = maxval(abs(up))
            if (distance <= tiny(distance) .or. .not. ieee_is_finite(distance) .or. length == 0) exit validate
            z = z / distance
            v = up / length
            x = [v(2) * z(3) - v(3) * z(2), v(3) * z(1) - v(1) * z(3), v(1) * z(2) - v(2) * z(1)]
            length = norm2(x)
            if (length <= 64 * epsilon(length)) exit validate
            x = x / length
            basis(1, :) = x
            basis(2, :) = [x(2) * z(3) - x(3) * z(2), x(3) * z(1) - x(1) * z(3), x(1) * z(2) - x(2) * z(1)]
            basis(3, :) = z
            valid = .true.
        end block validate
        if (.not. valid) then
            call render_error(diagnostic, 2401, "camera_pose", "Invalid camera pose.", &
                "Separate eye and target and choose an independent up vector.")
        end if
    end subroutine pose

    pure subroutine perspective(self, distance, width, sensor, focal, valid, near, diagnostic)
        !! Keep the existing target, basis and principal point. Width is the
        !! active sensor width in pixels, including any digital magnification.
        class(viewport_camera), intent(inout) :: self
        type(debug), optional, intent(out) :: diagnostic
        real(dp), intent(in) :: distance, width, sensor, focal
        logical, intent(out) :: valid
        real(dp), intent(in), optional :: near
        real(dp) :: plane, scale

        valid = .false.
        validate: block
            if (.not. all(ieee_is_finite([distance, width, sensor, focal]))) exit validate
            if (min(distance, width, sensor, focal) <= 0) exit validate
            plane = distance * 1.0e-4_dp
            if (present(near)) plane = near
            if (.not. ieee_is_finite(plane)) exit validate
            if (plane < tiny(plane) .or. plane >= distance .or. distance - plane == distance) exit validate
            scale = width * (focal / sensor) / distance
            if (.not. ieee_is_finite(scale) .or. scale <= 0) exit validate
            self%scale = scale
            self%distance = distance
            self%near = plane
            valid = .true.
        end block validate
        if (.not. valid) then
            call render_error(diagnostic, 2400, "configure_perspective", &
                "Invalid perspective lens or clipping plane.", &
                "Use positive lengths and a near plane before the target.")
        end if
    end subroutine perspective

    pure real(dp) function projection_weight(self, z) result(w)
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: z
        w = 1
        if (self%distance > 0) w = max(self%near, self%distance - z) / self%distance
    end function projection_weight

    pure logical function camera_visible(self, z) result(visible)
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: z
        visible = self%distance == 0 .or. z <= self%distance - self%near
    end function camera_visible

    pure function project_view(self, view) result(point)
        !! Keep the unclipped depth and use a reversible extension outside
        !! the frustum, so edges can be clipped before coverage and picking.
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: view(3)
        real(dp) :: point(3)

        point(3) = view(3)
        point(:2) = self%screen + self%scale * view(:2) / projection_weight(self, view(3))
    end function project_view

    pure function view_position(self, point) result(view)
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: point(3)
        real(dp) :: view(3)

        view(3) = point(3)
        view(:2) = (point(:2) - self%screen) * projection_weight(self, point(3)) / self%scale
    end function view_position

    pure function project_vertex(self, xyz) result(projected)
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: xyz(3)
        real(dp) :: projected(3)

        projected = project_view(self, matmul(self%basis, xyz - self%center))
    end function project_vertex

    pure subroutine project_points(self, points, projected)
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: projected(3, size(points, 2))
        real(dp) :: view(3)
        integer :: i

        if (self%distance == 0) then
            do i = 1, size(points, 2)
                view = matmul(self%basis, points(:3, i) - self%center)
                projected(:, i) = [self%screen + self%scale * view(:2), view(3)]
            end do
        else
            do i = 1, size(points, 2)
                projected(:, i) = project_vertex(self, points(:3, i))
            end do
        end if
    end subroutine project_points

    pure function unproject_vertex(self, point) result(xyz)
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: point(3)
        real(dp) :: xyz(3)

        xyz = self%center + matmul(transpose(self%basis), view_position(self, point))
    end function unproject_vertex

    pure subroutine camera_ray(self, xy, origin, direction)
        !! Origin is on the target plane. A unit change in the ray parameter
        !! increases camera depth by one model unit, in both projections.
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: xy(2)
        real(dp), intent(out) :: origin(3), direction(3)
        real(dp) :: offset(3)

        offset = matmul(transpose(self%basis(:2, :)), (xy - self%screen) / self%scale)
        origin = self%center + offset
        direction = self%basis(3, :)
        if (self%distance > 0) direction = direction - offset / self%distance
    end subroutine camera_ray

    pure subroutine output_ray(self, xy, front, lens, focus, origin, ray)
        !! lens is a physical offset on the aperture. Keep pointer rays pinhole.
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: xy(2), front, lens(2), focus
        real(dp), intent(out) :: origin(3), ray(3)
        real(dp) :: shift(3)

        call camera_ray(self, xy, origin, ray)
        if (self%distance > 0) then
            shift = 0
            if (any(lens /= 0)) then
                shift = matmul(transpose(self%basis(:2, :)), lens)
                ray = ray + shift / merge(focus, self%distance, focus > 0)
            end if
            origin = self%center + self%distance * self%basis(3, :) + shift - self%near * ray
        else
            origin = origin + front * ray
        end if
        ray = -ray / norm2(ray)
    end subroutine output_ray

    pure real(dp) function projected_fraction(self, za, zb, t) result(fraction)
        !! Recover the model parameter from a fraction along a visible screen segment.
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: za, zb, t
        real(dp) :: a, b

        fraction = t
        if (self%distance == 0) return
        a = t * projection_weight(self, za)
        b = (1 - t) * projection_weight(self, zb)
        if (a + b > 0) fraction = a / (a + b)
    end function projected_fraction

    pure subroutine clip_projected_segment(self, a, b, visible, fractions)
        class(viewport_camera), intent(in) :: self
        real(dp), intent(inout) :: a(3), b(3)
        logical, intent(out) :: visible
        real(dp), optional, intent(out) :: fractions(2)
        real(dp) :: plane, t, p(3), q(3)
        logical :: first, last

        if (present(fractions)) fractions = [0, 1]
        first = camera_visible(self, a(3))
        last = camera_visible(self, b(3))
        visible = first .or. last
        if (first .eqv. last) return
        plane = self%distance - self%near
        t = (plane - a(3)) / (b(3) - a(3))
        p = view_position(self, a)
        q = view_position(self, b)
        p = project_view(self, [(1 - t) * p(:2) + t * q(:2), plane])
        if (first) then
            b = p
            if (present(fractions)) fractions(2) = t
        else
            a = p
            if (present(fractions)) fractions(1) = t
        end if
    end subroutine clip_projected_segment

    pure subroutine clip_projected_polygon(self, points, polygon, n, values, clipped)
        real(dp), optional, intent(in) :: values(:)
        real(dp), optional, intent(out) :: clipped(:)
        real(dp) :: fractions(2), fraction
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: polygon(:, :)
        integer, intent(out) :: n
        integer :: i, j, capacity
        logical :: first, last, visible
        real(dp) :: a(3), b(3)

        n = 0
        j = size(points, 2)
        if (j == 0 .or. size(points,1) < 3 .or. size(polygon,1) < 3) return
        if (present(values) .neqv. present(clipped)) return
        capacity = size(polygon,2)
        if (present(values)) then
            if (size(values) < j) return
            capacity = min(capacity,size(clipped))
        end if
        first = camera_visible(self, points(3, j))
        do i = 1, size(points, 2)
            last = camera_visible(self, points(3, i))
            if (first .neqv. last) then
                a = points(:3, j)
                b = points(:3, i)
                call clip_projected_segment(self, a, b, visible, fractions)
                if (n >= capacity) then
                    n = 0
                    return
                end if
                n = n + 1
                polygon(:3, n) = merge(b, a, first)
                if (present(values)) then
                    fraction = merge(fractions(2), fractions(1), first)
                    clipped(n) = (1 - fraction) * values(j) + fraction * values(i)
                end if
            end if
            if (last) then
                if (n >= capacity) then
                    n = 0
                    return
                end if
                n = n + 1
                polygon(:3, n) = points(:3, i)
                if (present(values)) clipped(n) = values(i)
            end if
            j = i
            first = last
        end do
    end subroutine clip_projected_polygon

    pure subroutine projected_hull(self, points, hull, n)
        !! Candidates for the projected convex hull of a near-clipped quad or box.
        !! Include diagonal intersections to enclose warped bilinear faces.
        !! With k visible corners out of m, allow k*(1+m-k) columns (6 for a quad, 20 for a box).
        type(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: hull(:, :)
        integer, intent(out) :: n
        integer :: i, j
        real(dp) :: a(3), b(3)
        logical :: visible

        n = 0
        if (size(points, 1) < 3 .or. size(hull, 1) < 2) return
        do i = 1, size(points, 2)
            if (.not. camera_visible(self, points(3, i))) cycle
            if (n >= size(hull, 2)) then
                n = 0
                return
            end if
            a = points(:3, i)
            n = n + 1
            hull(:2, n) = a(:2)
            do j = 1, size(points, 2)
                if (camera_visible(self, points(3, j))) cycle
                b = points(:3, j)
                call clip_projected_segment(self, a, b, visible)
                if (n >= size(hull, 2)) then
                    n = 0
                    return
                end if
                n = n + 1
                hull(:2, n) = b(:2)
            end do
        end do
    end subroutine projected_hull

    pure function projected_bounds(self, points) result(bounds)
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: points(:, :)
        real(dp) :: bounds(4), hull(2, 20), delta(2), far, lo(2), hi(2), margin(2)
        integer :: i, n

        bounds = [huge(1.0_dp), huge(1.0_dp), -huge(1.0_dp), -huge(1.0_dp)]
        if (size(points, 2) == 0) return
        if (self%distance > 0) then
            if (.not. camera_visible(self, minval(points(3, :)))) return
            if (.not. camera_visible(self, maxval(points(3, :)))) then
                if (size(points, 2) <= 8) then
                    call projected_hull(self, points, hull, n)
                    bounds(:2) = minval(hull(:, :n), dim = 2)
                    bounds(3:) = maxval(hull(:, :n), dim = 2)
                else
                    ! Bound a whole grid in linear time. Undo perspective,
                    ! then bound each signed offset at both ends of the visible
                    ! depth interval. Crossing the near plane does not imply
                    ! that the grid reaches the screen center.
                    far = projection_weight(self, minval(points(3, :)))
                    lo = huge(1.0_dp)
                    hi = -huge(1.0_dp)
                    do i = 1, size(points, 2)
                        delta = (points(:2, i) - self%screen) * projection_weight(self, points(3, i))
                        lo = min(lo, delta)
                        hi = max(hi, delta)
                    end do
                    bounds(:2) = self%screen + lo / merge(self%near / self%distance, far, lo < 0)
                    bounds(3:) = self%screen + hi / merge(self%near / self%distance, far, hi > 0)
                end if
                margin = 64 * epsilon(1.0_dp) * max(1.0_dp, abs(self%screen), abs(bounds(:2)), abs(bounds(3:)))
                bounds(:2) = bounds(:2) - margin
                bounds(3:) = bounds(3:) + margin
                return
            end if
        end if
        bounds(:2) = minval(points(:2, :), dim = 2)
        bounds(3:) = maxval(points(:2, :), dim = 2)
    end function projected_bounds

    pure function projected_axes(self, axes, origin) result(tangent)
        !! Screen directions in units of local magnification at the pivot.
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: axes(3, 3), origin(3)
        real(dp) :: tangent(2, 3), view(3), local(3, 3)
        integer :: i

        local = matmul(self%basis, axes)
        tangent = local(:2, :)
        if (self%distance == 0) return
        view = matmul(self%basis, origin - self%center)
        if (.not. camera_visible(self, view(3))) then
            tangent = 0
            return
        end if
        do i = 1, 3
            tangent(:, i) = tangent(:, i) + view(:2) * (local(3, i) / (self%distance - view(3)))
        end do
    end function projected_axes

    pure subroutine drag_in_frame(self, axes, origin, delta, axis, minimum, offset, visible)
        !! Invert an axis, local XY or screen-plane drag at a fixed world pivot.
        class(viewport_camera), intent(in) :: self
        real(dp), intent(in) :: axes(3, 3), origin(3), delta(2), minimum
        integer, intent(in) :: axis
        real(dp), intent(out) :: offset(3)
        logical, intent(out) :: visible
        real(dp) :: projected(3), tangent(2, 3), movement(2), denom, amount, z

        visible = .false.
        offset = 0
        projected = project_vertex(self, origin)
        if (.not. camera_visible(self, projected(3))) return
        movement = delta * projection_weight(self, projected(3)) / self%scale
        tangent = projected_axes(self, axes, origin)
        select case (axis)
        case (0)
            offset = matmul(transpose(axes), matmul(transpose(self%basis(:2, :)), movement))
        case (1:3)
            denom = sum(tangent(:, axis)**2)
            if (denom < minimum**2 .or. denom == 0) return
            amount = dot_product(movement, tangent(:, axis)) / denom
            offset(axis) = amount
        case (4)
            denom = tangent(1, 1) * tangent(2, 2) - tangent(2, 1) * tangent(1, 2)
            if (abs(denom) < minimum .or. denom == 0) return
            offset(:2) = [tangent(2, 2) * movement(1) - tangent(1, 2) * movement(2), tangent(1, &
                1) * movement(2) - tangent(2, 1) * movement(1)] / denom
        case default
            return
        end select
        if (self%distance > 0 .and. axis /= 0) then
            z = dot_product(self%basis(3, :), matmul(axes, offset))
            denom = 1 + z / (self%distance - projected(3))
            if (denom <= 0) return
            if (.not. camera_visible(self, projected(3) + z / denom)) return
            offset = offset / denom
        end if
        visible = all(ieee_is_finite(offset))
    end subroutine drag_in_frame
end module forcad_render_camera
