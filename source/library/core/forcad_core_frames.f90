!> Right-handed coordinate frames, working planes and local edits.
module forcad_core_frames

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use forcad_core_algebra, only: scaled_norm, frame_cross
    use forcad_core_kinds, only: rk

    implicit none(type, external)
    private

    public :: coordinate_frame, plane_edge_fraction

    integer, parameter, public :: plane_xy = 1, plane_xz = 2, plane_yz = 3
    integer, parameter, public :: plane_axes(3, 3) = reshape([1, 2, 3, 1, 3, -2, 2, 3, 1], [3, 3])

    type :: coordinate_frame
        real(rk) :: origin(3) = 0.0_rk
        real(rk) :: axes(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
    contains

        ! Construction and orientation
        procedure, non_overridable, pass(frame) :: define => make_coordinate_frame
        procedure, non_overridable, pass(frame) :: from_normal => frame_from_normal
        procedure, non_overridable, pass(frame) :: from_points => frame_from_points
        procedure :: is_valid => frame_valid
        procedure :: on_plane

        ! Coordinate conversions
        procedure :: point_to_world, point_to_local, vector_to_world, vector_to_local
        procedure :: linear_to_world, resolve_affine
        procedure :: plane_distance, measure_displacement

        ! Editing and sectioning
        procedure :: resolve_edit, grid_point, accepts_displacement
        procedure, non_overridable, pass(frame) :: section => hex_plane_section
    end type coordinate_frame

    type(coordinate_frame), parameter, public :: world_frame = coordinate_frame()

contains

    !> Reorient a frame to XY, XZ or YZ, keeping its origin and a right-handed normal.
    pure function on_plane(self, plane) result(frame)
        class(coordinate_frame), intent(in) :: self
        integer, intent(in) :: plane
        type(coordinate_frame) :: frame
        integer :: i, axis

        frame%origin = self%origin
        frame%axes = 0.0_rk
        if (plane < plane_xy .or. plane > plane_yz) return
        do i = 1, 3
            axis = plane_axes(i, plane)
            frame%axes(:, i) = sign(1, axis) * self%axes(:, abs(axis))
        end do
    end function on_plane

    pure subroutine frame_from_normal(origin, normal, frame, ok)
        real(rk), intent(in) :: origin(3), normal(3)
        class(coordinate_frame), intent(inout) :: frame
        logical, intent(out) :: ok
        real(rk) :: tangent(3)

        tangent = 0.0_rk
        tangent(minloc(abs(normal), dim = 1)) = 1.0_rk
        call make_coordinate_frame(origin, tangent, normal, frame, ok)
    end subroutine frame_from_normal

    pure function plane_distance(self, point) result(distance)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: point(3)
        real(rk) :: distance

        distance = dot_product(point - self%origin, self%axes(:, 3))
    end function plane_distance

    pure function plane_edge_fraction(a, b) result(t)
        real(rk), intent(in) :: a, b
        real(rk) :: t, scale, scaled_a, scaled_b

        scale = max(abs(a), abs(b))
        t = 0.0_rk
        if (scale > 0.0_rk) then
            scaled_a = abs(a) / scale
            scaled_b = abs(b) / scale
            t = scaled_a / (scaled_a + scaled_b)
        end if
    end function plane_edge_fraction

    !> Intersect a linear tensor-order hex with a plane. Heights are signed node
    !> distances with coincident nodes set to zero. Edges and fractions identify
    !> each polygon vertex in cyclic order for interpolation of any nodal field.
    pure subroutine hex_plane_section(frame, points, heights, ends, fraction, count)
        class(coordinate_frame), intent(in) :: frame
        real(rk), intent(in) :: points(3, 8), heights(8)
        integer, intent(out) :: ends(2, 12), count
        real(rk), intent(out) :: fraction(12)
        integer, parameter :: edges(2, 12) = reshape([1, 2, 3, 4, 5, 6, 7, 8, 1, 3, 2, 4, 5, 7, 6, 8, 1, 5, 2, 6, 3, &
            7, 4, 8], [2, 12])
        real(rk) :: xy(2, 12), angle(12), p(3), center(2), t, bearing
        integer :: i, j, a, b, pair(2)

        ends = 0
        fraction = 0.0_rk
        count = 0
        do i = 1, 8
            if (heights(i) /= 0.0_rk) cycle
            count = count + 1
            ends(:, count) = i
        end do
        do i = 1, 12
            a = edges(1, i)
            b = edges(2, i)
            if (.not. ((heights(a) < 0 .and. heights(b) > 0) .or. (heights(a) > 0 .and. heights(b) < 0))) cycle
            count = count + 1
            ends(:, count) = [a, b]
            fraction(count) = plane_edge_fraction(heights(a), heights(b))
        end do
        if (count < 3 .or. all(heights == 0.0_rk)) then
            count = 0
            return
        end if
        do i = 1, count
            a = ends(1, i)
            b = ends(2, i)
            p = (points(:, a) - points(:, 1)) + fraction(i) * (points(:, b) - points(:, a))
            xy(:, i) = matmul(p, frame%axes(:, :2))
        end do
        center = sum(xy(:, :count), dim = 2) / real(count, rk)
        angle(:count) = atan2(xy(2, :count) - center(2), xy(1, :count) - center(1))
        do i = 2, count
            bearing = angle(i)
            pair = ends(:, i)
            t = fraction(i)
            j = i - 1
            do while (j >= 1)
                if (angle(j) <= bearing) exit
                angle(j + 1) = angle(j)
                ends(:, j + 1) = ends(:, j)
                fraction(j + 1) = fraction(j)
                j = j - 1
            end do
            angle(j + 1) = bearing
            ends(:, j + 1) = pair
            fraction(j + 1) = t
        end do
    end subroutine hex_plane_section

    pure subroutine make_coordinate_frame(origin, x_direction, z_direction, frame, ok)
        real(rk), intent(in) :: origin(3), x_direction(3), z_direction(3)
        class(coordinate_frame), intent(inout) :: frame
        logical, intent(out) :: ok
        real(rk) :: x(3), y(3), z(3), length, x_scale, z_scale

        frame%origin = world_frame%origin
        frame%axes = world_frame%axes
        ok = .false.
        if (.not. all(ieee_is_finite([origin, x_direction, z_direction]))) return
        x_scale = maxval(abs(x_direction))
        z_scale = maxval(abs(z_direction))
        if (x_scale == 0 .or. z_scale == 0) return
        x = x_direction / x_scale
        z = z_direction / z_scale
        x = x / norm2(x)
        z = z / norm2(z)
        y = frame_cross(z, x)
        length = norm2(y)
        if (length <= 64 * epsilon(length)) return
        y = y / length
        frame%origin = origin
        frame%axes = reshape([frame_cross(y, z), y, z], [3, 3])
        ok = .true.
    end subroutine make_coordinate_frame

    pure subroutine frame_from_points(origin, x_point, xy_point, frame, ok)
        real(rk), intent(in) :: origin(3), x_point(3), xy_point(3)
        class(coordinate_frame), intent(inout) :: frame
        logical, intent(out) :: ok
        real(rk) :: x(3), xy(3), z(3), x_scale, xy_scale

        frame%origin = world_frame%origin
        frame%axes = world_frame%axes
        ok = .false.
        if (.not. all(ieee_is_finite([origin, x_point, xy_point]))) return
        x = x_point - origin
        xy = xy_point - origin
        if (.not. all(ieee_is_finite([x, xy]))) return
        x_scale = maxval(abs(x))
        xy_scale = maxval(abs(xy))
        if (x_scale == 0 .or. xy_scale == 0) return
        x = x / x_scale
        xy = xy / xy_scale
        z = frame_cross(x, xy)
        if (norm2(z) <= 64 * epsilon(1.0_rk) * norm2(x) * norm2(xy)) return
        call make_coordinate_frame(origin, x, z, frame, ok)
    end subroutine frame_from_points

    pure logical function frame_valid(self) result(ok)
        class(coordinate_frame), intent(in) :: self
        real(rk), parameter :: tol = 128 * epsilon(1.0_rk)

        ok = all(ieee_is_finite(self%origin)) .and. all(ieee_is_finite(self%axes))
        if (.not. ok) return
        ok = maxval(abs(self%axes)) <= 1 + tol
        if (.not. ok) return
        ok = maxval(abs(matmul(transpose(self%axes), self%axes) - world_frame%axes)) <= tol .and. &
            dot_product(frame_cross(self%axes(:, 1), self%axes(:, 2)), self%axes(:, 3)) > 0
    end function frame_valid

    pure function point_to_world(self, point) result(value)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: point(3)
        real(rk) :: value(3)

        value = self%origin + self%vector_to_world(point)
    end function point_to_world

    pure function point_to_local(self, point) result(value)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: point(3)
        real(rk) :: value(3)

        value = self%vector_to_local(point - self%origin)
    end function point_to_local

    pure function vector_to_world(self, vector) result(value)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: vector(3)
        real(rk) :: value(3)

        value = matmul(self%axes, vector)
    end function vector_to_world

    pure function vector_to_local(self, vector) result(value)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: vector(3)
        real(rk) :: value(3)

        value = matmul(transpose(self%axes), vector)
    end function vector_to_local

    !> Measure from first to last in physical space. Components follow the frame axes.
    pure subroutine measure_displacement(self, first, last, components, distance)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: first(3), last(3)
        real(rk), intent(out) :: components(3), distance
        real(rk) :: displacement(3)

        displacement = last - first
        components = self%vector_to_local(displacement)
        distance = norm2(displacement)
    end subroutine measure_displacement

    !> Resolve an absolute local point or a local displacement to a world target.
    !! Supply exactly one of position and offset. A rejected edit leaves target
    !! equal to current. Entering the current local point or a zero vector is exact.
    pure subroutine resolve_edit(self, current, target, ok, position, offset)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: current(3)
        real(rk), intent(out) :: target(3)
        logical, intent(out) :: ok
        real(rk), optional, intent(in) :: position(:), offset(:)

        ok = .false.
        target = current
        if (.not. self%is_valid() .or. .not. all(ieee_is_finite(current))) return
        if (present(position) .eqv. present(offset)) return
        if (present(position)) then
            if (size(position) /= 3 .or. .not. all(ieee_is_finite(position))) return
            if (any(position /= self%point_to_local(current))) target = self%point_to_world(position)
        else
            if (size(offset) /= 3 .or. .not. all(ieee_is_finite(offset))) return
            if (any(offset /= 0.0_rk)) target = current + self%vector_to_world(offset)
        end if
        ok = all(ieee_is_finite(target))
        if (.not. ok) target = current
    end subroutine resolve_edit

    !> Snap selected local axes to the nearest grid coordinate. Point and target
    !! are world XYZ; spacing is a positive model length. Ties round away from
    !! the frame origin. Apply only the snapped displacement to the original point.
    pure subroutine grid_point(self, point, spacing, target, ok, axes)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: point(3), spacing
        real(rk), intent(out) :: target(3)
        logical, intent(out) :: ok
        logical, optional, intent(in) :: axes(3)
        real(rk) :: local(3), delta(3), remainder, gap
        logical :: selected(3)
        integer :: i

        target = point
        ok = .false.
        if (.not. self%is_valid() .or. .not. all(ieee_is_finite(point)) .or. .not. ieee_is_finite(spacing)) return
        if (spacing <= 0.0_rk) return
        selected = .true.
        if (present(axes)) selected = axes
        if (any(selected)) then
            local = self%point_to_local(point)
            delta = 0.0_rk
            do i = 1, 3
                if (.not. selected(i)) cycle
                if (.not. ieee_is_finite(local(i))) return
                ! A real remainder avoids converting an unbounded grid index to integer.
                remainder = mod(local(i), spacing)
                gap = spacing - abs(remainder)
                delta(i) = -remainder
                if (abs(remainder) >= gap) delta(i) = sign(gap, remainder)
            end do
            if (any(delta /= 0.0_rk)) target = point + self%vector_to_world(delta)
        end if
        ok = all(ieee_is_finite(target))
        if (.not. ok) target = point
    end subroutine grid_point

    !> Check the model-space distance of a world displacement from the allowed
    !! local axis or plane. False entries in free_axes constrain those components.
    pure logical function accepts_displacement(self, displacement, free_axes, tolerance) result(ok)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: displacement(3), tolerance
        logical, intent(in) :: free_axes(3)
        real(rk) :: residual(3)
        integer :: i

        ok = .false.
        if (.not. self%is_valid() .or. .not. all(ieee_is_finite(displacement)) .or. &
            .not. ieee_is_finite(tolerance)) return
        if (tolerance < 0.0_rk) return
        residual = 0.0_rk
        do i = 1, 3
            if (.not. free_axes(i)) residual(i) = dot_product(self%axes(:, i), displacement)
        end do
        if (all(ieee_is_finite(residual))) ok = scaled_norm(residual) <= tolerance
    end function accepts_displacement

    pure subroutine resolve_affine(self, linear, offset, pivot)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(inout) :: linear(3, 3), offset(3), pivot(3)

        linear = self%linear_to_world(linear)
        offset = self%vector_to_world(offset)
        pivot = self%point_to_world(pivot)
    end subroutine resolve_affine

    pure function linear_to_world(self, linear) result(value)
        class(coordinate_frame), intent(in) :: self
        real(rk), intent(in) :: linear(3, 3)
        real(rk) :: value(3, 3)
        if (all(linear == linear(1, 1) * world_frame%axes)) then
            value = linear
        else
            value = matmul(matmul(self%axes, linear), transpose(self%axes))
        end if
    end function linear_to_world
end module forcad_core_frames
