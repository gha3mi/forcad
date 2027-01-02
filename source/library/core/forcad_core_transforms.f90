! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Compose and apply affine transformations in world and local frames.
module forcad_core_transforms

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error

    use forcad_core_algebra, only: det, jacobian_frame
    use forcad_core_diagnostics, only: construction_error, invalid_embedding, invalid_frame, missing_controls
    use forcad_core_frames, only: coordinate_frame, world_frame
    use forcad_core_kinds, only: rk, pi

    implicit none(type, external)
    private

    public :: axis_rotation, check_linear_map, nonfinite_angle, place_frame_controls, placement_map, plane_reflection, &
        prepare_spatial, transform_geometry

    !> Prepared once for all controls and cached points of a single or connected edit.
    type, public :: affine_map
        private
        integer :: dimension = 0, input = 0
        logical :: move_only = .false., unchanged = .false.
        real(rk) :: matrix(3, 3), offset(3), gain, shift, limit
        real(rk), allocatable :: wide(:, :)
        character(13) :: operation
    contains

        procedure :: check => check_transform
        procedure :: apply => apply_transform
        procedure :: place
        procedure :: place_frame
    end type affine_map

    !> Affine placement x' = pivot + linear*(x-pivot) + offset.
    !! Coordinates can be defined locally and resolved once for an entire edit.
    type :: prepared_placement
        type(affine_map) :: map
        real(rk) :: offset(3), pivot(3)
        logical :: ready = .false., mirror = .false.
    end type prepared_placement

    type, public :: spatial_transform
        real(rk) :: linear(3, 3) = world_frame%axes
        real(rk) :: offset(3) = 0.0_rk
        real(rk) :: pivot(3) = 0.0_rk
        type(prepared_placement), allocatable, private :: prepared
    contains

        procedure :: map_frame
        procedure :: resolve_frame
        procedure :: set_scale
        procedure :: set_axis_rotation
        procedure :: set_euler_rotation
        procedure :: set_reflection
        procedure :: align => align_transform
        procedure :: point => transform_point
        procedure :: vector => transform_vector
        procedure :: then => compose_transform
        procedure :: inverse => inverse_transform
        procedure :: normal => transform_normal
    end type spatial_transform

contains

    pure subroutine resolve_frame(self, frame)
        class(spatial_transform), intent(inout) :: self
        type(coordinate_frame), intent(in) :: frame
        call frame%resolve_affine(self%linear, self%offset, self%pivot)
    end subroutine resolve_frame

    pure subroutine set_scale(self, factors)
        class(spatial_transform), intent(inout) :: self
        real(rk), intent(in) :: factors(3)
        integer :: i

        if (allocated(self%prepared)) deallocate(self%prepared)
        self%linear = 0
        do i = 1, 3
            self%linear(i, i) = factors(i)
        end do
    end subroutine set_scale

    pure function euler_rotation(angles) result(matrix)
        real(rk), intent(in) :: angles(3)
        real(rk) :: matrix(3, 3), degrees(3)

        degrees = mod(angles, 2 * pi) * (180.0_rk / pi)
        matrix = rotation(degrees(1), degrees(2), degrees(3))
    end function euler_rotation

    pure subroutine set_euler_rotation(self, angles, ok)
        class(spatial_transform), intent(inout) :: self
        real(rk), intent(in) :: angles(3)
        logical, intent(out) :: ok

        ok = all(ieee_is_finite(angles))
        if (.not. ok) return
        if (allocated(self%prepared)) deallocate(self%prepared)
        self%linear = euler_rotation(angles)
    end subroutine set_euler_rotation

    pure subroutine set_axis_rotation(self, axis, angle, ok)
        class(spatial_transform), intent(inout) :: self
        real(rk), intent(in) :: axis(3), angle
        logical, intent(out) :: ok
        real(rk) :: matrix(3, 3)

        ok = ieee_is_finite(angle)
        if (.not. ok) return
        call axis_rotation(axis, mod(angle, 2 * pi) * (180.0_rk / pi), matrix, ok)
        if (.not. ok) return
        if (allocated(self%prepared)) deallocate(self%prepared)
        self%linear = matrix
    end subroutine set_axis_rotation

    pure subroutine set_reflection(self, normal, ok)
        class(spatial_transform), intent(inout) :: self
        real(rk), intent(in) :: normal(3)
        logical, intent(out) :: ok
        real(rk) :: matrix(3, 3)

        call plane_reflection(normal, matrix, ok)
        if (.not. ok) return
        if (allocated(self%prepared)) deallocate(self%prepared)
        self%linear = matrix
    end subroutine set_reflection

    pure subroutine align_transform(self, source, destination)
        class(spatial_transform), intent(inout) :: self
        type(coordinate_frame), intent(in) :: source, destination

        if (allocated(self%prepared)) deallocate(self%prepared)
        self%pivot = 0
        if (all(source%axes == destination%axes)) then
            self%linear = world_frame%axes
            self%offset = destination%origin - source%origin
        else
            self%linear = matmul(destination%axes, transpose(source%axes))
            self%offset = destination%origin - matmul(self%linear, source%origin)
        end if
    end subroutine align_transform

    pure function transform_point(self, point) result(out)
        class(spatial_transform), intent(in) :: self
        real(rk), intent(in) :: point(3)
        real(rk) :: out(3)

        out = self%pivot + matmul(self%linear, point - self%pivot) + self%offset
    end function transform_point

    pure function transform_vector(self, vector) result(out)
        class(spatial_transform), intent(in) :: self
        real(rk), intent(in) :: vector(3)
        real(rk) :: out(3)

        out = matmul(self%linear, vector)
    end function transform_vector

    !> Apply self first, followed by next. Keep the original pivot to avoid
    !! forming a large absolute translation for models far from world zero.
    pure function compose_transform(self, next) result(combined)
        class(spatial_transform), intent(in) :: self
        type(spatial_transform), intent(in) :: next
        type(spatial_transform) :: combined

        combined%linear = matmul(next%linear, self%linear)
        combined%pivot = self%pivot
        combined%offset = next%vector(self%offset + (self%pivot - next%pivot)) + (next%pivot - self%pivot) + next%offset
    end function compose_transform

    !> Invert around the same pivot. The inverse transpose is the dual frame
    !! already used by the IGA mapping. Normalize the axes first so that the
    !! determinant of a large or small but well-conditioned map stays in range.
    pure subroutine inverse_transform(self, result, ok)
        class(spatial_transform), intent(in) :: self
        type(spatial_transform), intent(out) :: result
        logical, intent(out) :: ok
        real(rk) :: axes(3, 3), dual(3, 3), scales(3), measure, shift(3)
        integer :: i
        logical :: reversed

        ok = .false.
        if (.not. all(ieee_is_finite(self%linear))) return
        if (.not. all(ieee_is_finite([self%offset, self%pivot]))) return
        scales = maxval(abs(self%linear), dim = 1)
        if (any(scales <= 0)) return
        do i = 1, 3
            axes(:, i) = self%linear(:, i) / scales(i)
        end do
        call jacobian_frame(axes, dual, measure, reversed, ok)
        if (.not. ok) return
        do i = 1, 3
            dual(:, i) = dual(:, i) / scales(i)
        end do
        shift = -matmul(transpose(dual), self%offset)
        ok = all(ieee_is_finite(dual)) .and. all(ieee_is_finite(shift))
        if (.not. ok) return
        result%linear = transpose(dual)
        result%offset = shift
        result%pivot = self%pivot
    end subroutine inverse_transform

    !> Transform a plane normal, including nonuniform scales and shear.
    pure subroutine transform_normal(self, normal, result, ok)
        class(spatial_transform), intent(in) :: self
        real(rk), intent(in) :: normal(3)
        real(rk), intent(out) :: result(3)
        logical, intent(out) :: ok
        type(spatial_transform) :: inverse
        real(rk) :: length

        result = 0
        ok = .false.
        if (.not. all(ieee_is_finite(normal))) return
        length = maxval(abs(normal))
        if (length <= 0) return
        call self%inverse(inverse, ok)
        if (.not. ok) return
        result = matmul(transpose(inverse%linear), normal / length)
        length = maxval(abs(result))
        ok = ieee_is_finite(length) .and. length > 0
        if (.not. ok) then
            result = 0
            return
        end if
        result = result / length
        result = result / norm2(result)
    end subroutine transform_normal

    pure subroutine place_frame_controls(points, frame, status)
        real(rk), intent(inout) :: points(:, :)
        type(coordinate_frame), intent(in) :: frame
        type(debug), intent(inout) :: status
        integer :: i

        if (size(points, 2) /= 3) then
            call invalid_embedding(status, "place_frame_controls")
            return
        else if (.not. frame%is_valid()) then
            call invalid_frame(status, "place_frame_controls")
            return
        end if
        do i = 1, size(points, 1)
            points(i, :) = frame%point_to_world(points(i, :))
        end do
    end subroutine place_frame_controls

    !> The general NURBS map permits projection. A solid edit can require full spatial rank.
    pure subroutine check_linear_map(linear, invertible, err)
        real(rk), intent(in) :: linear(:, :)
        logical, intent(in) :: invertible
        type(debug), intent(inout) :: err
        real(rk) :: a(3, 3), s
        integer :: j

        if (.not. all(ieee_is_finite(linear))) then
            call err%set(code = 1016, category = "geometry", location = "transform", &
                message = "The matrix contains a nonfinite value.", suggestion = "Use finite matrix entries.", &
                severity = debug_error)
            return
        end if
        if (.not. invertible .or. any(shape(linear) /= 3)) return
        do j = 1, 3
            s = maxval(abs(linear(:, j)))
            if (s == 0) exit
            a(:, j) = linear(:, j) / s
        end do
        if (j > 3) then
            if (abs(det(a)) > 8 * epsilon(1.0_rk)) return
        end if
        call err%set(code = 1024, category = "geometry", location = "transform", &
            message = "The transform would collapse a spatial direction.", &
            suggestion = "Use nonzero scale factors and independent matrix columns.", severity = debug_error)
    end subroutine check_linear_map

    pure subroutine nonfinite_angle(err, operation)
        type(debug), optional, intent(inout) :: err
        character(*), intent(in) :: operation
        if (present(err)) call err%set(code = 1019, category = "geometry", location = operation, &
            message = "The rotation contains a nonfinite angle.", &
            suggestion = "Use finite rotation angles in radians.", severity = debug_error)
    end subroutine nonfinite_angle

    pure subroutine matrix_dimension_error(err)
        type(debug), intent(out) :: err
        call err%set(code = 1013, category = "geometry", location = "transform", &
            message = "The matrix does not match the coordinate dimension.", &
            suggestion = "Supply one matrix row and column per coordinate.", severity = debug_error)
    end subroutine matrix_dimension_error

    pure subroutine prepare_map(map, n, err, linear, translation, center, spatial, angles, invertible)
        type(affine_map), intent(inout) :: map
        integer, intent(in) :: n
        type(debug), intent(inout) :: err
        real(rk), optional, intent(in) :: linear(:, :), translation(:), center(:), angles(3)
        logical, optional, intent(in) :: spatial, invertible
        integer :: d, k
        logical :: strict
        character(13) :: operation

        d = n
        if (present(spatial)) then
            if (spatial) d = max(n, 3)
        end if
        map%input = n
        map%dimension = d
        operation = "transform"
        if (present(angles) .and. present(linear)) then
            call err%set(code = 1014, category = "geometry", location = operation, &
                message = "The transform has two linear maps.", &
                suggestion = "Supply a matrix or Euler angles, or compose the transforms first.", &
                severity = debug_error)
            return
        end if
        map%operation = operation
        strict = .false.
        if (present(invertible)) strict = invertible
        if (present(linear)) then
            if (size(linear, 1) /= d .or. size(linear, 2) /= d) then
                call matrix_dimension_error(err)
                return
            end if
            ! An exact identity already establishes finiteness and full spatial rank.
            if (d == 3) map%move_only = all(linear == world_frame%axes)
            if (.not. map%move_only) call check_linear_map(linear, strict, err)
            if (.not. err%ok) return
        end if
        if (present(translation)) then
            if (size(translation) < d .or. (present(linear) .and. size(translation) /= d)) then
                call err%set(code = 1014, category = "geometry", location = operation, &
                    message = "The translation has the wrong number of coordinates.", &
                    suggestion = "Supply one translation component per coordinate.", severity = debug_error)
                return
            end if
            if (.not. all(ieee_is_finite(translation(:d)))) then
                call err%set(code = 1017, category = "geometry", location = operation, &
                    message = "The translation contains a nonfinite value.", &
                    suggestion = "Use finite translation components.", severity = debug_error)
                return
            end if
        end if
        if (present(center)) then
            if (size(center) /= d) then
                call err%set(code = 1015, category = "geometry", location = "transform", &
                    message = "The pivot has the wrong number of coordinates.", &
                    suggestion = "Supply one pivot component per coordinate.", severity = debug_error)
                return
            end if
            if (.not. all(ieee_is_finite(center))) then
                call err%set(code = 1018, category = "geometry", location = "transform", &
                    message = "The pivot contains a nonfinite value.", suggestion = "Use finite pivot coordinates.", &
                    severity = debug_error)
                return
            end if
        end if
        if (present(angles)) then
            if (.not. all(ieee_is_finite(angles))) then
                call nonfinite_angle(err, operation)
                return
            end if
        end if
        if (d <= 3) then
            map%matrix = world_frame%axes
            if (present(linear)) then
                if (.not. map%move_only) map%matrix(:d, :d) = linear
            else if (present(angles)) then
                map%matrix = euler_rotation(angles)
            end if
            if (.not. present(linear) .or. d /= 3) map%move_only = all(map%matrix == world_frame%axes)
            map%offset = 0
            if (present(center) .and. .not. map%move_only) map%offset(:d) = affine_offset(map%matrix(:d, :d), &
                center = center)
            if (present(translation)) map%offset(:d) = map%offset(:d) + translation(:d)
            d = embedded_dimension(map, n, d)
            map%dimension = d
            if (map%move_only) then
                map%shift = maxval(abs(map%offset))
                map%unchanged = map%shift == 0
                map%limit = (huge(1.0_rk) - map%shift) / 2
                return
            end if
            call map_bounds(map, map%matrix(:d, :d), map%offset(:d), err)
        else
            allocate(map%wide(d, d + 1), source = 0.0_rk)
            do k = 1, d
                map%wide(k, k) = 1
            end do
            if (present(linear)) map%wide(:, :d) = linear
            if (present(angles)) map%wide(:3, :3) = euler_rotation(angles)
            if (present(center)) map%wide(:, d + 1) = affine_offset(map%wide(:, :d), center = center)
            if (present(translation)) map%wide(:, d + 1) = map%wide(:, d + 1) + translation(:d)
            call map_bounds(map, map%wide(:, :d), map%wide(:, d + 1), err)
        end if
    end subroutine prepare_map

    pure subroutine map_bounds(map, a, b, err)
        type(affine_map), intent(inout) :: map
        real(rk), intent(in) :: a(:, :), b(:)
        type(debug), intent(inout) :: err
        integer :: i, j

        if (.not. all(ieee_is_finite(b))) then
            call err%set(code = 1020, category = "geometry", location = "transform", &
                message = "The affine offset is outside the coordinate range.", &
                suggestion = "Reduce the displacement or move the pivot closer to the origin.", severity = debug_error)
            return
        end if
        if (size(b) > 3) then
            map%move_only = .true.
            do j = 1, size(b)
                do i = 1, size(b)
                    if (a(i, j) /= merge(1, 0, i == j)) map%move_only = .false.
                end do
            end do
            map%unchanged = map%move_only .and. all(b == 0)
        end if
        map%shift = maxval(abs(b))
        map%gain = maxval(abs(a))
        ! A conservative bound avoids evaluating an ordinary transform twice.
        map%limit = (huge(1.0_rk) - map%shift) / max(1.0_rk, map%gain) / (2 * size(b))
    end subroutine map_bounds

    !> Prepare a 3D placement once, independently of the embedded dimensions of its members.
    pure subroutine prepare_spatial(placement, mirror, err)
        type(spatial_transform), intent(inout) :: placement
        logical, intent(in) :: mirror
        type(debug), intent(inout) :: err

        allocate(placement%prepared)
        if (.not. err%ok) return
        associate (cache => placement%prepared)
            call prepare_map(cache%map, 3, err, placement%linear, placement%offset, placement%pivot)
            cache%offset = placement%offset
            cache%pivot = placement%pivot
            cache%mirror = mirror
            cache%ready = err%ok
        end associate
    end subroutine prepare_spatial

    !> Reuse a pattern's checked coefficients, with per-member embedding kept local.
    pure subroutine placement_map(placement, map, mirror, err)
        type(spatial_transform), intent(in) :: placement
        type(affine_map), intent(out) :: map
        logical, intent(out) :: mirror
        type(debug), intent(inout) :: err

        mirror = .false.
        if (.not. err%ok) return
        if (allocated(placement%prepared)) then
            associate (cache => placement%prepared)
                if (.not. cache%ready) then
                    call construction_error(err, "transform", 1293, "The copy placement is unavailable.", &
                        "Prepare a valid pattern placement before applying it.")
                    return
                end if
                if (all(placement%linear == cache%map%matrix)) then
                    mirror = cache%mirror
                    if (all(placement%offset == cache%offset) .and. all(placement%pivot == cache%pivot)) then
                        map = cache%map
                        return
                    end if
                end if
            end associate
        end if
        call prepare_map(map, 3, err, placement%linear, placement%offset, placement%pivot, invertible = .true.)
    end subroutine placement_map

    pure subroutine map_frame(self, frame, ok, diagnostic)
        class(spatial_transform), intent(in) :: self
        type(coordinate_frame), intent(inout) :: frame
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(coordinate_frame) :: placed
        type(affine_map) :: map
        type(debug) :: issue
        logical :: mirror

        call placement_map(self, map, mirror, issue)
        if (issue%ok) then
            placed = frame
            call map%place_frame(placed, mirror)
            if (.not. placed%is_valid()) call construction_error(issue, "map_frame", 1295, &
                "The placed frame is invalid.", "Use a rigid placement and a representable origin.")
            if (issue%ok) frame = placed
        end if
        ok = issue%ok
        if (present(diagnostic)) diagnostic = issue
    end subroutine map_frame

    !> Transport the placement frame with the same offset used for the controls.
    pure subroutine place_frame(map, frame, mirror)
        class(affine_map), intent(in) :: map
        type(coordinate_frame), intent(inout) :: frame
        logical, intent(in) :: mirror
        frame%origin = matmul(map%matrix, frame%origin) + map%offset
        frame%axes = matmul(map%matrix, frame%axes)
        if (mirror) frame%axes(:, 2) = -frame%axes(:, 2)
    end subroutine place_frame

    !> Reuse a prepared spatial map while still checking each member's coordinates.
    pure subroutine place(map, xc, xg, bound, err)
        class(affine_map), intent(inout) :: map
        real(rk), allocatable, intent(inout) :: xc(:, :), xg(:, :)
        real(rk), intent(inout) :: bound
        type(debug), intent(inout) :: err
        integer :: n

        if (.not. err%ok) return
        if (allocated(xc)) then
            n = size(xc, 2)
            if (n /= map%input) then
                if (n > 3) then
                    call matrix_dimension_error(err)
                    return
                end if
                map%input = n
                map%dimension = embedded_dimension(map, n, 3)
            end if
        end if
        call map%check(xc, xg, bound, err)
        if (err%ok) call map%apply(xc, xg, bound)
    end subroutine place

    pure integer function embedded_dimension(map, n, d) result(dim)
        type(affine_map), intent(in) :: map
        integer, intent(in) :: n, d
        dim = d
        if (n < d) then
            if (all(map%matrix(n + 1:d, :n) == 0) .and. all(map%offset(n + 1:d) == 0)) dim = n
        end if
    end function embedded_dimension

    pure subroutine transform_geometry(xc, xg, bound, err, linear, translation, center, spatial, angles, invertible)
        real(rk), allocatable, intent(inout) :: xc(:, :), xg(:, :)
        real(rk), intent(inout) :: bound
        type(debug), intent(inout) :: err
        real(rk), optional, intent(in) :: linear(:, :), translation(:), center(:), angles(3)
        logical, optional, intent(in) :: spatial, invertible
        type(affine_map) :: map

        if (.not. err%ok) return
        call map%check(xc, xg, bound, err, linear, translation, center, spatial, angles, invertible)
        if (err%ok) call map%apply(xc, xg, bound)
    end subroutine transform_geometry

    !> Prepare once, then check every member before committing any point changes.
    pure subroutine check_transform(map, xc, xg, bound, err, linear, translation, center, spatial, angles, invertible)
        class(affine_map), intent(inout) :: map
        real(rk), allocatable, intent(in) :: xc(:, :), xg(:, :)
        real(rk), intent(inout) :: bound
        type(debug), intent(inout) :: err
        real(rk), optional, intent(in) :: linear(:, :), translation(:), center(:), angles(3)
        logical, optional, intent(in) :: spatial, invertible
        integer :: n

        if (.not. allocated(xc)) then
            call missing_controls(err, "transform")
            return
        end if
        n = size(xc, 2)
        if (map%input == 0) then
            call prepare_map(map, n, err, linear, translation, center, spatial, angles, invertible)
            if (.not. err%ok) return
        else if (n /= map%input) then
            call err%set(code = 1023, category = "geometry", location = map%operation, &
                message = "The patches have different coordinate dimensions.", &
                suggestion = "Embed the patches in the same physical space.", severity = debug_error)
            return
        end if
        if (map%unchanged) return
        call check_points(map, xc, err)
        if (.not. err%ok) return
        if (allocated(xg)) then
            if (size(xg, 2) /= n) then
                call err%set(code = 1022, category = "geometry", location = map%operation, &
                    message = "The cached points and controls have different dimensions.", &
                    suggestion = "Rebuild the sampled geometry before transforming it.", severity = debug_error)
                return
            end if
            if (bound < 0 .or. bound > map%limit) then
                call check_points(map, xg, err)
                if (.not. err%ok) return
                bound = maxval(abs(xg))
            end if
        end if
    end subroutine check_transform

    pure subroutine check_points(map, points, err)
        type(affine_map), intent(in) :: map
        real(rk), contiguous, intent(in) :: points(:, :)
        type(debug), intent(inout) :: err
        real(rk), allocatable :: row(:, :)
        integer :: i

        if (all(abs(points) <= map%limit)) return
        ! Only extreme inputs need the exact calculation. Never stage a whole net.
        allocate(row(1, map%dimension))
        do i = 1, size(points, 1)
            row = 0
            row(1, :map%input) = points(i, :)
            call map_rows(map, row)
            if (.not. all(ieee_is_finite(row))) then
                call err%set(code = 1021, category = "geometry", location = map%operation, &
                    message = "The transformed coordinates exceed the numerical range.", &
                    suggestion = "Reduce the scale or displacement and check the source coordinates.", &
                    severity = debug_error)
                return
            end if
        end do
    end subroutine check_points

    pure subroutine apply_transform(map, xc, xg, bound)
        class(affine_map), intent(in) :: map
        real(rk), allocatable, intent(inout) :: xc(:, :), xg(:, :)
        real(rk), intent(inout) :: bound

        if (map%unchanged) return
        call map_array(map, xc)
        if (allocated(xg)) then
            call map_array(map, xg)
            if (bound > map%limit) then
                bound = -1
            else if (map%move_only) then
                bound = bound + map%shift
            else
                bound = (map%gain * bound) * map%dimension + map%shift
            end if
        end if
    end subroutine apply_transform

    pure subroutine map_array(map, points)
        type(affine_map), intent(in) :: map
        real(rk), allocatable, intent(inout) :: points(:, :)
        real(rk), allocatable :: embedded(:, :)
        integer :: n

        n = map%dimension
        if (n > map%input) then
            allocate(embedded(size(points, 1), n))
            embedded(:, :map%input) = points
            embedded(:, map%input + 1:) = 0
            call move_alloc(embedded, points)
        end if
        call map_rows(map, points)
    end subroutine map_array

    pure function affine_offset(linear, translation, center) result(offset)
        real(rk), intent(in) :: linear(:, :)
        real(rk), intent(in), optional :: translation(:), center(:)
        real(rk) :: offset(size(linear, 1))
        integer :: d, j

        offset = 0
        if (present(center)) then
            do d = 1, size(offset)
                offset(d) = (1.0_rk - linear(d, d)) * center(d)
                do j = 1, size(offset)
                    if (d /= j) offset(d) = offset(d) - linear(d, j) * center(j)
                end do
            end do
        end if
        if (present(translation)) offset = offset + translation
    end function affine_offset

    pure subroutine map_rows(map, points)
        type(affine_map), intent(in) :: map
        real(rk), intent(inout), contiguous :: points(:, :)
        integer :: n

        n = map%dimension
        if (n <= 3) then
            call map_coordinates(points, map%matrix(:n, :n), map%offset(:n), map%move_only)
        else
            call map_coordinates(points, map%wide(:, :n), map%wide(:, n + 1), map%move_only)
        end if
    end subroutine map_rows

    pure subroutine map_coordinates(points, linear, offset, move_only)
        real(rk), intent(inout), contiguous :: points(:, :)
        real(rk), intent(in) :: linear(:, :), offset(:)
        logical, intent(in) :: move_only
        integer :: d, i, j, ncoord
        real(rk), allocatable :: point(:)
        real(rk) :: x, y, z

        ncoord = size(points, 2)
        if (move_only) then
            do d = 1, ncoord
                if (offset(d) /= 0) points(:, d) = points(:, d) + offset(d)
            end do
            return
        end if
        select case (ncoord)
        case (1)
            do concurrent (i = 1:size(points, 1)) local(x)
                x = points(i, 1)
                points(i, 1) = linear(1, 1) * x + offset(1)
            end do
        case (2)
            do concurrent (i = 1:size(points, 1)) local(x, y)
                x = points(i, 1)
                y = points(i, 2)
                points(i, 1) = linear(1, 1) * x + linear(1, 2) * y + offset(1)
                points(i, 2) = linear(2, 1) * x + linear(2, 2) * y + offset(2)
            end do
        case (3)
            do concurrent (i = 1:size(points, 1)) local(x, y, z)
                x = points(i, 1)
                y = points(i, 2)
                z = points(i, 3)
                points(i, 1) = linear(1, 1) * x + linear(1, 2) * y + linear(1, 3) * z + offset(1)
                points(i, 2) = linear(2, 1) * x + linear(2, 2) * y + linear(2, 3) * z + offset(2)
                points(i, 3) = linear(3, 1) * x + linear(3, 2) * y + linear(3, 3) * z + offset(3)
            end do
        case default
            allocate(point(ncoord))
            do i = 1, size(points, 1)
                point = points(i, :)
                do d = 1, ncoord
                    points(i, d) = 0
                    do j = 1, ncoord
                        points(i, d) = points(i, d) + linear(d, j) * point(j)
                    end do
                    points(i, d) = points(i, d) + offset(d)
                end do
            end do
        end select
    end subroutine map_coordinates

    pure subroutine plane_reflection(normal, matrix, ok)
        real(rk), intent(in) :: normal(3)
        real(rk), intent(out) :: matrix(3, 3)
        logical, intent(out) :: ok
        real(rk) :: unit(3)
        integer :: i

        matrix = 0
        ok = all(ieee_is_finite(normal)) .and. any(normal /= 0)
        if (.not. ok) return
        unit = normal / maxval(abs(normal))
        unit = unit / norm2(unit)
        do i = 1, 3
            matrix(:, i) = -2 * unit(i) * unit
            matrix(i, i) = matrix(i, i) + 1
        end do
    end subroutine plane_reflection

    pure subroutine axis_rotation(axis, angle, matrix, ok, err)
        type(debug), optional, intent(out) :: err
        real(rk), intent(in) :: axis(3), angle
        real(rk), intent(out) :: matrix(3, 3)
        logical, intent(out) :: ok
        real(rk) :: unit(3), c, s, one_minus_cos, reduced, skew(3, 3)
        integer :: i
        character(*), parameter :: operation = "axis_rotation"

        matrix = 0
        ok = .false.
        if (.not. ieee_is_finite(angle)) then
            call nonfinite_angle(err, operation)
            return
        end if
        if (.not. all(ieee_is_finite(axis)) .or. all(axis == 0)) then
            if (present(err)) call err%set(code = 1025, category = "geometry", location = "axis_rotation", &
                message = "The rotation axis has no finite direction.", &
                suggestion = "Supply a nonzero axis with finite coordinates.", severity = debug_error)
            return
        end if
        ok = .true.
        unit = axis / maxval(abs(axis))
        unit = unit / norm2(unit)
        reduced = mod(angle, 360.0_rk)
        c = cosd(reduced)
        s = sind(reduced)
        one_minus_cos = 1 - c
        if (c > 0) one_minus_cos = s * (s / (1 + c))
        skew = reshape([0.0_rk, unit(3), -unit(2), -unit(3), 0.0_rk, unit(1), unit(2), -unit(1), 0.0_rk], [3, 3])
        do i = 1, 3
            matrix(:, i) = one_minus_cos * unit(i) * unit + s * skew(:, i)
            matrix(i, i) = matrix(i, i) + c
        end do
    end subroutine axis_rotation

    !> Return an active right-handed Euler rotation matrix.
    !!
    !! Angles are in degrees and
    !! \(R=R_z(\theta)R_y(\beta)R_x(\alpha)\) acts on column vectors. Thus the
    !! active rotations are applied successively about the fixed x, y, and z
    !! axes (the extrinsic xyz convention).
    pure function rotation(alpha, beta, theta) result(r)
        real(rk), intent(in) :: alpha
            !! Rotation about the x axis in degrees.
        real(rk), intent(in) :: beta
            !! Rotation about the y axis in degrees.
        real(rk), intent(in) :: theta
            !! Rotation about the z axis in degrees.
        real(rk) :: r(3, 3)

        r(1, 1) = cosd(beta) * cosd(theta)
        r(2, 1) = cosd(beta) * sind(theta)
        r(3, 1) = -sind(beta)
        r(1, 2) = sind(alpha) * sind(beta) * cosd(theta) - cosd(alpha) * sind(theta)
        r(2, 2) = sind(alpha) * sind(beta) * sind(theta) + cosd(alpha) * cosd(theta)
        r(3, 2) = sind(alpha) * cosd(beta)
        r(1, 3) = cosd(alpha) * sind(beta) * cosd(theta) + sind(alpha) * sind(theta)
        r(2, 3) = cosd(alpha) * sind(beta) * sind(theta) - sind(alpha) * cosd(theta)
        r(3, 3) = cosd(alpha) * cosd(beta)
    end function rotation
end module forcad_core_transforms
