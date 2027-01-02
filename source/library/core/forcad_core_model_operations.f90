!> Evaluation of individual design features. All construction, placement
!! and editing use the direct Core API. The graph owns links and revisions.
module forcad_core_model_operations

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error

    use forcad_core_construction, only: geometry_pattern, mirror_copy, circular_arc, fillet_corners_checked, &
        chamfer_corners_checked
    use forcad_core_curve, only: nurbs_curve, fixed_orientation, minimum_twist
    use forcad_core_frames, only: coordinate_frame
    use forcad_core_integration, only: accumulate_measure
    use forcad_core_kinds, only: rk, pi
    use forcad_core_model_assemblies, only: connected_group, connected_mesh
    use forcad_core_model_sketch, only: sketch_layout, sketch_report, solve_sketch
    use forcad_core_surface, only: nurbs_surface
    use forcad_core_transforms, only: axis_rotation, check_linear_map, spatial_transform
    use forcad_core_volume, only: nurbs_volume, nurbs_control_lattice

    implicit none(type, external)
    private

    public :: geometry, operation_name, valid_layout, check_input, build_primitive, construct_profile, &
        transform_shape, edit_shape, resolve_pattern, place_copy

    public :: build_sketch, select_sketch_edge

    ! Checkpoint operation codes. Keep these values in sync with operation_name.
    integer, parameter, public :: scalar = 1, rectangle = 2, circle = 3, box = 4, extrusion = 5, end_face = 6
    integer, parameter, public :: work_frame = 7, boundary = 8, point = 9, pattern = 10, instance = 11
    integer, parameter, public :: location = 12, polyline = 13, arc = 14, cylinder = 15, tube = 16
    integer, parameter, public :: revolution = 17, sweeping = 18, lofting = 19, filling = 20, fillet = 21, chamfer = 22
    integer, parameter, public :: translation = 23, rotation = 24, scaling = 25, reflection = 26, affine = 27
    integer, parameter, public :: refinement = 28, insertion = 29, subdivision = 30, extraction = 31, section = 32
    integer, parameter, public :: control = 33, weight = 34, deformation = 35
    integer, parameter, public :: assembly = 36, member_patch = 37, meshing = 38, sketch = 39, sketch_edge = 40
    real(rk), parameter :: degrees_per_radian = 180.0_rk / pi
    real(rk), parameter :: zero(3) = 0.0_rk

    type :: geometry
        type(coordinate_frame) :: frame
        real(rk) :: lengths(3) = 0.0_rk
        real(rk), allocatable :: extra_values(:)
        type(geometry_pattern), allocatable :: placement
        type(nurbs_curve), allocatable :: curve
        type(nurbs_surface), allocatable :: surface
        type(nurbs_volume), allocatable :: volume
        type(connected_group), allocatable :: group
        type(connected_mesh), allocatable :: mesh
        type(sketch_report), allocatable :: report
    contains

        procedure, non_overridable :: dimension
        procedure, non_overridable :: control_layout
        procedure, non_overridable :: domain
        procedure, non_overridable :: measure => measure_geometry
    end type geometry

contains

    ! Keep the checkpoint vocabulary private. Two-point polylines are
    ! exposed as the line operation, matching the public model builder.
    pure function operation_name(op, arity) result(name)
        integer, intent(in) :: op, arity
        character(:), allocatable :: name
        character(12), parameter :: operations(sketch_edge) = [character(12) :: "parameter", "rectangle", "circle", &
            "box", "extrude", "end_face", "frame", "boundary", "point", "pattern", "instance", "location", "polyline", &
            "arc", "cylinder", "tube", "revolve", "sweep", "loft", "fill", "fillet", "chamfer", "move", "rotate", &
            "scale", "mirror", "affine", "refine", "insert_knot", "split", "extract", "section", "move_control", &
            "weight", "deform", "assembly", "member", "mesh", "sketch", "sketch_edge"]
        if (op == polyline .and. arity == 6) then
            name = "line"
        else if (op >= 1 .and. op <= size(operations)) then
            name = trim(operations(op))
        else
            name = ""
        end if
    end function operation_name

    ! Validate both API and checkpoint input before any operand is indexed.
    logical function valid_layout(op, n, others, selector) result(ok)
        integer, intent(in) :: op, n, others, selector
        ok = .false.
        if (others < 0 .or. n < 0) return
        if (others > 0 .and. .not. any(op == [sweeping, lofting, filling, assembly, member_patch, control, &
            weight])) return
        if (any(op == [control, weight]) .and. others > 1) return
        select case (op)
        case (extrusion)
            ok = n == 1 .or. n == 4
        case (scalar, circle, weight, fillet)
            ok = n == 1
        case (rectangle, cylinder, refinement, insertion, extraction)
            ok = n == 2
        case (box, location, arc, tube, translation, control)
            ok = n == 3
        case (end_face, work_frame, boundary, point, instance)
            ok = n == 0
        case (pattern)
            ok = n == 0 .or. n == 8
        case (sketch)
            ok = selector >= 2 .and. selector <= n / 2
        case (sketch_edge)
            ok = n == 0 .and. selector > 0
        case (polyline)
            ok = n >= 6 .and. modulo(n, 3) == 0
        case (revolution, rotation)
            ok = n == 7
        case (sweeping)
            ok = others == 1 .and. ((n == 0 .and. selector == fixed_orientation) .or. (n == 1 .and. &
                selector == minimum_twist))
        case (lofting)
            ok = others >= 1 .and. n == 1 .and. selector >= 0 .and. selector <= 1
        case (filling)
            ok = (others == 3 .or. others == 5) .and. n == 0 .and. selector >= 0 .and. selector <= 3
        case (chamfer)
            ok = n == 2
        case (scaling, reflection)
            ok = n == 6
        case (affine)
            ok = n == 15
        case (subdivision, section)
            ok = n == 1
        case (assembly)
            ok = n == 0 .and. others >= 1
        case (member_patch)
            ok = n == 0 .and. others == 1
        case (meshing)
            ok = (selector == 0 .and. n >= 1 .and. n <= 3) .or. (selector == 1 .and. n == 1)
        case (deformation)
            ok = (n == 7 .or. n == 8)
        case default
            return
        end select
        if (any(op == [weight, fillet, chamfer, control, deformation])) ok = ok .and. selector > 0
        if (any(op == [insertion, refinement, section, extraction])) ok = ok .and. selector >= 1 .and. selector <= 3
        if (op == subdivision) ok = ok .and. any(selector == [-3, -2, -1, 1, 2, 3])
        if (op == point) ok = ok .and. selector >= 1 .and. selector <= 3
    end function valid_layout

    ! Bare numbers use model lengths, radians or dimensionless values as
    ! appropriate. Explicit quantities must have the expected dimension.
    subroutine check_input(op, i, value, powers, error, selector, angular)
        integer, intent(in) :: op, i, powers(2), selector
        logical, intent(in) :: angular
        real(rk), intent(in) :: value
        character(:), allocatable, intent(inout) :: error
        integer, parameter :: distance = 1, positive = 2, angle = 3, number = 4, count = 5, nonnegative = 6, ratio = 7
        integer :: kind

        kind = distance
        select case (op)
        case (rectangle, circle, box, cylinder, tube, sweeping)
            kind = positive
        case (sketch)
            if (angular) kind = angle
        case (extrusion)
            if (i > 1) kind = number
        case (arc)
            kind = merge(positive, angle, i == 1)
        case (rotation, revolution)
            if (i <= 3) kind = number
            if (i == 4) kind = angle
        case (reflection)
            if (i <= 3) kind = number
        case (scaling)
            if (i <= 3) kind = number
        case (affine)
            if (i <= 9) kind = number
        case (pattern)
            if (i == 1) kind = count
            if (i == 5) kind = angle
        case (meshing)
            kind = merge(positive, count, selector == 1)
        case (lofting)
            kind = count
        case (refinement)
            kind = merge(count, nonnegative, i == 1)
        case (insertion)
            kind = merge(number, count, i == 1)
        case (extraction, section, subdivision)
            kind = number
        case (weight)
            kind = ratio
        case (deformation)
            if (i <= 3) kind = count
            if (i == 4) kind = nonnegative
            if (i == 8) kind = ratio
        case default
            kind = distance
        end select
        if (any(powers /= 0)) then
            select case (kind)
            case (distance, positive)
                if (any(powers /= [1, 0])) error = "Expected a length in model units."
            case (angle)
                if (any(powers /= [0, 1])) error = "Expected an angle in radians or degrees."
            case default
                error = "Expected a dimensionless input."
            end select
            if (len(error) /= 0) return
        end if
        if (kind == positive .or. kind == ratio) then
            if (value <= 0) error = "Expected a positive value."
        else if (kind == count .or. kind == nonnegative) then
            if (value < merge(1, 0, kind == count) .or. value /= aint(value) .or. value >= real(huge(1), &
                rk) + 1.0_rk) then
                error = "Expected an integer in the supported range."
            end if
        end if
    end subroutine check_input

    pure integer function dimension(self) result(n)
        class(geometry), intent(in) :: self
        n = 0
        if (allocated(self%curve)) n = 1
        if (allocated(self%surface)) n = 2
        if (allocated(self%volume)) n = 3
    end function dimension

    !> Integrate the current geometry, including any connected control
    !! corrections. A group owns its corrected patches, so summing the
    !! original inputs would give a different result after an assembly edit.
    !! The optional diagnostic retains the original cause for design responses.
    subroutine measure_geometry(self, ngauss, value, error, diagnostic)
        class(geometry), intent(inout) :: self
        integer, intent(in) :: ngauss
        real(rk), intent(out) :: value
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: err
        type(geometry) :: member
        real(rk) :: part
        integer :: i

        if (allocated(self%group)) then
            value = 0
            associate (g => self%group)
                do i = 1, size(g%members)
                    if (allocated(g%curves)) member%curve = g%curves%patch(i)
                    if (allocated(g%surfaces)) member%surface = g%surfaces%patch(i)
                    if (allocated(g%volumes)) member%volume = g%volumes%patch(i)
                    call integrate(member, part)
                    call accumulate_measure(value, part, err)
                    if (err%has_error()) exit
                end do
            end associate
        else
            call integrate(self, value)
        end if
        if (present(diagnostic)) diagnostic = err
        if (err%has_error()) then
            error = trim(err%get_message())
        else
            error = ""
        end if

    contains

        subroutine integrate(patch, total)
            type(geometry), intent(inout) :: patch
            real(rk), intent(out) :: total

            if (allocated(patch%curve)) then
                if (ngauss > 0) then
                    call patch%curve%length(total, ngauss, diagnostic = err)
                else
                    call patch%curve%length(total, diagnostic = err)
                end if
            else if (allocated(patch%surface)) then
                if (ngauss > 0) then
                    call patch%surface%area(total, [ngauss, ngauss], diagnostic = err)
                else
                    call patch%surface%area(total, diagnostic = err)
                end if
            else if (allocated(patch%volume)) then
                if (ngauss > 0) then
                    call patch%volume%volume(total, [ngauss, ngauss, ngauss], diagnostic = err)
                else
                    call patch%volume%volume(total, diagnostic = err)
                end if
            else
                total = 0
                call err%set(code = 1303, category = "analysis", location = "measure_geometry", &
                    message = "The target has no measurable geometry.", &
                    suggestion = "Choose a curve, surface, volume or assembly.", severity = debug_error)
            end if
        end subroutine integrate
    end subroutine measure_geometry

    ! An ordinal control reference is meaningful only on the same layout.
    function control_layout(self) result(layout)
        class(geometry), intent(in) :: self
        integer :: layout(6)

        layout = 0
        if (allocated(self%curve)) layout(1:2) = [self%curve%control_count(), self%curve%degree()]
        if (allocated(self%surface)) layout(1:4) = [self%surface%control_count(), self%surface%degree()]
        if (allocated(self%volume)) layout = [self%volume%control_count(), self%volume%degree()]
    end function control_layout

    ! Map fractions to active knot spans. A stored side never depends on
    ! tessellation, display order or a nearest-point tolerance.
    subroutine domain(self, axis, lo, hi, wrapped)
        class(geometry), intent(in) :: self
        integer, intent(in) :: axis
        real(rk), intent(out) :: lo, hi
        logical, intent(out) :: wrapped

        select case (self%dimension())
        case (1)
            associate (c => self%curve)
                lo = c%knots(c%degree() + 1)
                hi = c%knots(c%control_count() + 1)
                wrapped = c%parameter_wrapping()
            end associate
        case (2)
            associate (s => self%surface)
                lo = s%knots(axis, s%degree(axis) + 1)
                hi = s%knots(axis, s%control_count(axis) + 1)
                wrapped = s%parameter_wrapping(axis)
            end associate
        case (3)
            associate (v => self%volume)
                lo = v%knots(axis, v%degree(axis) + 1)
                hi = v%knots(axis, v%control_count(axis) + 1)
                wrapped = v%parameter_wrapping(axis)
            end associate
        case default
            lo = 0
            hi = 0
            wrapped = .false.
        end select
    end subroutine domain

    subroutine build_sketch(layout, n, x, output, error, diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(sketch_layout), intent(in) :: layout
        integer, intent(in) :: n
        real(rk), intent(in) :: x(:)
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        real(rk), allocatable :: xyz(:)

        allocate(output%report)
        call solve_sketch(layout, n, x, xyz, output%report, error, diagnostic)
        if (len(error) == 0) call build_primitive(polyline, xyz, output, error)
    end subroutine build_sketch

    subroutine select_sketch_edge(source, index, output, error)
        type(geometry), intent(in) :: source
        integer, intent(in) :: index
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        real(rk) :: ends(2, 3)

        error = "Choose a segment of a sketch."
        if (.not. allocated(source%report)) return
        if (index < 1 .or. index >= source%curve%control_count()) return
        ends(1, :) = source%curve%control_points(index)
        ends(2, :) = source%curve%control_points(index + 1)
        allocate(output%curve)
        call output%curve%define(degree = 1, counts = 2, points = ends)
        error = ""
    end subroutine select_sketch_edge

    subroutine build_primitive(op, x, output, error)
        integer, intent(in) :: op
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        type(nurbs_curve) :: profile
        real(rk), allocatable :: xyz(:, :)
        integer :: i, n

        associate (frame => output%frame)
            select case (op)
            case (location)
                frame%origin = frame%point_to_world(x)
                if (.not. all(ieee_is_finite(frame%origin))) error = "The point is outside the coordinate range."
            case (polyline)
                n = size(x) / 3
                allocate(output%curve, xyz(n, 3))
                do i = 1, n
                    xyz(i, :) = frame%point_to_world(x(3 * i - 2:3 * i))
                    if (i == 1) cycle
                    if (all(xyz(i, :) == xyz(i - 1, :))) then
                        error = "Adjacent vertices must be different."
                        return
                    end if
                end do
                call output%curve%define(degree = 1, counts = n, points = xyz)
            case (arc)
                allocate(output%curve)
                call circular_arc(frame, x(1), x(2), x(3), output%curve, error)
            case (rectangle)
                allocate(output%surface)
                call output%surface%rectangle(x, [2, 2], frame = frame)
            case (circle)
                allocate(output%curve)
                call output%curve%circle(zero, x(1), frame = frame)
            case (box)
                allocate(output%volume)
                call output%volume%box(x, [2, 2, 2], frame = frame)
            case (cylinder)
                call profile%circle(zero, x(1), frame = frame)
                allocate(output%surface)
                call output%surface%extrude(profile, x(2) * frame%axes(:, 3))
            case (tube)
                if (x(2) <= x(1)) then
                    error = "Outer radius must exceed inner radius."
                    return
                end if
                allocate(output%volume)
                call output%volume%ring(zero, x(1), x(2), x(3), frame = frame)
            case default
                error = "Unsupported primitive."
            end select
        end associate
    end subroutine build_primitive

    subroutine construct_profile(op, selector, x, source, frame, output, error, path)
        integer, intent(in) :: op, selector
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(in) :: source
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        type(geometry), optional, intent(in) :: path
        real(rk) :: axis(3), pivot(3)

        if (source%dimension() < 1 .or. source%dimension() > 2) then
            error = "Choose a curve or surface profile."
            return
        end if
        select case (op)
        case (revolution)
            axis = frame%vector_to_world(x(:3))
            pivot = frame%point_to_world(x(5:7))
            if (allocated(source%curve)) then
                allocate(output%surface)
                call output%surface%revolve(source%curve, pivot, axis, x(4), single_turn = .true.)
            else
                allocate(output%volume)
                call output%volume%revolve(source%surface, pivot, axis, x(4), single_turn = .true.)
            end if
        case (sweeping)
            if (.not. allocated(path%curve)) then
                error = "The sweep path must be a curve."
                return
            end if
            if (allocated(source%curve)) then
                allocate(output%surface)
                if (selector == fixed_orientation) then
                    call output%surface%sweep(source%curve, path%curve, frame%origin, transport = selector)
                else
                    call output%surface%sweep(source%curve, path%curve, frame%origin, transport = selector, &
                        tolerance = x(1), detail = error)
                end if
            else
                allocate(output%volume)
                if (selector == fixed_orientation) then
                    call output%volume%sweep(source%surface, path%curve, frame%origin, transport = selector)
                else
                    call output%volume%sweep(source%surface, path%curve, frame%origin, transport = selector, &
                        tolerance = x(1), detail = error)
                end if
            end if
        case (fillet, chamfer)
            if (.not. allocated(source%curve)) then
                error = "Choose a curve with an eligible corner."
                return
            end if
            allocate(output%curve)
            if (op == fillet) then
                call fillet_corners_checked(source%curve, [selector], x(1), output%curve, error)
            else
                call chamfer_corners_checked(source%curve, [selector], x(1), output%curve, error, x(2))
            end if
        case default
            error = "Unsupported profile operation."
        end select
    end subroutine construct_profile

    ! Resolve expression inputs once per changed pattern, independently of
    ! the number of named instances. Both Core APIs use radians.
    subroutine resolve_pattern(base, x, frame, output, error, issue)
        type(debug), intent(out) :: issue
        type(geometry_pattern), intent(in) :: base
        real(rk), contiguous, intent(in) :: x(:)
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        type(spatial_transform) :: placement
        logical :: ok

        output%placement = base
        associate (p => output%placement)
            if (size(x) > 0) then
                p%copies = int(x(1))
                p%direction = x(2:4)
                p%rotation = x(5)
                p%origin = x(6:8)
            end if
            p%origin = frame%point_to_world(p%origin)
            p%direction = frame%vector_to_world(p%direction)
            call p%placement(p%copies, placement, ok, diagnostic = issue)
            error = ""
            if (.not. ok) error = trim(issue%get_message())
        end associate
    end subroutine resolve_pattern

    subroutine copy_shape(source, output)
        type(geometry), intent(in) :: source
        type(geometry), intent(inout) :: output
        if (allocated(source%curve)) output%curve = source%curve
        if (allocated(source%surface)) output%surface = source%surface
        if (allocated(source%volume)) output%volume = source%volume
    end subroutine copy_shape

    subroutine place_copy(source, placement, index, output, error, issue)
        type(debug), intent(out) :: issue
        type(geometry), intent(in) :: source
        type(geometry_pattern), intent(in) :: placement
        integer, intent(in) :: index
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        type(spatial_transform) :: transform
        logical :: ok

        call placement%placement(index, transform, ok, diagnostic = issue)
        if (ok) call transform%map_frame(output%frame, ok, issue)
        if (ok) call transform_copy(source, transform, output, issue)
        error = ""
        if (.not. issue%ok) error = trim(issue%get_message())
    end subroutine place_copy

    subroutine transform_copy(source, transform, output, issue)
        type(geometry), intent(in) :: source
        type(spatial_transform), intent(in) :: transform
        type(geometry), intent(inout) :: output
        type(debug), intent(out) :: issue
        call copy_shape(source, output)
        if (allocated(output%curve)) then
            call output%curve%transform(transform)
            issue = output%curve%err
        else if (allocated(output%surface)) then
            call output%surface%transform(transform)
            issue = output%surface%err
        else if (allocated(output%volume)) then
            call output%volume%transform(transform)
            issue = output%volume%err
        end if
    end subroutine transform_copy

    subroutine transform_shape(op, x, source, frame, output, error, issue)
        type(debug), intent(out) :: issue
        integer, intent(in) :: op
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(in) :: source
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        real(rk) :: linear(3, 3), offset(3), pivot(3), origin(3), axes(3, 3)
        logical :: ok
        integer :: i

        if (source%dimension() == 0) then
            error = "Choose a curve, surface or volume to transform."
            return
        end if
        linear = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        offset = 0
        pivot = 0
        select case (op)
        case (translation)
            offset = x
        case (rotation)
            call axis_rotation(x(:3), mod(x(4), 2 * pi) * degrees_per_radian, linear, ok, issue)
            if (.not. ok) then
                error = trim(issue%get_message())
                return
            end if
            pivot = x(5:7)
        case (scaling)
            do i = 1, 3
                linear(i, i) = x(i)
            end do
            pivot = x(4:6)
        case (reflection)
            call place_copy(source, geometry_pattern(mode = mirror_copy, direction = frame%vector_to_world(x(:3)), &
                origin = frame%point_to_world(x(4:6))), 1, output, error, issue)
            return
        case (affine)
            linear = reshape(x(:9), [3, 3])
            offset = x(10:12)
            pivot = x(13:15)
        case default
            error = "Unsupported transformation."
            return
        end select
        if (op == scaling .or. op == affine) then
            call check_linear_map(linear, .true., issue)
            if (.not. issue%ok) then
                error = trim(issue%get_message())
                return
            end if
        end if
        call frame%resolve_affine(linear, offset, pivot)
        axes = matmul(linear, source%frame%axes)
        origin = matmul(linear, source%frame%origin - pivot) + pivot + offset
        call output%frame%from_points(zero, axes(:, 1), axes(:, 2), ok)
        output%frame%origin = origin
        if (.not. ok .or. dot_product(axes(:, 3), output%frame%axes(:, 3)) <= 0) then
            error = "Choose an invertible, orientation-preserving transform or use mirror."
            return
        end if
        call transform_copy(source, spatial_transform(linear, offset, pivot), output, issue)
        if (.not. issue%ok) error = trim(issue%get_message())
    end subroutine transform_shape

    ! Ordered edits work on a new named output. The previous node is never
    ! mutated. Restrict evaluates just the requested half of a split.
    subroutine edit_shape(op, selector, x, source, frame, output, error, issue)
        use forcad_core_diagnostics, only: invalid_knot_direction
        use forcad_core_knots, only: check_interior_parameter, check_parameter_range
        type(debug), intent(out) :: issue
        integer, intent(in) :: op, selector
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(in) :: source
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        real(rk) :: lo, hi, a, b
        logical :: wrapped
        integer :: axis, n

        n = source%dimension()
        if (n == 0) then
            call issue%set(code = 1055, category = "geometry", location = "edit_shape", &
                message = "The selected feature has no editable patch.", &
                suggestion = "Choose a curve, surface or volume to edit.", severity = debug_error)
            error = trim(issue%get_message())
            return
        end if
        if (op == control .or. op == weight .or. op == deformation) then
            call edit_controls(op, selector, x, source, frame, output, error, issue)
            return
        end if
        axis = abs(selector)
        if (axis < 1 .or. axis > n) then
            call invalid_knot_direction(issue, "edit_shape")
            error = trim(issue%get_message())
            return
        end if
        if (op == refinement) then
            call copy_shape(source, output)
            select case (n)
            case (1)
                call output%curve%refine(int(x(1)), int(x(2)))
            case (2)
                call output%surface%refine(axis, int(x(1)), int(x(2)))
            case default
                call output%volume%refine(axis, int(x(1)), int(x(2)))
            end select
            return
        end if
        if (x(1) < 0 .or. x(1) > 1) then
            call issue%set(code = 1150, category = "parameterization", location = "edit_shape", &
                message = "The normalized position lies outside [0,1].", &
                suggestion = "Enter a fraction between zero and one.", severity = debug_error)
            error = trim(issue%get_message())
            return
        end if
        call source%domain(axis, lo, hi, wrapped)
        a = (1 - x(1)) * lo + x(1) * hi
        select case (op)
        case (section)
            select case (n)
            case (2)
                output%curve = source%surface%slice(axis, a)
            case (3)
                output%surface = source%volume%slice(axis, a)
            case default
                call issue%set(code = 1056, category = "geometry", location = "section", &
                    message = "A curve has no section patch.", &
                    suggestion = "Choose a surface or volume for a section.", severity = debug_error)
                error = trim(issue%get_message())
            end select
        case (insertion)
            call check_interior_parameter(a, lo, hi, "insert_knots", issue)
            if (issue%has_error()) then
                error = trim(issue%get_message())
                return
            end if
            call copy_shape(source, output)
            call insert(output, axis, [a], [int(x(2))])
        case (extraction, subdivision)
            if (op == extraction) then
                call check_parameter_range(x(1), x(2), issue, [0.0_rk, 1.0_rk])
                if (issue%has_error()) then
                    error = trim(issue%get_message())
                    return
                end if
                b = (1 - x(2)) * lo + x(2) * hi
            else
                call check_interior_parameter(a, lo, hi, "split", issue)
                if (issue%has_error()) then
                    error = trim(issue%get_message())
                    return
                end if
                b = merge(a, hi, selector < 0)
                if (selector < 0) a = lo
            end if
            if (n == 1) output%curve = source%curve%restrict(a, b)
            if (n == 2) output%surface = source%surface%restrict(axis, a, b)
            if (n == 3) output%volume = source%volume%restrict(axis, a, b)
        case default
            call issue%set(code = 1057, category = "geometry", location = "edit_shape", &
                message = "The requested patch edit is unsupported.", &
                suggestion = "Choose an available patch operation.", severity = debug_error)
            error = trim(issue%get_message())
        end select
    end subroutine edit_shape

    subroutine insert(body, axis, knots, multiplicity)
        type(geometry), intent(inout) :: body
        integer, intent(in) :: axis
        integer, contiguous, intent(in) :: multiplicity(:)
        real(rk), contiguous, intent(in) :: knots(:)
        if (allocated(body%curve)) call body%curve%insert_knots(knots, multiplicity)
        if (allocated(body%surface)) call body%surface%insert_knots(axis, knots, multiplicity)
        if (allocated(body%volume)) call body%volume%insert_knots(axis, knots, multiplicity)
    end subroutine insert

    subroutine edit_controls(op, index, x, source, frame, output, error, issue)
        type(debug), intent(out) :: issue
        integer, intent(in) :: op, index
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(in) :: source
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        type(nurbs_control_lattice) :: lattice
        real(rk), allocatable :: xyz(:, :), moved(:, :), position(:)
        integer :: i

        if (op == deformation) then
            if (allocated(source%curve)) xyz = source%curve%control_points()
            if (allocated(source%surface)) xyz = source%surface%control_points()
            if (allocated(source%volume)) xyz = source%volume%control_points()
            call lattice%fit(xyz, error, nc = int(x(:3)), frame = frame, spatial = .true., diagnostic = issue)
            if (len(error) /= 0) return
            if (size(x) == 8) then
                call lattice%edit_handle(index, error, row = int(x(4)), offset = x(5:7), weight = x(8), frame = frame, &
                    diagnostic = issue)
            else
                call lattice%edit_handle(index, error, row = int(x(4)), offset = x(5:7), frame = frame, &
                    diagnostic = issue)
            end if
            if (len(error) /= 0) return
            call lattice%evaluate(moved, error, diagnostic = issue)
            if (len(error) /= 0) return
            call copy_shape(source, output)
            if (allocated(output%curve)) call output%curve%set_control_points(moved, spatial = .true.)
            if (allocated(output%surface)) call output%surface%set_control_points(moved, spatial = .true.)
            if (allocated(output%volume)) call output%volume%set_control_points(moved, spatial = .true.)
            return
        end if
        if (op == weight) then
            call copy_shape(source, output)
            if (allocated(output%curve)) call output%curve%set_weights(x(1), index)
            if (allocated(output%surface)) call output%surface%set_weights(x(1), index)
            if (allocated(output%volume)) call output%volume%set_weights(x(1), index)
            return
        end if
        if (allocated(source%curve)) position = source%curve%control_points(index)
        if (allocated(source%surface)) position = source%surface%control_points(index)
        if (allocated(source%volume)) position = source%volume%control_points(index)
        if (size(position) /= 3) then
            call issue%set(code = 1058, category = "geometry", location = "move_control", &
                message = "The selected XYZ control point is unavailable.", &
                suggestion = "Choose an existing control on a patch with three coordinates.", severity = debug_error)
            error = trim(issue%get_message())
            return
        end if
        call copy_shape(source, output)
        position = position + frame%vector_to_world(x)
        do i = 1, 3
            if (allocated(output%curve)) call output%curve%set_control_points(position(i), index, i)
            if (allocated(output%surface)) call output%surface%set_control_points(position(i), index, i)
            if (allocated(output%volume)) call output%volume%set_control_points(position(i), index, i)
        end do
    end subroutine edit_controls
end module forcad_core_model_operations
