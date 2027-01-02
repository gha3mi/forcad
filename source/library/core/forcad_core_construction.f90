! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Tensor-product construction and interpolation operations for NURBS geometry.
!!
!! The construction bindings produce a higher-rank NURBS object without sampling
!! the source geometry. Polynomial source objects remain polynomial except for
!! revolution, which necessarily introduces the rational quadratic weights of
!! exact circular arcs.
!!
!! **Constructions**
!!
!! - `extrude` forms
!!   \(\mathbf{S}(u,v)=\mathbf{C}(u)+v\mathbf d\) or
!!   \(\mathbf{V}(u,v,w)=\mathbf{S}(u,v)+w\mathbf d\), with degree one and
!!   active interval \([0,1]\) in the new direction.
!! - `revolve` constructs exact rational quadratic-arc control layers about a
!!   three-dimensional axis. Arc endpoints are rotated source controls; each
!!   intermediate control lies at the intersection of endpoint tangents. For
!!   unit axis \(\widehat{\mathbf a}\), axis point \(\mathbf a_0\),
!!   \(\mathbf r=(\mathbf I-\widehat{\mathbf a}\widehat{\mathbf a}^{T})
!!   (\mathbf P-\mathbf a_0)\), and axial projection
!!   \(\mathbf h=\widehat{\mathbf a}\widehat{\mathbf a}^{T}
!!   (\mathbf P-\mathbf a_0)\), Rodrigues' formula gives
!!
!!   \[
!!   \mathcal R_\theta(\mathbf P)=\mathbf a_0+\mathbf h+
!!   \cos\theta\,\mathbf r+
!!   \sin\theta\,(\widehat{\mathbf a}\mathbin{\times}\mathbf r).
!!   \]
!!
!!   The signed angle is split into exact rational quadratic arcs no larger
!!   than \(\pi/2\).
!! - `sweep` forms the translational tensor product
!!   \(\mathbf S(u,v)=\mathbf P(u)+\mathbf Q(v)-\mathbf o\), with
!!   tensor-product weights \(w^P_iw^Q_j\). It intentionally keeps the profile
!!   frame fixed; it is not a Frenet-, rotation-minimizing-, or guide-rail
!!   sweep.
!! - `loft` globally interpolates compatible sections in homogeneous
!!   coordinates. Section degree, control-net shape, coordinate dimension, and
!!   inherited wrapping mode must agree. Knot arrays must have equal shape and
!!   agree within the precision-scaled tolerance documented by
!!   `same_knot_vector`; the first section's knots are retained.
!!
!! For a loft through homogeneous section controls \(\mathbf H_i^{(\ell)}\)
!! at parameters \(t_\ell\), the new controls satisfy
!!
!! \[
!! \sum_{j=1}^{n_s}N_{j,q}(t_\ell)\mathbf Q_{ij}
!!   =\mathbf H_i^{(\ell)},\qquad \ell=1,\ldots,n_s.
!! \]
!!
!! Thus the supplied homogeneous control data are reproduced to the accepted
!! linear-system residual; no sampled fitting approximation is introduced. If
!! all section knots are identical, this reproduces each section geometry at
!! its supplied loft parameter. If knots differ only within the accepted
!! tolerance, the output still uses the first section's knots and exact equality
!! to every independently parameterized input section is not asserted. A result
!! is accepted only when all interpolated homogeneous weights remain finite and
!! strictly positive.
!!
!! Invalid input produces an invalid result whose `err` member describes the
!! failure. No partially constructed geometry is returned.
!!
!! **Reference**
!!
!! L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., Springer,
!! 1997, Chapters 8, 9, and 11.
!! [doi:10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).
module forcad_core_construction

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64

    use fordebug, only: debug

    use forcad_core_algebra, only: frame_cross, solve
    use forcad_core_connections, only: opposite_side
    use forcad_core_curve, only: nurbs_curve, fixed_orientation, minimum_twist
    use forcad_core_diagnostics, only: construction_error, net_size_error, section_error, fill_count_error, &
        fill_dimension_error, invalid_boundary, unclamped_boundary
    use forcad_core_frames, only: coordinate_frame
    use forcad_core_kinds, only: rk, pi
    use forcad_core_splines, only: basis_bspline
    use forcad_core_surface, only: nurbs_surface, fill_surface => fill_boundary
    use forcad_core_transforms, only: axis_rotation, nonfinite_angle, plane_reflection, prepare_spatial, &
        spatial_transform, place_frame_controls
    use forcad_core_volume, only: nurbs_volume, fill_volume => fill_boundary

    implicit none(type, external)
    private

    public :: geometry_pattern, mirror_copy, linear_pattern, circular_pattern, pattern_step, pattern_extent, &
        pattern_full
    public :: semicircle_net, semicircle_knots
    public :: circular_arc, corner_candidates, fillet_corners_checked, chamfer_corners_checked
    public :: extrusion_net, revolution_control_net, sweep_net, linear_knot, check_product_net
    public :: loft_checked, fill_checked, sweep_follow_checked, select_transport, place_profile

    integer, parameter :: mirror_copy = 1, linear_pattern = 2, circular_pattern = 3
    integer, parameter :: pattern_step = 1, pattern_extent = 2, pattern_full = 3

    real(rk), parameter :: semicircle_knots(8) = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: linear_knot(4) = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

    !> A mirror or indexed sequence of placements for additional copies of a patch.
    type :: geometry_pattern
        integer :: mode = 0, copies = 1, spacing = pattern_step
        real(rk) :: direction(3) = [1.0_rk, 0.0_rk, 0.0_rk], origin(3) = 0
        real(rk) :: rotation = 0 !! Signed angular step or extent in radians.
    contains

        procedure, non_overridable :: placement => pattern_placement
        procedure :: side => pattern_side
        procedure :: join => pattern_join
        procedure, nopass :: displacement => pattern_displacement
    end type geometry_pattern

    !> Interpolate ordered sections and return a diagnostic when construction fails.
    interface loft_checked
        module procedure loft_curves_checked, loft_surfaces_checked
    end interface loft_checked

    !> Orient four edges or six faces and match their spline spaces before transfinite interpolation.
    !! The anchor is the one-based input used as U min; its increasing axes fix the other directions.
    !! The side maps report input indices and signed input axes in U, V, W min/max order.
    interface fill_checked
        module procedure fill_matched_curves, fill_matched_surfaces
    end interface fill_checked

    !> Carry a section along a smooth path and return the reason if its frame cannot be constructed.
    interface sweep_follow_checked
        module procedure sweep_follow_curve_checked, sweep_follow_surface_checked
    end interface sweep_follow_checked

    interface place_profile
        module procedure place_curve_profile, place_surface_profile
    end interface place_profile

contains

    !> Two exact quarter arcs per radius. Angular index varies fastest, followed by radius and height.
    pure subroutine semicircle_net(center, radii, points, weights, err, frame, length)
        real(rk), intent(in) :: center(:), radii(:)
        real(rk), intent(out) :: points(:, :), weights(:)
        type(debug), intent(out) :: err
        type(coordinate_frame), optional, intent(in) :: frame
        real(rk), optional, intent(in) :: length
        real(rk), parameter :: diagonal = 1.0_rk / sqrt(2.0_rk)
        integer :: i, first, last, layer

        if (size(center) < 3) then
            call construction_error(err, merge("half_circle", "half_ring  ", size(radii) == 1), 1296, &
                "The center has fewer than three coordinates.", "Supply a center with X, Y and Z coordinates.")
            return
        end if

        layer = 5 * size(radii)
        do i = 1, size(radii)
            first = (i - 1) * 5 + 1
            last = first + 4
            points(first:last, 1) = center(1) + radii(i) * [1.0_rk, 1.0_rk, 0.0_rk, -1.0_rk, -1.0_rk]
            points(first:last, 2) = center(2) + radii(i) * [0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 0.0_rk]
            points(first:last, 3) = center(3)
            weights(first:last) = [1.0_rk, diagonal, 1.0_rk, diagonal, 1.0_rk]
        end do
        if (present(length)) then
            points(layer + 1:, 1:2) = points(:layer, 1:2)
            points(layer + 1:, 3) = center(3) + length
            weights(layer + 1:) = weights(:layer)
        end if
        if (present(frame)) call place_frame_controls(points, frame, err)
    end subroutine semicircle_net

    !> Choose the transport explicitly. Tolerance only controls minimum-twist accuracy.
    pure subroutine select_transport(transport, tolerance, reference, follow, err, detail)
        integer, optional, intent(in) :: transport
        real(rk), optional, intent(in) :: tolerance, reference(:)
        logical, intent(out) :: follow
        type(debug), intent(out) :: err
        character(:), optional, allocatable, intent(out) :: detail
        integer :: mode

        mode = fixed_orientation
        if (present(transport)) mode = transport
        if (present(detail)) detail = ""
        follow = mode == minimum_twist
        select case (mode)
        case (minimum_twist)
            if (.not. present(tolerance)) call construction_error(err, "sweep", 1214, &
                "Minimum twist requires a tolerance.", "Supply a positive tolerance in model units.", detail)
        case (fixed_orientation)
            if (present(tolerance) .or. present(reference)) call construction_error(err, "sweep", 1297, &
                "Only minimum twist uses a tolerance or reference.", &
                "Set transport=minimum_twist or omit those arguments.", detail)
        case default
            call construction_error(err, "sweep", 1298, "Unknown sweep transport.", &
                "Select fixed_orientation or minimum_twist.", detail)
        end select
    end subroutine select_transport

    !> Convert a direction and signed distance to a displacement without squaring large components.
    !! Leave a missing or invalid direction for the operation to diagnose.
    pure function pattern_displacement(direction, distance) result(vector)
        real(rk), intent(in) :: direction(3), distance
        real(rk) :: vector(3), largest

        vector = direction
        largest = maxval(abs(direction))
        if (largest > 0 .and. ieee_is_finite(largest)) then
            vector = direction / largest
            vector = (vector / norm2(vector)) * distance
        end if
    end function pattern_displacement

    !> Prepare one transform for all members of an additional copy. Angles are radians.
    pure subroutine pattern_placement(self, index, placement, ok, step_angle, diagnostic)
        class(geometry_pattern), intent(in) :: self
        integer, intent(in) :: index
        type(spatial_transform), intent(out) :: placement
        logical, intent(out) :: ok
        real(rk), optional, intent(out) :: step_angle
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue

        call resolve_placement(self, index, placement%linear, placement%offset, placement%pivot, issue, step_angle)
        call prepare_spatial(placement, self%mode == mirror_copy, issue)
        ok = issue%ok
        if (present(diagnostic)) diagnostic = issue
    end subroutine pattern_placement

    pure subroutine resolve_placement(pattern, i, linear, offset, pivot, issue, step_angle)
        type(geometry_pattern), intent(in) :: pattern
        integer, intent(in) :: i
        real(rk), intent(out) :: linear(3, 3), offset(3), pivot(3)
        type(debug), intent(out) :: issue
        real(rk), optional, intent(out) :: step_angle
        character(*), parameter :: op = "pattern_placement"
        real(rk) :: angle, step, factor
        integer(int64) :: positions, index
        logical :: ok

        linear = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        offset = 0
        pivot = 0
        if (present(step_angle)) step_angle = 0
        if (i < 1 .or. i > pattern%copies) then
            call construction_error(issue, op, 1283, "The copy index is outside the pattern.", &
                "Choose an index from one to the number of additional copies.")
            return
        end if
        select case (pattern%mode)
        case (mirror_copy)
            if (pattern%copies /= 1 .or. pattern%spacing /= pattern_step) then
                call construction_error(issue, op, 1284, "Mirror creates one reflected copy.", &
                    "Set copies to one and use step spacing.")
                return
            end if
            pivot = pattern%origin
            call plane_reflection(pattern%direction, linear, ok)
            if (.not. ok) call construction_error(issue, op, 1285, "The mirror plane has no finite normal.", &
                "Supply a nonzero normal with finite coordinates.")
        case (linear_pattern)
            select case (pattern%spacing)
            case (pattern_step)
                factor = real(i, rk)
            case (pattern_extent)
                factor = real(i, rk) / real(pattern%copies, rk)
            case default
                call construction_error(issue, op, 1286, "The spacing mode is invalid for a linear pattern.", &
                    "Choose step or total extent.")
                return
            end select
            if (.not. all(ieee_is_finite(pattern%direction)) .or. all(pattern%direction == 0)) then
                call construction_error(issue, op, 1287, "The linear displacement must be finite and nonzero.", &
                    "Choose a nonzero direction and signed distance.")
                return
            end if
            if (factor > 1) then
                if (any(abs(pattern%direction) > huge(factor) / factor)) then
                    call construction_error(issue, op, 1288, "The linear displacement exceeds the coordinate range.", &
                        "Reduce the step or the number of copies.")
                    return
                end if
            end if
            offset = pattern%direction * factor
            if (all(offset == 0)) call construction_error(issue, op, 1289, &
                "The linear spacing is too small to represent.", "Increase the extent or reduce the number of copies.")
        case (circular_pattern)
            pivot = pattern%origin
            if (.not. ieee_is_finite(pattern%rotation)) then
                call nonfinite_angle(issue, op)
                return
            end if
            select case (pattern%spacing)
            case (pattern_step)
                step = pattern%rotation
                angle = real(i, rk) * mod(step, (2 * pi))
            case (pattern_extent)
                step = pattern%rotation / real(pattern%copies, rk)
                angle = (real(i, rk) / real(pattern%copies, rk)) * pattern%rotation
            case (pattern_full)
                positions = int(pattern%copies, int64) + 1_int64
                index = i
                if (index > positions / 2) index = index - positions
                step = sign((2 * pi), pattern%rotation) / real(positions, rk)
                angle = sign((2 * pi), pattern%rotation) * (real(index, rk) / real(positions, rk))
            case default
                call construction_error(issue, op, 1290, "The spacing mode is invalid for a circular pattern.", &
                    "Choose step, total extent or full circle.")
                return
            end select
            if (mod(angle, (2 * pi)) == 0) then
                call construction_error(issue, op, 1291, "A circular copy coincides with the source.", &
                    "Choose full circle to exclude the repeated endpoint, or change the angle.")
                return
            end if
            call axis_rotation(pattern%direction, mod(angle, 2 * pi) * (180.0_rk / pi), linear, ok, issue)
            if (.not. ok) return
            if (present(step_angle)) step_angle = step
        case default
            call construction_error(issue, op, 1292, "The pattern operation is unknown.", &
                "Choose mirror, linear pattern or circular pattern.")
        end select
    end subroutine resolve_placement

    !> Return the boundary identifier after a pattern placement.
    elemental integer function pattern_side(self, rank, side) result(mapped)
        class(geometry_pattern), intent(in) :: self
        integer, intent(in) :: rank, side
        mapped = side
        if (rank == 3 .and. self%mode == mirror_copy) mapped = opposite_side(side)
    end function pattern_side

    !> Map interface sides and normalized-coordinate derivative fields to the placed patches.
    pure subroutine pattern_join(self, rank, side_a, side_b, reparameterization, transition_jet, projective_jet)
        class(geometry_pattern), intent(in) :: self
        integer, intent(in) :: rank
        integer, intent(inout) :: side_a, side_b
        real(rk), optional, intent(inout) :: reparameterization(:), transition_jet(:, :, :, :), projective_jet(:, :, :)
        integer :: i

        if (rank /= 3 .or. self%mode /= mirror_copy) return
        side_a = pattern_side(self, rank, side_a)
        side_b = pattern_side(self, rank, side_b)
        if (present(reparameterization)) reparameterization(2 :: 2) = -reparameterization(2 :: 2)
        if (present(transition_jet)) then
            do i = 1, size(transition_jet, 4)
                transition_jet(:, :, :, i) = (-1)**(i - 1) * transition_jet(size(transition_jet, 1):1:-1, &
                    size(transition_jet, 2):1:-1, :, i)
            end do
        end if
        if (present(projective_jet)) then
            do i = 1, size(projective_jet, 3)
                projective_jet(:, :, i) = (-1)**(i - 1) * projective_jet(size(projective_jet, 1):1:-1, &
                    size(projective_jet, 2):1:-1, i)
            end do
        end if
    end subroutine pattern_join

    pure function place_curve_profile(profile, frame) result(placed)
        type(nurbs_curve), intent(in) :: profile
        type(coordinate_frame), intent(in) :: frame
        type(nurbs_curve) :: placed
        real(rk), allocatable :: xyz(:, :), weights(:)
        if (.not. profile%err%ok) then
            placed%err = profile%err
            return
        end if
        if (.not. profile%is_valid() .or. .not. profile%in_xy_plane()) then
            call invalid_placement(placed%err)
            return
        end if
        call embed_profile_controls(profile%control_points(), frame, xyz, placed%err)
        if (.not. placed%err%ok) return
        weights = profile%stored_weights()
        if (size(weights) == 0) deallocate(weights)
        call placed%define(profile%knots(), xyz, weights = weights, degree = profile%degree(), wrap_parameters = &
            profile%parameter_wrapping())
    end function place_curve_profile

    pure function place_surface_profile(profile, frame) result(placed)
        type(nurbs_surface), intent(in) :: profile
        type(coordinate_frame), intent(in) :: frame
        type(nurbs_surface) :: placed
        real(rk), allocatable :: xyz(:, :), weights(:)
        if (.not. profile%err%ok) then
            placed%err = profile%err
            return
        end if
        if (.not. profile%is_valid() .or. .not. profile%in_xy_plane()) then
            call invalid_placement(placed%err)
            return
        end if
        call embed_profile_controls(profile%control_points(), frame, xyz, placed%err)
        if (.not. placed%err%ok) return
        weights = profile%stored_weights()
        if (size(weights) == 0) deallocate(weights)
        call placed%define(profile%knots(1), profile%knots(2), xyz, weights = weights, degree = profile%degree(), &
            wrap_parameters = [profile%parameter_wrapping(1), profile%parameter_wrapping(2)])
    end function place_surface_profile

    pure subroutine embed_profile_controls(points, frame, xyz, err)
        real(rk), intent(in) :: points(:, :)
        type(coordinate_frame), intent(in) :: frame
        real(rk), allocatable, intent(out) :: xyz(:, :)
        type(debug), intent(inout) :: err
        allocate(xyz(size(points, 1), 3))
        xyz(:, :2) = points(:, :2)
        xyz(:, 3) = 0.0_rk
        call place_frame_controls(xyz, frame, err)
    end subroutine embed_profile_controls

    pure subroutine invalid_placement(err)
        type(debug), intent(out) :: err
        call construction_error(err, "place_profile", 1201, "The profile is empty or outside its local XY plane.", &
            "Choose a planar XY profile before placing it in the working frame.")
    end subroutine invalid_placement

    pure subroutine check_profile(xc, location, err, detail)
        real(rk), intent(in) :: xc(:, :)
        character(*), intent(in) :: location
        type(debug), intent(inout) :: err
        character(:), allocatable, optional, intent(inout) :: detail
        if (size(xc, 1) == 0 .or. size(xc, 2) < 1 .or. size(xc, 2) > 3) then
            call construction_error(err, location, 1202, &
                "The profile needs control points in one to three dimensions.", &
                "Construct a curve or surface with one to three coordinates per control point.", detail)
        end if
    end subroutine check_profile

    pure subroutine allocate_net(n, layers, ndim, location, xc, wc, err)
        integer, intent(in) :: n, layers, ndim
        character(*), intent(in) :: location
        real(rk), allocatable, intent(out) :: xc(:, :), wc(:)
        type(debug), intent(inout) :: err
        integer :: stat
        if (layers <= 0 .or. n > huge(n) / max(1, layers)) then
            call net_size_error(err, location)
            return
        end if
        allocate(xc(n * layers, ndim), stat = stat)
        if (stat == 0) allocate(wc(n * layers), stat = stat)
        if (stat /= 0) call net_memory_error(err, location)
    end subroutine allocate_net

    pure subroutine net_memory_error(err, location)
        type(debug), intent(out) :: err
        character(*), intent(in) :: location
        call construction_error(err, location, 1204, "Insufficient memory for the requested control net.", &
            "Free memory or use fewer control points.")
    end subroutine net_memory_error

    ! The profile and path already own valid spline spaces. Only the generated
    ! coordinates and weights can overflow or underflow during construction.
    pure subroutine check_product_net(points, weights, rational, err)
        use forcad_core_controls, only: check_coordinates, nonuniform_weights, valid_weights
        use forcad_core_diagnostics, only: invalid_weight
        real(rk), intent(in) :: points(:, :), weights(:)
        logical, intent(out) :: rational
        type(debug), intent(inout) :: err

        rational = .false.
        call check_coordinates(points, "define", err)
        if (.not. err%ok) return
        if (.not. valid_weights(weights)) then
            call invalid_weight(err, "define")
            return
        end if
        rational = nonuniform_weights(weights)
    end subroutine check_product_net

    pure subroutine extrusion_net(xc, wc, vector, controls, weights, err)
        real(rk), intent(in) :: xc(:, :), wc(:), vector(:)
        real(rk), allocatable, intent(out) :: controls(:, :), weights(:)
        type(debug), intent(inout) :: err
        integer :: d, n, dim

        call check_profile(xc, "extrude", err)
        if (.not. err%ok) return
        dim = size(vector)
        if (dim < size(xc, 2) .or. dim > 3) then
            call construction_error(err, "extrude", 1205, "The displacement dimension does not fit the profile.", &
                "Supply at least one component per profile coordinate and at most three components.")
            return
        end if
        if (.not. all(ieee_is_finite(vector)) .or. all(vector == 0)) then
            call construction_error(err, "extrude", 1206, "The extrusion displacement must be finite and nonzero.", &
                "Choose a nonzero direction and signed distance.")
            return
        end if
        n = size(xc, 1)
        call allocate_net(n, 2, dim, "extrude", controls, weights, err)
        if (.not. err%ok) return
        controls(:n, :size(xc, 2)) = xc
        controls(:n, size(xc, 2) + 1:) = 0
        do d = 1, dim
            controls(n + 1:, d) = controls(:n, d) + vector(d)
        end do
        if (size(wc) == 0) then
            weights = 1
        else
            weights(:n) = wc
            weights(n + 1:) = wc
        end if
    end subroutine extrusion_net

    !> Exact circular arc in the frame XY plane. Angles are in radians.
    !! Revolve just the starting point in local coordinates to avoid
    !! subtracting large world coordinates or building a carrier surface.
    pure subroutine circular_arc(frame, radius, start, sweep_angle, curve, error)
        type(coordinate_frame), intent(in) :: frame
        real(rk), intent(in) :: radius, start, sweep_angle
        type(nurbs_curve), intent(out) :: curve
        character(:), allocatable, intent(out) :: error
        real(rk), parameter :: zero(3) = 0.0_rk, axis(3) = [0, 0, 1]
        real(rk), allocatable :: controls(:, :), weights(:), knots(:)
        real(rk) :: initial(1, 3)

        error = "Use a valid frame, positive radius and nonzero sweep of at most one turn."
        if (.not. frame%is_valid() .or. .not. all(ieee_is_finite([radius, start, sweep_angle]))) then
            call construction_error(curve%err, "arc", 1296, "The frame or arc data are invalid.", error)
            return
        end if
        if (radius <= 0 .or. sweep_angle == 0 .or. abs(sweep_angle) > 2 * pi) then
            call construction_error(curve%err, "arc", 1296, "The radius or arc sweep is out of range.", error)
            return
        end if
        initial(1, :) = radius * [cos(start), sin(start), 0.0_rk]
        call revolution_control_net(initial, [1.0_rk], zero, axis, sweep_angle, controls, weights, knots, curve%err)
        if (.not. curve%err%ok) return
        call place_frame_controls(controls, frame, curve%err)
        if (.not. curve%err%ok) return
        call curve%define(degree = 2, knots_u = knots, points = controls, weights = weights)
        if (curve%err%ok) error = ""
    end subroutine circular_arc

    !> Construct exact quadratic rational-arc control layers for a revolution.
    pure subroutine revolution_control_net(xc, wc, axis_point, axis_direction, angle, xc_out, wc_out, knot, err, &
        single_turn)
        real(rk), intent(in), contiguous :: xc(:, :), wc(:), axis_point(:), axis_direction(:)
        real(rk), intent(in) :: angle
        real(rk), allocatable, intent(out) :: xc_out(:, :), wc_out(:), knot(:)
        logical, optional, intent(in) :: single_turn
        type(debug), intent(inout) :: err
        integer, parameter :: block_size = 128
        real(rk) :: axis(3), point(3), projection(block_size, 3), radial(block_size, 3), tangent(block_size, 3)
        integer :: first, count, i, d
        real(rk) :: step, theta, arc_weight, factor, co, si, weight, arc_count
        integer :: narc, nlayer, nc, k, n, j, allocation_status

        call check_profile(xc, "revolve", err)
        if (.not. err%ok) return
        if (size(axis_point) /= 3 .or. .not. all(ieee_is_finite(axis_point))) then
            call construction_error(err, "revolve", 1207, "The revolution axis point is invalid.", &
                "Supply three finite coordinates for a point on the axis.")
            return
        end if
        if (size(axis_direction) /= 3 .or. .not. all(ieee_is_finite(axis_direction)) .or. all(axis_direction == 0)) then
            call construction_error(err, "revolve", 1208, "The revolution axis direction is invalid.", &
                "Choose a nonzero axis with three finite components.")
            return
        end if
        if (.not. ieee_is_finite(angle) .or. angle == 0) then
            call construction_error(err, "revolve", 1209, "The signed revolution angle must be finite and nonzero.", &
                "Use a nonzero angle. Reverse its sign to change direction.")
            return
        end if
        if (present(single_turn)) then
            if (single_turn .and. abs(angle) > 2 * pi) then
                call construction_error(err, "revolve", 1210, "The signed revolution angle exceeds one turn.", &
                    "Reduce the absolute angle to at most one full turn.")
                return
            end if
        end if
        nc = size(xc, 1)
        arc_count = abs(angle) / (0.5_rk * pi)
        if (arc_count >= real(shiftr(huge(narc) - 4, 1) + 1, rk)) then
            call construction_error(err, "revolve", 1211, "The revolution exceeds the representable arc count.", &
                "Reduce the angle or split the revolution into multiple parts.")
            return
        end if
        narc = max(1, ceiling(arc_count))
        nlayer = 2 * narc + 1
        step = angle / real(narc, rk)
        arc_weight = cos(0.5_rk * step)
        axis = axis_direction / maxval(abs(axis_direction))
        axis = axis / sqrt(dot_product(axis, axis))
        call allocate_net(nc, nlayer, 3, "revolve", xc_out, wc_out, err)
        if (.not. err%ok) return
        allocate(knot(nlayer + 3), stat = allocation_status)
        if (allocation_status /= 0) then
            call net_memory_error(err, "revolve")
            return
        end if

        knot(1:3) = 0.0_rk
        do k = 1, narc - 1
            knot(2 * k + 2:2 * k + 3) = real(k, rk) / real(narc, rk)
        end do
        knot(size(knot) - 2:) = 1.0_rk

        ! The axial, radial and tangential components are common to every
        ! layer. Work on small blocks so the three arrays stay in cache.
        do first = 1, nc, block_size
            count = min(block_size, nc - first + 1)
            do i = 1, count
                point = 0
                point(:size(xc, 2)) = xc(first + i - 1, :)
                projection(i, :) = axis_point + dot_product(point - axis_point, axis) * axis
                radial(i, :) = point - projection(i, :)
                tangent(i, :) = frame_cross(axis, radial(i, :))
            end do
            do j = 1, nlayer
                theta = 0.5_rk * real(j - 1, rk) * step
                weight = merge(1.0_rk, arc_weight, mod(j, 2) == 1)
                factor = 1.0_rk / weight
                co = cos(theta)
                si = sin(theta)
                n = first + (j - 1) * nc
                do d = 1, 3
                    xc_out(n:n + count - 1, d) = projection(:count, d) + factor * (co * radial(:count, &
                        d) + si * tangent(:count, d))
                end do
                if (size(wc) > 0) then
                    wc_out(n:n + count - 1) = weight * wc(first:first + count - 1)
                else
                    wc_out(n:n + count - 1) = weight
                end if
            end do
        end do
    end subroutine revolution_control_net

    pure subroutine sweep_net(profile, weights, spine, path_weights, origin, xc, wc, err)
        real(rk), intent(in) :: profile(:, :), weights(:), spine(:, :), path_weights(:)
        real(rk), optional, intent(in) :: origin(:)
        real(rk), allocatable, intent(out) :: xc(:, :), wc(:)
        type(debug), intent(inout) :: err
        integer :: np, ns, ndim, d, j, first, last
        real(rk) :: offset(3), delta(3), weight

        call check_profile(profile, "sweep", err)
        if (.not. err%ok) return
        call check_spine(size(spine, 2), "sweep", err)
        if (.not. err%ok) return
        ndim = max(size(profile, 2), size(spine, 2))
        offset = 0
        if (present(origin)) then
            if (size(origin) < 1 .or. size(origin) > 3 .or. .not. all(ieee_is_finite(origin))) then
                call construction_error(err, "sweep", 1212, "The translation origin is invalid.", &
                    "Supply one to three finite coordinates for the origin.")
                return
            end if
            ndim = max(ndim, size(origin))
            offset(:size(origin)) = origin
        end if
        np = size(profile, 1)
        ns = size(spine, 1)
        call allocate_net(np, ns, ndim, "sweep", xc, wc, err)
        if (.not. err%ok) return
        ! Extend missing spatial components by zero. Write each layer
        ! once and retain the original subtract-then-add evaluation order.
        delta = 0
        weight = 1
        do j = 1, ns
            first = 1 + (j - 1) * np
            last = j * np
            delta(:size(spine, 2)) = spine(j, :)
            do d = 1, size(profile, 2)
                xc(first:last, d) = (profile(:, d) - offset(d)) + delta(d)
            end do
            do d = size(profile, 2) + 1, ndim
                xc(first:last, d) = -offset(d) + delta(d)
            end do
            if (size(path_weights) > 0) weight = path_weights(j)
            if (size(weights) > 0) then
                wc(first:last) = weights * weight
            else
                wc(first:last) = weight
            end if
        end do
    end subroutine sweep_net

    pure subroutine check_spine(dim, location, err, detail)
        integer, intent(in) :: dim
        character(*), intent(in) :: location
        type(debug), intent(inout) :: err
        character(:), allocatable, optional, intent(inout) :: detail
        if (dim < 1 .or. dim > 3) call construction_error(err, location, 1213, &
            "The sweep path is empty or exceeds three dimensions.", &
            "Choose a curve with one to three coordinates per control point.", detail)
    end subroutine check_spine

    !> Interpolate compatible NURBS curve sections by a NURBS surface.
    !! Section knot vectors, degrees, control counts and coordinate dimensions
    !! must match, with knot values compared by `same_knot_vector`. Parameters
    !! must be finite and strictly increasing. The default loft degree is
    !! `min(3,number_of_sections-1)`. Interpolation is performed on homogeneous
    !! coordinates. With identical section knots, rational section geometry is
    !! reproduced at each supplied section parameter to the accepted linear
    !! residual. When knots differ within tolerance, the first knot vector is
    !! retained and only homogeneous control-data reproduction is asserted.
    !! For each source control index \(i\), the routine solves
    !! \(A\mathbf Q_i=\mathbf H_i\), where
    !! \(A_{\ell j}=N_{j,q}(t_\ell)\).
    !!
    !! Uses the averaged open knot vector and global interpolation construction
    !! of Piegl and Tiller, *The NURBS Book*, 2nd ed., Section 9.2.1. The result
    !! is rejected if the solve residual exceeds the criterion documented by
    !! `interpolate_loft` or any interpolated weight is nonpositive/nonfinite.

    pure subroutine prepare_loft(n, parameters, degree, t, p, err, detail)
        integer, intent(in) :: n
        real(rk), optional, intent(in) :: parameters(:)
        integer, optional, intent(in) :: degree
        real(rk), allocatable, intent(out) :: t(:)
        integer, intent(out) :: p
        type(debug), intent(out) :: err
        character(:), allocatable, optional, intent(out) :: detail

        if (present(detail)) detail = ""
        if (n < 2) then
            call construction_error(err, "loft", 1230, "A loft requires at least two sections.", &
                "Select two or more curves or two or more surfaces.", detail)
            return
        end if
        p = min(3, n - 1)
        if (present(degree)) p = degree
        if (p < 1 .or. p >= n) then
            call construction_error(err, "loft", 1231, &
                "The loft degree must be positive and lower than the section count.", &
                "Reduce the degree or provide more sections.", detail)
            return
        end if
        if (present(parameters)) then
            if (size(parameters) /= n .or. .not. all(ieee_is_finite(parameters))) then
                call construction_error(err, "loft", 1232, "Loft parameters need one finite value per section.", &
                    "Supply one parameter per section or omit the list for uniform spacing.", detail)
                return
            end if
            if (any(parameters(2:) <= parameters(:n - 1))) then
                call construction_error(err, "loft", 1233, "Loft parameters must be strictly increasing.", &
                    "Remove duplicate parameters and order the sections along the loft direction.", detail)
                return
            end if
            t = parameters
        else
            allocate(t(n))
            do concurrent (integer :: i = 1:n)
                t(i) = real(i - 1, rk) / real(n - 1, rk)
            end do
        end if
    end subroutine prepare_loft

    pure subroutine axis_map_error(err, detail)
        type(debug), intent(out) :: err
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, "loft", 1234, "The axis maps do not fit the loft sections.", &
            "Supply one signed axis per curve or a pair of signed axes per surface.", detail)
    end subroutine axis_map_error

    pure subroutine empty_section_error(err, detail)
        type(debug), intent(out) :: err
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, "loft", 1235, "A loft section has no valid control net.", &
            "Construct each section before lofting.", detail)
    end subroutine empty_section_error

    pure subroutine section_dimension_error(err, detail)
        type(debug), intent(out) :: err
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, "loft", 1236, "Loft sections have different coordinate dimensions.", &
            "Use the same number of coordinates per control point in every section.", detail)
    end subroutine section_dimension_error

    pure subroutine section_space_error(err, detail)
        type(debug), intent(out) :: err
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, "loft", 1237, "The sections do not share a compatible spline space.", &
            "Use the same parameter wrapping and match degrees, knots and control counts or enable section matching.", &
            detail)
    end subroutine section_space_error

    pure subroutine start_loft(xc, sections, n, dim, data, err, detail)
        real(rk), intent(in) :: xc(:, :)
        integer, intent(in) :: sections
        integer, intent(out) :: n, dim
        real(rk), allocatable, intent(out) :: data(:, :)
        type(debug), intent(inout) :: err
        character(:), allocatable, optional, intent(inout) :: detail
        integer :: stat

        call check_profile(xc, "loft", err, detail)
        if (.not. err%ok) return
        n = size(xc, 1)
        dim = size(xc, 2)
        if (n > huge(n) / max(sections, dim + 1)) then
            call construction_error(err, "loft", 1238, "The loft exceeds the representable control count.", &
                "Use fewer sections or simplify their control nets.", detail)
            return
        end if
        allocate(data(sections, n * (dim + 1)), stat = stat)
        if (stat /= 0) then
            call net_memory_error(err, "loft")
            if (present(detail)) detail = trim(err%get_message())
        end if
    end subroutine start_loft

    pure subroutine pack_section(data, section, xc, wc)
        real(rk), intent(inout) :: data(:, :)
        integer, intent(in) :: section
        real(rk), intent(in) :: xc(:, :), wc(:)
        integer :: i, d, stride
        real(rk) :: weight

        stride = size(xc, 2) + 1
        do i = 1, size(xc, 1)
            weight = 1
            if (size(wc) > 0) weight = wc(i)
            do d = 1, stride - 1
                data(section, (i - 1) * stride + d) = xc(i, d) * weight
            end do
            data(section, i * stride) = weight
        end do
    end subroutine pack_section

    pure subroutine solve_loft(t, p, data, n, dim, xc, wc, knot, err, detail)
        real(rk), contiguous, intent(in) :: t(:)
        integer, intent(in) :: p, n, dim
        real(rk), allocatable, intent(inout) :: data(:, :)
        real(rk), allocatable, intent(out) :: xc(:, :), wc(:), knot(:)
        type(debug), intent(inout) :: err
        character(:), allocatable, optional, intent(inout) :: detail
        real(rk), allocatable :: control(:, :)
        integer :: idx
        logical :: ok

        call interpolate_loft(t, p, data, knot, control, ok)
        if (.not. ok) then
            call construction_error(err, "loft", 1239, "The loft interpolation could not be solved accurately.", &
                "Improve parameter spacing, lower the degree or remove duplicate sections.", detail)
            return
        end if
        call allocate_net(n, size(t), dim, "loft", xc, wc, err)
        if (.not. err%ok) then
            if (present(detail)) detail = trim(err%get_message())
            return
        end if
        do concurrent (integer :: j = 1:size(t), i = 1:n)
            wc(i + (j - 1) * n) = control(j, i * (dim + 1))
        end do
        if (.not. all(ieee_is_finite(wc) .and. wc > 0)) then
            call construction_error(err, "loft", 1240, "Loft interpolation produced an invalid homogeneous weight.", &
                "Use degree one or vary the section weights more gradually.", detail)
            return
        end if
        do concurrent (integer :: j = 1:size(t), i = 1:n, d = 1:dim) local(idx)
            idx = i + (j - 1) * n
            xc(idx, d) = control(j, (i - 1) * (dim + 1) + d) / wc(idx)
        end do
    end subroutine solve_loft

    pure subroutine loft_curve_net(sections, t, p, result, detail)
        type(nurbs_curve), intent(in) :: sections(:)
        real(rk), contiguous, intent(in) :: t(:)
        integer, intent(in) :: p
        type(nurbs_surface), intent(out) :: result
        character(:), allocatable, optional, intent(inout) :: detail
        real(rk), allocatable :: xc(:, :), data(:, :), controls(:, :), weights(:), knots(:)
        real(rk), allocatable :: knot(:)
        integer :: i, n, dim, degree
        logical :: wrap

        do i = 1, size(sections)
            if (.not. sections(i)%err%ok) then
                call section_error(result%err, sections(i)%err, i, detail)
                return
            end if
            xc = sections(i)%control_points()
            if (i == 1) then
                call start_loft(xc, size(t), n, dim, data, result%err, detail)
                if (.not. result%err%ok) return
                knot = sections(i)%knots()
                degree = sections(i)%degree()
                wrap = sections(i)%parameter_wrapping()
            else
                if (size(xc, 2) /= dim) then
                    call section_dimension_error(result%err, detail)
                    return
                end if
                if (size(xc, 1) /= n .or. sections(i)%degree() /= degree .or. (sections(i)%parameter_wrapping() .neqv. &
                    wrap) .or. .not. same_knot_vector(sections(i)%knots(), knot)) then
                    call section_space_error(result%err, detail)
                    return
                end if
            end if
            call pack_section(data, i, xc, sections(i)%stored_weights())
        end do
        call solve_loft(t, p, data, n, dim, controls, weights, knots, result%err, detail)
        if (.not. result%err%ok) return
        call result%define(knot, knots, controls, weights, [degree, p], wrap_parameters = [wrap, .false.])
        if (present(detail) .and. .not. result%err%ok) detail = trim(result%err%get_message())
    end subroutine loft_curve_net

    !> Interpolate compatible NURBS surface sections by a NURBS volume.
    !! Section knot vectors, degrees, control counts and coordinate dimensions
    !! must match, with directional knot values compared by
    !! `same_knot_vector`. Parameters must be finite and strictly increasing.
    !! The default loft degree is `min(3,number_of_sections-1)`.
    !! Interpolation is performed independently for every homogeneous
    !! control-net coordinate, including the weight. Identical section knots
    !! yield section-geometry interpolation to the accepted solve residual. If
    !! knots differ within tolerance, the first surface's knots are retained and
    !! only homogeneous control-data reproduction is asserted.
    !! For each flattened source control index \(i\), the routine solves
    !! \(A\mathbf Q_i=\mathbf H_i\), where
    !! \(A_{\ell j}=N_{j,q}(t_\ell)\).
    !!
    !! Uses the averaged open knot vector and global interpolation construction
    !! of Piegl and Tiller, *The NURBS Book*, 2nd ed., Section 9.2.1. The result
    !! is rejected if the solve residual exceeds the criterion documented by
    !! `interpolate_loft` or any interpolated weight is nonpositive/nonfinite.

    pure subroutine loft_surface_net(sections, t, p, result, detail)
        type(nurbs_surface), intent(in) :: sections(:)
        real(rk), contiguous, intent(in) :: t(:)
        integer, intent(in) :: p
        type(nurbs_volume), intent(out) :: result
        character(:), allocatable, optional, intent(inout) :: detail
        real(rk), allocatable :: xc(:, :), data(:, :), controls(:, :), weights(:), knots(:)
        real(rk), allocatable :: knot1(:), knot2(:)
        integer :: i, n, dim, degree(2), nc(2)
        logical :: wrap(2)

        do i = 1, size(sections)
            if (.not. sections(i)%err%ok) then
                call section_error(result%err, sections(i)%err, i, detail)
                return
            end if
            xc = sections(i)%control_points()
            if (i == 1) then
                call start_loft(xc, size(t), n, dim, data, result%err, detail)
                if (.not. result%err%ok) return
                knot1 = sections(i)%knots(1)
                knot2 = sections(i)%knots(2)
                degree = sections(i)%degree()
                nc = sections(i)%control_count()
                wrap = [sections(i)%parameter_wrapping(1), sections(i)%parameter_wrapping(2)]
            else
                if (size(xc, 2) /= dim) then
                    call section_dimension_error(result%err, detail)
                    return
                end if
                if (size(xc, 1) /= n .or. any(sections(i)%degree() /= degree) .or. any(sections(i)%control_count() /= &
                    nc) .or. (sections(i)%parameter_wrapping(1) .neqv. wrap(1)) .or. &
                    (sections(i)%parameter_wrapping(2) .neqv. wrap(2)) .or. &
                    .not. same_knot_vector(sections(i)%knots(1), knot1) .or. &
                    .not. same_knot_vector(sections(i)%knots(2), knot2)) then
                    call section_space_error(result%err, detail)
                    return
                end if
            end if
            call pack_section(data, i, xc, sections(i)%stored_weights())
        end do
        call solve_loft(t, p, data, n, dim, controls, weights, knots, result%err, detail)
        if (.not. result%err%ok) return
        call result%define(knot1, knot2, knots, controls, weights, [degree, p], wrap_parameters = [wrap, .false.])
        if (present(detail) .and. .not. result%err%ok) detail = trim(result%err%get_message())
    end subroutine loft_surface_net

    !> Compare same-shaped knot vectors with a scale-free numerical tolerance.
    !! For the combined knot-span width
    !! \(h=\max(\max U-\min U,\max V-\min V)\), entry \(i\) is accepted when
    !!
    !! \[
    !! |U_i-V_i|\le64\max\{
    !! \operatorname{ulp}(U_i),\operatorname{ulp}(V_i),
    !! \epsilon_{\rm mach}h\}.
    !! \]
    !!
    !! This is a numerical compatibility test, not exact knot identity. It is
    !! invariant under uniform rescaling of the parameter domain and accounts
    !! for representable spacing when the domain has a large origin.
    pure logical function same_knot_vector(knot_a, knot_b) result(same)
        real(rk), intent(in), contiguous :: knot_a(:), knot_b(:)
        real(rk) :: knot_scale, knot_tol, ulp_a, ulp_b
        integer :: i

        same = .false.
        if (size(knot_a) /= size(knot_b)) return
        if (size(knot_a) == 0) then
            same = .true.
            return
        end if
        if (.not. all(ieee_is_finite(knot_a)) .or. .not. all(ieee_is_finite(knot_b))) return
        knot_scale = max(maxval(knot_a) - minval(knot_a), maxval(knot_b) - minval(knot_b))
        do i = 1, size(knot_a)
            ulp_a = abs(knot_a(i) - nearest(knot_a(i), merge(-1.0_rk, 1.0_rk, knot_a(i) > 0.0_rk)))
            ulp_b = abs(knot_b(i) - nearest(knot_b(i), merge(-1.0_rk, 1.0_rk, knot_b(i) > 0.0_rk)))
            knot_tol = 64.0_rk * max(ulp_a, ulp_b, epsilon(1.0_rk) * knot_scale)
            if (abs(knot_a(i) - knot_b(i)) > knot_tol) return
        end do
        same = .true.
    end function same_knot_vector

    !> Interpolate homogeneous section data with an averaged open knot vector.
    !! Uses global B-spline interpolation from Piegl and Tiller, The NURBS Book,
    !! 2nd edition, Section 9.2.1. For zero-based section parameters
    !! \(t_0<\cdots<t_n\) and degree \(q\), each endpoint is repeated \(q+1\)
    !! times and the internal knots are
    !!
    !! \[
    !! U_{j+q}=\frac1q\sum_{i=j}^{j+q-1}t_i,
    !! \qquad j=1,\ldots,n-q.
    !! \]
    !!
    !! The square collocation system is solved by [[solve]]. `ok` is true only
    !! for a finite solution whose maximum componentwise interpolation residual
    !! satisfies
    !!
    !! \[
    !! r_{\max}\le4096\,\epsilon_{rk}(n+1)
    !! \max\!\left(1,\max_{\ell,c}|H_{\ell c}|\right).
    !! \]
    pure subroutine interpolate_loft(parameters, degree, data, knot, control, ok)
        real(rk), intent(in), contiguous :: parameters(:)
        real(rk), allocatable, intent(inout) :: data(:, :)
        integer, intent(in) :: degree
        real(rk), allocatable, intent(out) :: knot(:), control(:, :)
        logical, intent(out) :: ok
        real(rk), allocatable :: collocation(:, :)
        real(rk) :: residual, data_scale, fitted_value
        integer :: nsection, section, j, column, first, last

        ok = .false.
        nsection = size(parameters)
        if (degree == 1) then
            knot = [parameters(1), parameters, parameters(nsection)]
            ok = all(ieee_is_finite(data))
            call move_alloc(data, control)
            return
        end if
        allocate(knot(nsection + degree + 1))
        knot(1:degree + 1) = parameters(1)
        do j = 1, nsection - degree - 1
            knot(degree + 1 + j) = sum(parameters(j + 1:j + degree)) / real(degree, rk)
        end do
        knot(nsection + 1:) = parameters(nsection)

        allocate(collocation(nsection, nsection))
        do section = 1, nsection
            collocation(section, :) = basis_bspline(parameters(section), knot, nsection, degree)
        end do
        control = solve(collocation, data)
        if (size(control, 1) /= nsection .or. size(control, 2) /= size(data, 2)) return
        if (.not. all(ieee_is_finite(control))) return

        ! Evaluate the same residual over the nonzero basis support of each row.
        residual = 0.0_rk
        do section = 1, nsection
            first = findloc(collocation(section, :) /= 0, .true., dim = 1)
            if (first == 0) return
            last = findloc(collocation(section, :) /= 0, .true., dim = 1, back = .true.)
            do column = 1, size(data, 2)
                fitted_value = dot_product(collocation(section, first:last), control(first:last, column))
                residual = max(residual, abs(fitted_value - data(section, column)))
            end do
        end do
        data_scale = max(1.0_rk, maxval(abs(data)))
        ok = residual <= 4096.0_rk * epsilon(1.0_rk) * real(nsection, rk) * data_scale
    end subroutine interpolate_loft

    !> Loft through section copies after aligning their axes and matching their spline spaces.
    !! Signed axes explicitly define correspondence. The first oriented section sets the domains.
    !! Compatible exterior knots are preserved; automatic degree/knot matching accepts clamped sections.

    pure subroutine loft_curves_checked(sections, parameters, degree, match, axes, result, detail)
        type(nurbs_curve), intent(in) :: sections(:)
        logical, optional, intent(in) :: match
        logical :: align
        real(rk), optional, contiguous, intent(in) :: parameters(:)
        integer, optional, intent(in) :: degree, axes(:)
        type(nurbs_surface), intent(out) :: result
        character(:), allocatable, optional, intent(out) :: detail
        type(nurbs_curve), allocatable :: work(:)
        real(rk), allocatable :: knot(:), t(:)
        real(rk) :: a, b
        integer :: i, p, n, loft_degree

        call prepare_loft(size(sections), parameters, degree, t, loft_degree, result%err, detail)
        if (.not. result%err%ok) return
        align = .false.
        if (present(match)) align = match
        if (.not. align .and. .not. present(axes)) then
            call loft_curve_net(sections, t, loft_degree, result, detail)
            return
        end if
        if (present(axes)) then
            if (size(axes) /= size(sections)) then
                call axis_map_error(result%err, detail)
                return
            end if
        end if
        allocate(work(size(sections)))
        do i = 1, size(work)
            if (.not. sections(i)%err%ok) then
                call section_error(result%err, sections(i)%err, i, detail)
                return
            end if
            if (sections(i)%coordinate_count() == 0) then
                call empty_section_error(result%err, detail)
                return
            end if
            if (present(axes)) then
                work(i) = sections(i)%reparameterize([axes(i)])
            else
                ! Copy only geometry, without any cached samples or connectivity.
                work(i) = sections(i)%reparameterize([1])
            end if
            if (.not. work(i)%err%ok) then
                call section_error(result%err, work(i)%err, i, detail)
                return
            end if
        end do
        if (align) then
            p = work(1)%degree()
            n = work(1)%control_count()
            knot = work(1)%knots()
            a = knot(p + 1)
            b = knot(n + 1)
            call match_curve_space(work, a, b, result%err, detail, "loft")
            if (.not. result%err%ok) return
        end if
        call loft_curve_net(work, t, loft_degree, result, detail)
    end subroutine loft_curves_checked

    !> Loft through section copies after aligning their axes and matching their spline spaces.
    !! Signed axes explicitly define correspondence. The first oriented section sets the domains.
    !! Compatible exterior knots are preserved; automatic degree/knot matching accepts clamped sections.

    pure subroutine loft_surfaces_checked(sections, parameters, degree, match, axes, result, detail)
        type(nurbs_surface), intent(in) :: sections(:)
        logical, optional, intent(in) :: match
        logical :: align
        real(rk), optional, contiguous, intent(in) :: parameters(:)
        integer, optional, intent(in) :: degree, axes(:, :)
        type(nurbs_volume), intent(out) :: result
        character(:), allocatable, optional, intent(out) :: detail
        type(nurbs_surface), allocatable, target :: work(:)
        real(rk), allocatable :: knot(:), t(:)
        real(rk) :: a, b
        integer :: i, p, n, loft_degree, axis

        call prepare_loft(size(sections), parameters, degree, t, loft_degree, result%err, detail)
        if (.not. result%err%ok) return
        align = .false.
        if (present(match)) align = match
        if (.not. align .and. .not. present(axes)) then
            call loft_surface_net(sections, t, loft_degree, result, detail)
            return
        end if
        if (present(axes)) then
            if (any(shape(axes) /= [2, size(sections)])) then
                call axis_map_error(result%err, detail)
                return
            end if
        end if
        allocate(work(size(sections)))
        do i = 1, size(work)
            if (.not. sections(i)%err%ok) then
                call section_error(result%err, sections(i)%err, i, detail)
                return
            end if
            if (sections(i)%coordinate_count() == 0) then
                call empty_section_error(result%err, detail)
                return
            end if
            if (present(axes)) then
                work(i) = sections(i)%reparameterize(axes(:, i))
            else
                ! Copy only geometry, without any cached samples or connectivity.
                work(i) = sections(i)%reparameterize([1, 2])
            end if
            if (.not. work(i)%err%ok) then
                call section_error(result%err, work(i)%err, i, detail)
                return
            end if
        end do
        if (align) then
            do axis = 1, 2
                p = work(1)%degree(axis)
                n = work(1)%control_count(axis)
                knot = work(1)%knots(axis)
                a = knot(p + 1)
                b = knot(n + 1)
                call match_face_space(work, [(axis, i = 1, size(work))], a, b, result%err, detail, "loft")
                if (.not. result%err%ok) return
            end do
        end if
        call loft_surface_net(work, t, loft_degree, result, detail)
    end subroutine loft_surfaces_checked

    pure subroutine exterior_knot_error(err, location, detail)
        type(debug), intent(out) :: err
        character(*), intent(in) :: location
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, location, 1241, "Incompatible exterior knots or end multiplicities.", &
            "Clamp the sections or make their exterior knots and end multiplicities agree.", detail)
    end subroutine exterior_knot_error

    pure subroutine match_curve_space(work, a, b, err, detail, location, sources)
        integer, optional, intent(in) :: sources(:)
        character(*), intent(in) :: location
        type(nurbs_curve), intent(inout) :: work(:)
        real(rk), intent(in) :: a, b
        type(debug), intent(inout) :: err
        character(:), allocatable, optional, intent(inout) :: detail
        real(rk), allocatable :: knot(:), common(:), inserted(:)
        integer, allocatable :: copies(:)
        integer :: i, p, n, target
        real(rk) :: tolerance

        tolerance = huge(a)
        target = maxval(work%degree())
        do i = 1, size(work)
            p = work(i)%degree()
            n = work(i)%control_count()
            knot = work(i)%knots()
            if (max(abs(knot(p + 1) - a), abs(knot(n + 1) - b)) > 0.0_rk) then
                work(i) = work(i)%reparameterize(a, b)
                if (.not. work(i)%err%ok) then
                    call section_error(err, work(i)%err, i, detail, sources)
                    return
                end if
            end if
            if (target > p) then
                call work(i)%elevate_degree(target - p)
                if (.not. work(i)%err%ok) then
                    call section_error(err, work(i)%err, i, detail, sources)
                    return
                end if
            end if
            knot = work(i)%knots()
            tolerance = min(tolerance, matching_knot_tolerance(knot))
        end do
        common = work(1)%knots()
        do i = 2, size(work)
            knot = work(i)%knots()
            call merge_knot_spaces(common, knot, tolerance)
        end do
        do i = 1, size(work)
            knot = work(i)%knots()
            call missing_knots(knot, common, tolerance, inserted, copies)
            if (size(inserted) == 0) cycle
            if (any(inserted <= a) .or. any(inserted >= b)) then
                call exterior_knot_error(err, location, detail)
                return
            end if
            call work(i)%insert_knots(inserted, copies)
            if (.not. work(i)%err%ok) then
                call section_error(err, work(i)%err, i, detail, sources)
                return
            end if
        end do
    end subroutine match_curve_space

    pure subroutine match_face_space(work, directions, a, b, err, detail, location, sources)
        integer, optional, intent(in) :: sources(:)
        character(*), intent(in) :: location
        type(nurbs_surface), intent(inout) :: work(:)
        integer, intent(in) :: directions(:)
        real(rk), intent(in) :: a, b
        type(debug), intent(inout) :: err
        character(:), allocatable, optional, intent(inout) :: detail
        real(rk), allocatable :: knot(:), common(:), inserted(:)
        integer, allocatable :: copies(:)
        integer :: i, p, n, axis, target
        real(rk) :: tolerance

        tolerance = huge(a)
        target = 0
        do i = 1, size(work)
            axis = directions(i)
            if (axis /= 0) target = max(target, work(i)%degree(axis))
        end do
        do i = 1, size(work)
            axis = directions(i)
            if (axis == 0) cycle
            p = work(i)%degree(axis)
            n = work(i)%control_count(axis)
            knot = work(i)%knots(axis)
            if (max(abs(knot(p + 1) - a), abs(knot(n + 1) - b)) > 0.0_rk) then
                work(i) = work(i)%reparameterize(axis, a, b)
                if (.not. work(i)%err%ok) then
                    call section_error(err, work(i)%err, i, detail, sources)
                    return
                end if
            end if
            if (target > p) then
                call work(i)%elevate_degree(axis, target - p)
                if (.not. work(i)%err%ok) then
                    call section_error(err, work(i)%err, i, detail, sources)
                    return
                end if
            end if
            knot = work(i)%knots(axis)
            tolerance = min(tolerance, matching_knot_tolerance(knot))
        end do
        allocate(common(0))
        do i = 1, size(work)
            axis = directions(i)
            if (axis == 0) cycle
            knot = work(i)%knots(axis)
            call merge_knot_spaces(common, knot, tolerance)
        end do
        do i = 1, size(work)
            axis = directions(i)
            if (axis == 0) cycle
            knot = work(i)%knots(axis)
            call missing_knots(knot, common, tolerance, inserted, copies)
            if (size(inserted) == 0) cycle
            if (any(inserted <= a) .or. any(inserted >= b)) then
                call exterior_knot_error(err, location, detail)
                return
            end if
            call work(i)%insert_knots(axis, inserted, copies)
            if (.not. work(i)%err%ok) then
                call section_error(err, work(i)%err, i, detail, sources)
                return
            end if
        end do
    end subroutine match_face_space

    pure subroutine fill_matched_curves(boundaries, output, error, auto_arrange, anchor, side_sources, side_axes, match)
        type(nurbs_curve), intent(in) :: boundaries(:)
        type(nurbs_surface), intent(out) :: output
        character(:), allocatable, intent(out) :: error
        logical, optional, intent(in) :: auto_arrange, match
        logical :: align
        integer, optional, intent(in) :: anchor
        integer, optional, intent(out) :: side_sources(:), side_axes(:, :)
        type(nurbs_curve) :: work(4)
        real(rk), allocatable :: corners(:, :, :), knots(:)
        integer :: i, p, n, ndim, sources(4), axes(1, 4)

        error = ""
        align = .true.
        if (present(match)) align = match
        if (present(side_sources)) side_sources = 0
        if (present(side_axes)) side_axes = 0
        if (size(boundaries) /= 4) then
            call fill_count_error(output%err, "fill", error)
            return
        end if
        do i = 1, 4
            if (.not. boundaries(i)%is_valid()) then
                call invalid_boundary(output%err, boundaries(i)%err, i, "fill", error)
                return
            end if
            ndim = boundaries(i)%coordinate_count()
            if (i == 1) allocate(corners(ndim, 2, 4))
            if (ndim /= size(corners, 1) .or. ndim < 2) then
                call fill_dimension_error(output%err, "fill", error)
                return
            end if
            p = boundaries(i)%degree()
            n = boundaries(i)%control_count()
            knots = boundaries(i)%knots()
            if (.not. fill_clamped(knots, n, p) .or. boundaries(i)%parameter_wrapping()) then
                call unclamped_boundary(output%err, "fill", error)
                return
            end if
            corners(:, 1, i) = boundaries(i)%control_points(1)
            corners(:, 2, i) = boundaries(i)%control_points(n)
        end do
        call arrange_boundaries(corners, auto_arrange, anchor, sources, axes, side_sources, side_axes, output%err)
        if (.not. output%err%ok) then
            error = trim(output%err%get_message())
            return
        end if
        do i = 1, 4
            work(i) = boundaries(sources(i))%reparameterize(axes(:, i))
            if (.not. work(i)%err%ok) then
                call section_error(output%err, work(i)%err, sources(i), error)
                return
            end if
        end do
        if (align) then
            do i = 1, 4, 2
                call match_curve_space(work(i:i + 1), 0.0_rk, 1.0_rk, output%err, error, "fill", sources(i:i + 1))
                if (.not. output%err%ok) return
            end do
        end if
        call fill_surface(output, work, error)
        if (.not. output%err%ok .and. len(error) == 0) error = trim(output%err%get_message())
    end subroutine fill_matched_curves

    pure subroutine fill_matched_surfaces(boundaries, output, error, auto_arrange, anchor, side_sources, side_axes, &
        match)
        type(nurbs_surface), intent(in) :: boundaries(:)
        type(nurbs_volume), intent(out) :: output
        character(:), allocatable, intent(out) :: error
        logical, optional, intent(in) :: auto_arrange, match
        logical :: align
        integer, optional, intent(in) :: anchor
        integer, optional, intent(out) :: side_sources(:), side_axes(:, :)
        type(nurbs_surface) :: work(6)
        real(rk), allocatable :: corners(:, :, :), knots(:)
        integer :: i, d, p, n, nu, nv, ndim, sources(6), axes(2, 6), local_axis(6), normal

        error = ""
        align = .true.
        if (present(match)) align = match
        if (present(side_sources)) side_sources = 0
        if (present(side_axes)) side_axes = 0
        if (size(boundaries) /= 6) then
            call fill_count_error(output%err, "fill", error)
            return
        end if
        do i = 1, 6
            if (.not. boundaries(i)%is_valid()) then
                call invalid_boundary(output%err, boundaries(i)%err, i, "fill", error)
                return
            end if
            ndim = boundaries(i)%coordinate_count()
            if (i == 1) allocate(corners(ndim, 4, 6))
            if (ndim /= size(corners, 1) .or. ndim < 3) then
                call fill_dimension_error(output%err, "fill", error)
                return
            end if
            do d = 1, 2
                p = boundaries(i)%degree(d)
                n = boundaries(i)%control_count(d)
                knots = boundaries(i)%knots(d)
                if (.not. fill_clamped(knots, n, p) .or. boundaries(i)%parameter_wrapping(d)) then
                    call unclamped_boundary(output%err, "fill", error)
                    return
                end if
            end do
            nu = boundaries(i)%control_count(1)
            nv = boundaries(i)%control_count(2)
            corners(:, 1, i) = boundaries(i)%control_points(1)
            corners(:, 2, i) = boundaries(i)%control_points(nu)
            corners(:, 3, i) = boundaries(i)%control_points(1 + nu * (nv - 1))
            corners(:, 4, i) = boundaries(i)%control_points(nu * nv)
        end do
        call arrange_boundaries(corners, auto_arrange, anchor, sources, axes, side_sources, side_axes, output%err)
        if (.not. output%err%ok) then
            error = trim(output%err%get_message())
            return
        end if
        do i = 1, 6
            work(i) = boundaries(sources(i))%reparameterize(axes(:, i))
            if (.not. work(i)%err%ok) then
                call section_error(output%err, work(i)%err, sources(i), error)
                return
            end if
        end do
        if (align) then
            do d = 1, 3
                do i = 1, 6
                    normal = (i + 1) / 2
                    local_axis(i) = 0
                    if (d < normal) local_axis(i) = d
                    if (d > normal) local_axis(i) = d - 1
                end do
                call match_face_space(work, local_axis, 0.0_rk, 1.0_rk, output%err, error, "fill", sources)
                if (.not. output%err%ok) return
            end do
        end if
        call fill_volume(output, work, error)
        if (.not. output%err%ok .and. len(error) == 0) error = trim(output%err%get_message())
    end subroutine fill_matched_surfaces

    pure logical function fill_clamped(knots, n, p) result(ok)
        integer, intent(in) :: n, p
        real(rk), intent(in) :: knots(:)
        ok = p >= 1 .and. n > p .and. size(knots) == n + p + 1
        if (ok) ok = all(knots(:p + 1) == knots(p + 1)) .and. all(knots(n + 1:) == knots(n + 1)) .and. &
            knots(p + 1) < knots(n + 1)
    end function fill_clamped

    pure subroutine arrange_boundaries(corners, auto_arrange, anchor, sources, axes, side_sources, side_axes, err)
        real(rk), intent(in) :: corners(:, :, :)
        logical, optional, intent(in) :: auto_arrange
        integer, optional, intent(in) :: anchor
        integer, intent(out) :: sources(:), axes(:, :)
        integer, optional, intent(inout) :: side_sources(:), side_axes(:, :)
        type(debug), intent(out) :: err
        real(rk) :: span
        integer :: first, i, d, rank, nside
        logical :: automatic

        rank = size(axes, 1) + 1
        nside = size(sources)
        first = 1
        if (present(anchor)) first = anchor
        automatic = .true.
        if (present(auto_arrange)) automatic = auto_arrange
        if (first < 1 .or. first > nside .or. (.not. automatic .and. first /= 1)) then
            call construction_error(err, "fill", 1259, "The U min boundary index is invalid for this ordering.", &
                "Select an input boundary in automatic mode or use the first boundary in ordered mode.")
            return
        end if
        if (present(side_sources)) then
            if (size(side_sources) < nside) then
                call construction_error(err, "fill", 1260, "The side-source output is too small.", &
                    "Reserve one entry per input boundary.")
                return
            end if
        end if
        if (present(side_axes)) then
            if (any(shape(side_axes) < shape(axes))) then
                call construction_error(err, "fill", 1261, "The side-axis output is too small.", &
                    "Reserve one column per input and one row per local parameter direction.")
                return
            end if
        end if
        if (automatic) then
            call match_boundary_corners(corners, first, 0.0_rk, sources, axes, err)
            if (.not. err%ok) then
                span = 0.0_rk
                do d = 1, size(corners, 1)
                    span = max(span, maxval(corners(d, :, :)) - minval(corners(d, :, :)))
                end do
                call match_boundary_corners(corners, first, 256 * epsilon(span) * span, sources, axes, err)
                if (.not. err%ok) return
            end if
        else
            sources = [(i, i = 1, nside)]
            do i = 1, nside
                axes(:, i) = [(d, d = 1, rank - 1)]
            end do
        end if
        if (present(side_sources)) side_sources(:nside) = sources
        if (present(side_axes)) side_axes(:rank - 1, :nside) = axes
    end subroutine arrange_boundaries

    pure subroutine match_boundary_corners(corners, first, tol, sources, axes, err)
        real(rk), intent(in) :: corners(:, :, :), tol
        integer, intent(in) :: first
        integer, intent(out) :: sources(:), axes(:, :)
        type(debug), intent(out) :: err
        real(rk) :: vertices(size(corners, 1), 2 * size(corners, 2))
        integer :: ids(size(corners, 2), size(sources)), codes(2 * size(corners, 2))
        logical :: shared(size(corners, 2)), wanted(size(corners, 2)), used(2 * size(corners, 2))
        integer :: rank, nside, nlocal, nvert, side, i, j, v, k, role, d, b, local, code, corner(0:size(corners, &
            2) - 1), delta, source

        rank = size(axes, 1) + 1
        nside = size(sources)
        nlocal = size(corners, 2)
        nvert = 0
        do side = 1, nside
            do i = 1, nlocal
                v = 0
                do j = 1, nvert
                    if (maxval(abs(corners(:, i, side) - vertices(:, j))) > tol) cycle
                    if (v /= 0) then
                        call construction_error(err, "fill", 1262, &
                            "Ambiguous boundary corners coincide within the matching tolerance.", &
                            "Separate the vertices or supply the boundaries in explicit min/max order.")
                        return
                    end if
                    v = j
                end do
                if (v == 0) then
                    if (nvert == size(vertices, 2)) then
                        call construction_error(err, "fill", 1263, "Boundary " // index_text(side) // &
                            " has a disconnected corner.", "Close the gap and include each side exactly once.")
                        return
                    end if
                    nvert = nvert + 1
                    vertices(:, nvert) = corners(:, i, side)
                    v = nvert
                end if
                if (any(ids(:i - 1, side) == v)) then
                    call construction_error(err, "fill", 1264, "Boundary " // index_text(side) // &
                        " has coincident corners. Its orientation is ambiguous.", &
                        "Use distinct endpoints or face corners to define each direction.")
                    return
                end if
                ids(i, side) = v
            end do
        end do
        if (nvert /= size(vertices, 2) .or. any([(count(ids == v) /= rank, v = 1, nvert)])) then
            call construction_error(err, "fill", 1265, &
                "A corner has the wrong number of incident boundaries. Check for missing or duplicate sides.", &
                "Check for a duplicated side or a missing connection.")
            return
        end if
        sources = 0
        sources(1) = first
        do side = 1, nside
            if (side == first) cycle
            do i = 1, nlocal
                shared(i) = any(ids(:, side) == ids(i, first))
            end do
            role = 0
            if (.not. any(shared)) role = 2
            do d = 1, rank - 1
                do b = 0, 1
                    do i = 1, nlocal
                        wanted(i) = ibits(i - 1, d - 1, 1) == b
                    end do
                    if (all(shared .eqv. wanted)) role = 2 * d + 1 + b
                end do
            end do
            if (role == 0) then
                call construction_error(err, "fill", 1266, &
                    "The boundaries do not form the sides of a single tensor-product patch.", &
                    "Choose the sides of one quadrilateral or one six-sided block.")
                return
            end if
            if (sources(role) /= 0) then
                call construction_error(err, "fill", 1267, "Multiple boundaries match the same side of the anchor.", &
                    "Select a single adjacent boundary for each side of the U min anchor.")
                return
            end if
            sources(role) = side
        end do
        used = .false.
        do v = 1, nvert
            code = 0
            do d = 1, rank
                if (any(ids(:, sources(2 * d - 1)) == v) .eqv. any(ids(:, sources(2 * d)) == v)) then
                    call construction_error(err, "fill", 1268, &
                        "The corner adjacency does not define a unique opposite side.", &
                        "Connect each vertex to one side of every opposite pair.")
                    return
                end if
                if (any(ids(:, sources(2 * d)) == v)) code = ibset(code, d - 1)
            end do
            if (used(1 + code)) then
                call construction_error(err, "fill", 1269, "Two corners map to the same patch corner.", &
                    "Use distinct corners with one boundary per parameter direction.")
                return
            end if
            used(1 + code) = .true.
            codes(v) = code
        end do
        do role = 1, nside
            source = sources(role)
            do i = 1, nlocal
                code = codes(ids(i, source))
                j = (role + 1) / 2 - 1
                local = ibits(code, 0, j) + ishft(ishft(code, -(j + 1)), j)
                corner(local) = i - 1
            end do
            do d = 1, rank - 1
                delta = ieor(corner(0), corner(2**(d - 1)))
                if (popcnt(delta) /= 1) then
                    call construction_error(err, "fill", 1270, &
                        "A boundary has inconsistent corner ordering along a shared edge.", &
                        "Check the order of the four corners on each face.")
                    return
                end if
                k = trailz(delta) + 1
                axes(d, role) = merge(-k, k, btest(corner(0), k - 1))
            end do
        end do
    end subroutine match_boundary_corners

    pure real(rk) function matching_knot_tolerance(knots) result(tolerance)
        real(rk), intent(in) :: knots(:)
        integer :: i

        tolerance = huge(tolerance)
        do i = 2, size(knots)
            if (knots(i) > knots(i - 1)) tolerance = min(tolerance, knots(i) - knots(i - 1))
        end do
        tolerance = tolerance * (16 * epsilon(tolerance))
    end function matching_knot_tolerance

    pure integer function knot_run(knots, i) result(n)
        real(rk), intent(in) :: knots(:)
        integer, intent(in) :: i
        n = 1
        do while (i + n <= size(knots))
            if (knots(i + n) /= knots(i)) exit
            n = n + 1
        end do
    end function knot_run

    pure subroutine merge_knot_spaces(common, knots, tolerance)
        real(rk), allocatable, intent(inout) :: common(:)
        real(rk), intent(in) :: knots(:), tolerance
        real(rk), allocatable :: merged(:)
        integer :: i, j, n, left, right, copies
        if (size(common) == size(knots)) then
            if (all(common == knots)) return
        end if
        allocate(merged(size(common) + size(knots)))
        i = 1
        j = 1
        n = 0
        do while (i <= size(common) .and. j <= size(knots))
            left = knot_run(common, i)
            right = knot_run(knots, j)
            if (abs(common(i) - knots(j)) <= tolerance) then
                copies = max(left, right)
                merged(n + 1:n + copies) = common(i)
                n = n + copies
                i = i + left
                j = j + right
            else if (common(i) < knots(j)) then
                merged(n + 1:n + left) = common(i)
                n = n + left
                i = i + left
            else
                merged(n + 1:n + right) = knots(j)
                n = n + right
                j = j + right
            end if
        end do
        if (i <= size(common)) then
            merged(n + 1:n + size(common) - i + 1) = common(i:)
            n = n + size(common) - i + 1
        end if
        if (j <= size(knots)) then
            merged(n + 1:n + size(knots) - j + 1) = knots(j:)
            n = n + size(knots) - j + 1
        end if
        common = merged(:n)
    end subroutine merge_knot_spaces

    pure subroutine missing_knots(knots, common, tolerance, values, copies)
        real(rk), intent(in) :: knots(:), common(:), tolerance
        real(rk), allocatable, intent(out) :: values(:)
        integer, allocatable, intent(out) :: copies(:)
        real(rk), allocatable :: missing(:)
        integer, allocatable :: counts(:)
        real(rk) :: value
        integer :: i, j, n, available, required
        if (size(common) == size(knots)) then
            if (all(common == knots)) then
                allocate(values(0), copies(0))
                return
            end if
        end if
        allocate(missing(size(common)), counts(size(common)))
        i = 1
        j = 1
        n = 0
        do while (j <= size(common))
            value = common(j)
            required = knot_run(common, j)
            available = 0
            if (i <= size(knots)) then
                if (abs(knots(i) - value) <= tolerance) then
                    value = knots(i)
                    available = knot_run(knots, i)
                    i = i + available
                end if
            end if
            if (required > available) then
                n = n + 1
                missing(n) = value
                counts(n) = required - available
            end if
            j = j + required
        end do
        values = missing(:n)
        copies = counts(:n)
    end subroutine missing_knots

    !> Carry a section along a smooth spine using minimum-twist transport, or a supplied fixed reference.
    !! The initial section orientation is retained. The optional origin is the point of the
    !! profile attached to the initial spine point. It defaults to that spine point.
    !! A positive absolute tolerance bounds the tested section displacements at three
    !! interior parameters of each accepted interval. This is a sampled approximation.

    pure subroutine sweep_follow_curve_checked(profile, spine, tolerance, origin, reference, surface, detail)
        type(nurbs_curve), intent(in) :: profile, spine
        real(rk), intent(in) :: tolerance
        real(rk), optional, intent(in) :: origin(:), reference(:)
        type(nurbs_surface), intent(out) :: surface
        character(:), allocatable, optional, intent(out) :: detail
        real(rk), allocatable :: controls(:, :), weights(:), knots(:)

        if (present(detail)) detail = ""
        if (.not. profile%err%ok) then
            surface%err = profile%err
            if (present(detail)) detail = trim(profile%err%get_message())
            return
        end if
        call follow_net(profile%control_points(), profile%stored_weights(), spine, tolerance, origin, reference, &
            controls, weights, knots, surface%err, detail)
        if (surface%err%ok) call surface%define(profile%knots(), knots, controls, weights, [profile%degree(), 1], &
            wrap_parameters = [profile%parameter_wrapping(), spine%parameter_wrapping()])
        if (present(detail) .and. .not. surface%err%ok) detail = trim(surface%err%get_message())
    end subroutine sweep_follow_curve_checked

    !> Carry a surface section along a smooth spine with the same frame and error metric as sweep_follow_curve.

    pure subroutine sweep_follow_surface_checked(profile, spine, tolerance, origin, reference, volume, detail)
        type(nurbs_surface), intent(in) :: profile
        type(nurbs_curve), intent(in) :: spine
        real(rk), intent(in) :: tolerance
        real(rk), optional, intent(in) :: origin(:), reference(:)
        type(nurbs_volume), intent(out) :: volume
        character(:), allocatable, optional, intent(out) :: detail
        real(rk), allocatable :: controls(:, :), weights(:), knots(:)

        if (present(detail)) detail = ""
        if (.not. profile%err%ok) then
            volume%err = profile%err
            if (present(detail)) detail = trim(profile%err%get_message())
            return
        end if
        call follow_net(profile%control_points(), profile%stored_weights(), spine, tolerance, origin, reference, &
            controls, weights, knots, volume%err, detail)
        if (volume%err%ok) call volume%define(profile%knots(1), profile%knots(2), knots, controls, weights, &
            [profile%degree(), 1], wrap_parameters = [profile%parameter_wrapping(1), profile%parameter_wrapping(2), &
            spine%parameter_wrapping()])
        if (present(detail) .and. .not. volume%err%ok) detail = trim(volume%err%get_message())
    end subroutine sweep_follow_surface_checked

    pure subroutine tangent_error(err, detail)
        type(debug), intent(out) :: err
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, "sweep", 1215, "The path has an undefined tangent.", &
            "Use a regular path with a nonzero first derivative.", detail)
    end subroutine tangent_error

    pure subroutine follow_frame(spine, t, side, up, frame, err, detail)
        character(:), allocatable, optional, intent(inout) :: detail
        type(nurbs_curve), intent(in) :: spine
        real(rk), intent(in) :: t
        real(rk), optional, intent(in) :: up(3)
        integer, intent(in) :: side
        real(rk), intent(out) :: frame(3, 4)
        type(debug), intent(inout) :: err
        real(rk), allocatable :: x(:), dx(:)
        real(rk) :: length

        x = spine%evaluate(t, side = side)
        dx = spine%evaluate(t, order = 1, side = side)
        frame = 0.0_rk
        frame(:size(x), 4) = x
        frame(:size(dx), 3) = dx
        length = norm2(frame(:, 3))
        if (.not. ieee_is_finite(length) .or. length <= 0.0_rk) then
            call tangent_error(err, detail)
            return
        end if
        frame(:, 3) = frame(:, 3) / length
        if (present(up)) then
            frame(:, 1) = frame_cross(up, frame(:, 3))
        else
            frame(:, 1) = 0.0_rk
            frame(minloc(abs(frame(:, 3)), dim = 1), 1) = 1.0_rk
            frame(:, 1) = frame_cross(frame(:, 1), frame(:, 3))
        end if
        length = norm2(frame(:, 1))
        if (length <= sqrt(epsilon(t))) then
            call construction_error(err, "sweep", 1216, "The reference direction is parallel to a path tangent.", &
                "Choose a nonparallel direction or use minimum twist.", detail)
            return
        end if
        frame(:, 1) = frame(:, 1) / length
        frame(:, 2) = frame_cross(frame(:, 3), frame(:, 1))
    end subroutine follow_frame

    pure subroutine follow_net(profile, weight, spine, tolerance, origin, reference, controls, weights, knots, err, &
        detail)
        character(:), allocatable, optional, intent(inout) :: detail
        real(rk), intent(in) :: profile(:, :), weight(:), tolerance
        type(nurbs_curve), intent(in) :: spine
        real(rk), optional, intent(in) :: origin(:), reference(:)
        real(rk), allocatable, intent(out) :: controls(:, :), weights(:), knots(:)
        type(debug), intent(inout) :: err
        real(rk), allocatable :: values(:), local(:, :), ts(:), frames(:, :, :)
        real(rk), allocatable :: up(:)
        real(rk) :: anchor(3), radius, left(3, 4), right(3, 4), last(3, 4)
        integer :: i, j, k, p, nc, n, np, first
        if (.not. spine%err%ok) then
            err = spine%err
            if (present(detail)) detail = trim(err%get_message())
            return
        end if
        call check_profile(profile, "sweep", err, detail)
        if (.not. err%ok) return
        call check_spine(spine%coordinate_count(), "sweep", err, detail)
        if (.not. err%ok) return
        if (.not. ieee_is_finite(tolerance) .or. tolerance <= 0) then
            call construction_error(err, "sweep", 1214, "The sweep tolerance must be positive and finite.", &
                "Set a positive absolute tolerance in model units.", detail)
            return
        end if
        p = spine%degree()
        nc = spine%control_count()
        values = spine%knots()
        if (p < 1) then
            call tangent_error(err, detail)
            return
        end if
        if (present(reference)) then
            if (size(reference) /= 3 .or. .not. all(ieee_is_finite(reference)) .or. all(reference == 0)) then
                call construction_error(err, "sweep", 1217, "The sweep reference direction is invalid.", &
                    "Supply three finite components with at least one nonzero value.", detail)
                return
            end if
            up = reference / maxval(abs(reference))
            up = up / norm2(up)
        end if
        call follow_frame(spine, values(p + 1), 1, up, left, err, detail)
        if (.not. err%ok) return
        anchor = left(:, 4)
        if (present(origin)) then
            if (size(origin) /= 3 .or. .not. all(ieee_is_finite(origin))) then
                call construction_error(err, "sweep", 1218, "The sweep attachment point is invalid.", &
                    "Supply three finite coordinates or omit the attachment to use the start of the path.", detail)
                return
            end if
            anchor = origin
        end if
        np = size(profile, 1)
        allocate(local(np, 3), source = 0.0_rk)
        local(:, :size(profile, 2)) = profile
        do j = 1, 3
            local(:, j) = local(:, j) - anchor(j)
        end do
        radius = maxval(norm2(local, dim = 2))
        local = matmul(local, left(:, :3))
        allocate(ts(16), frames(3, 4, 16))
        n = 1
        ts(n) = values(p + 1)
        frames(:, :, n) = left
        do i = p + 1, nc
            if (values(i + 1) <= values(i)) cycle
            if (n > 1) then
                last = frames(:, :, n)
                call follow_frame(spine, values(i), 1, up, left, err, detail)
                if (.not. err%ok) return
                if (norm2(left(:, 3) - last(:, 3)) > sqrt(epsilon(radius)) .or. norm2(left(:, 4) - last(:, &
                    4)) > 64.0_rk * epsilon(radius) * max(tiny(radius), norm2(left(:, 4)), radius)) then
                    call construction_error(err, "sweep", 1219, "The path has a discontinuous tangent or position.", &
                        "Split the path at the break or smooth the join.", detail)
                    return
                end if
                left(:, :3) = last(:, :3)
            end if
            call follow_frame(spine, values(i + 1), -1, up, right, err, detail)
            if (.not. err%ok) return
            call follow_interval(spine, up, radius, tolerance, values(i), values(i + 1), left, right, ts, frames, n, &
                err, detail)
            if (.not. err%ok) return
        end do
        if (spine%parameter_wrapping()) then
            if (norm2(frames(:, 3, n) - frames(:, 3, 1)) > sqrt(epsilon(radius)) .or. norm2(frames(:, 4, &
                n) - frames(:, 4, 1)) > 64.0_rk * epsilon(radius) * max(tiny(radius), norm2(frames(:, 4, 1)), &
                radius)) then
                call construction_error(err, "sweep", 1220, "The wrapped path has a discontinuous seam.", &
                    "Match the endpoint positions and tangent directions.", detail)
                return
            end if
            if (.not. present(reference)) then
                if (radius * norm2(frames(:, 1, n) - frames(:, 1, 1)) > max(tolerance, 64 * epsilon(radius) * &
                    radius)) then
                    call construction_error(err, "sweep", 1221, &
                        "Minimum twist has a rotational seam on this closed path.", &
                        "Supply a fixed reference direction.", detail)
                    return
                end if
                frames(:, :, n) = frames(:, :, 1)
            end if
        end if
        if (n > huge(n) / np .or. n > huge(n) - 2) then
            call construction_error(err, "sweep", 1222, &
                "The requested tolerance exceeds the representable control count.", &
                "Increase the tolerance or simplify the profile.", detail)
            return
        end if
        allocate(controls(np * n, 3), knots(n + 2))
        if (size(weight) > 0) then
            allocate(weights(np * n))
        else
            allocate(weights(np * n), source = 1.0_rk)
        end if
        do i = 1, n
            first = (i - 1) * np + 1
            controls(first:first + np - 1, :) = matmul(local, transpose(frames(:, :3, i)))
            do k = 1, 3
                controls(first:first + np - 1, k) = controls(first:first + np - 1, k) + frames(k, 4, i)
            end do
            if (size(weight) > 0) weights(first:first + np - 1) = weight
        end do
        knots = [ts(1), ts(:n), ts(n)]
    end subroutine follow_net

    pure subroutine transport_section(previous, current, ok)
        real(rk), intent(in) :: previous(3, 4)
        real(rk), intent(inout) :: current(3, 4)
        logical, intent(out) :: ok
        real(rk) :: axis(3), column(3), crossed(3), denominator

        denominator = 1.0_rk + dot_product(previous(:, 3), current(:, 3))
        ok = denominator > sqrt(epsilon(denominator))
        if (.not. ok) return
        axis = frame_cross(previous(:, 3), current(:, 3))
        column = previous(:, 1)
        crossed = frame_cross(axis, column)
        column = column + crossed + frame_cross(axis, crossed) / denominator
        column = column - dot_product(column, current(:, 3)) * current(:, 3)
        current(:, 1) = column / norm2(column)
        current(:, 2) = frame_cross(current(:, 3), current(:, 1))
    end subroutine transport_section

    recursive pure subroutine follow_interval(spine, up, radius, tolerance, a, b, left, right, ts, frames, n, err, &
        detail, known_t, known_frame)
        real(rk), optional, intent(in) :: known_t, known_frame(3, 4)
        character(:), allocatable, optional, intent(inout) :: detail
        type(nurbs_curve), intent(in) :: spine
        real(rk), optional, intent(in) :: up(3)
        real(rk), intent(in) :: radius, tolerance, a, b, left(3, 4), right(3, 4)
        real(rk), allocatable, intent(inout) :: ts(:), frames(:, :, :)
        integer, intent(inout) :: n
        type(debug), intent(inout) :: err
        real(rk) :: stations(3, 4, 0:4), diff(3, 4), f, error, mid, coarse(3, 4), start(3, 4)
        real(rk), allocatable :: next_ts(:), next_frames(:, :, :)
        integer :: j, capacity
        logical :: regular

        mid = a + (b - a) * 0.5_rk
        stations(:, :, 0) = left
        stations(:, :, 4) = right
        do j = 1, 3
            f = real(j, rk) * 0.25_rk
            ! Reuse a parent quarter point only at the identical parameter.
            ! Minimum-twist transport recomputes its orientation from the new left frame.
            if (j == 2 .and. present(known_t)) then
                if (known_t == mid) then
                    stations(:, :, j) = known_frame
                    cycle
                end if
            end if
            call follow_frame(spine, a + f * (b - a), 0, up, stations(:, :, j), err, detail)
            if (.not. err%ok) return
        end do
        error = 0.0_rk
        regular = .true.
        if (.not. present(up)) then
            do j = 1, 4
                call transport_section(stations(:, :, j - 1), stations(:, :, j), regular)
                if (.not. regular) exit
            end do
            if (regular) then
                coarse = right
                call transport_section(left, coarse, regular)
                if (regular) error = radius * norm2(coarse(:, :3) - stations(:, :3, 4))
            end if
        end if
        do j = 1, 3
            f = real(j, rk) * 0.25_rk
            diff = (stations(:, :, j) - left) - f * (stations(:, :, 4) - left)
            error = max(error, norm2(diff(:, 4)) + radius * norm2(diff(:, :3)))
        end do
        if (.not. regular .or. error > tolerance) then
            if (mid <= a .or. mid >= b) then
                call construction_error(err, "sweep", 1223, &
                    "The tangent or requested tolerance cannot be resolved at this precision.", &
                    "Increase the tolerance or smooth the path.", detail)
                return
            end if
            call follow_interval(spine, up, radius, tolerance, a, mid, left, stations(:, :, 2), ts, frames, n, err, &
                detail, a + 0.25_rk * (b - a), stations(:, :, 1))
            if (.not. err%ok) return
            start = frames(:, :, n)
            call follow_interval(spine, up, radius, tolerance, mid, b, start, right, ts, frames, n, err, detail, &
                a + 0.75_rk * (b - a), stations(:, :, 3))
            return
        end if
        if (n == size(ts)) then
            if (n >= huge(n) - n) then
                call construction_error(err, "sweep", 1224, &
                    "The requested tolerance exceeds the representable section count.", &
                    "Increase the tolerance or use a shorter path.", detail)
                return
            end if
            capacity = 2 * n
            allocate(next_ts(capacity), next_frames(3, 4, capacity))
            next_ts(:n) = ts
            next_frames(:, :, :n) = frames
            call move_alloc(next_ts, ts)
            call move_alloc(next_frames, frames)
        end if
        n = n + 1
        ts(n) = b
        frames(:, :, n) = stations(:, :, 4)
    end subroutine follow_interval

    !> One-based controls where consecutive straight Bezier spans meet at a turn.
    pure function corner_candidates(profile) result(corners)
        type(nurbs_curve), intent(in) :: profile
        integer, allocatable :: corners(:), indices(:)
        real(rk), allocatable :: points(:, :)
        real(rk) :: directions(3, 2), lengths(2), angle
        integer :: degree, spans, i, n, vertex

        call corner_layout(profile, degree, spans)
        allocate(indices(max(0, spans - 1)))
        n = 0
        if (spans > 1) then
            points = profile%control_points()
            do i = 1, spans - 1
                vertex = 1 + i * degree
                call corner_geometry(points, vertex, degree, directions, lengths, angle)
                if (angle <= 0.0_rk) cycle
                n = n + 1
                indices(n) = vertex
            end do
        end if
        corners = indices(:n)
    end function corner_candidates

    !> Round selected vertices of an open clamped Bezier chain. Its turns may lie in different planes.
    !! Trim points are ordered (coordinate, incoming/outgoing, input corner).
    pure subroutine fillet_corners_checked(profile, corners, radius, result, detail, trim_points)
        type(nurbs_curve), intent(in) :: profile
        integer, intent(in) :: corners(:)
        real(rk), intent(in) :: radius
        type(nurbs_curve), intent(out) :: result
        character(:), allocatable, optional, intent(out) :: detail
        real(rk), allocatable, optional, intent(out) :: trim_points(:, :, :)
        call modify_corners(profile, corners, radius, radius, .true., result, detail, trim_points)
    end subroutine fillet_corners_checked

    !> Bevel selected vertices in one pass, checking the combined setbacks on shared spans.
    pure subroutine chamfer_corners_checked(profile, corners, distance, result, detail, distance_out, trim_points)
        type(nurbs_curve), intent(in) :: profile
        integer, intent(in) :: corners(:)
        real(rk), intent(in) :: distance
        real(rk), optional, intent(in) :: distance_out
        type(nurbs_curve), intent(out) :: result
        character(:), allocatable, optional, intent(out) :: detail
        real(rk), allocatable, optional, intent(out) :: trim_points(:, :, :)
        real(rk) :: outgoing

        outgoing = distance
        if (present(distance_out)) outgoing = distance_out
        call modify_corners(profile, corners, distance, outgoing, .false., result, detail, trim_points)
    end subroutine chamfer_corners_checked

    pure subroutine corner_layout(profile, degree, spans)
        type(nurbs_curve), intent(in) :: profile
        integer, intent(out) :: degree, spans
        real(rk), allocatable :: knots(:)
        integer :: n, i, first, last, dim

        spans = 0
        degree = 0
        if (.not. profile%err%ok .or. .not. profile%is_valid()) return
        if (profile%parameter_wrapping()) return
        dim = profile%coordinate_count()
        if (dim < 2 .or. dim > 3) return
        degree = profile%degree()
        if (degree < 1) return
        n = profile%control_count()
        if (mod(n - 1, degree) /= 0) return
        knots = profile%knots()
        if (knots(1) < knots(degree + 1) .or. knots(n + 1) < knots(n + degree + 1)) return
        do i = 1, (n - 1) / degree
            first = i * degree + 2
            last = first + degree - 1
            if (knots(first - 1) >= knots(first) .or. knots(first) < knots(last)) return
        end do
        spans = (n - 1) / degree
    end subroutine corner_layout

    pure subroutine corner_geometry(points, vertex, degree, directions, lengths, angle)
        real(rk), intent(in) :: points(:, :)
        integer, intent(in) :: vertex, degree
        real(rk), intent(out) :: directions(3, 2), lengths(2), angle
        real(rk) :: chord(3), offset(3), projection, previous, tolerance, sine
        integer :: i, j, step, dim

        dim = size(points, 2)
        directions = 0.0_rk
        lengths = 0.0_rk
        angle = 0.0_rk
        do j = 1, 2
            step = 2 * j - 3
            chord = 0.0_rk
            chord(:dim) = points(vertex + step * degree, :) - points(vertex, :)
            lengths(j) = norm2(chord)
            if (.not. ieee_is_finite(lengths(j)) .or. lengths(j) <= 0.0_rk) return
            directions(:, j) = chord / lengths(j)
            tolerance = 64.0_rk * epsilon(angle) * lengths(j)
            previous = 0.0_rk
            offset = 0.0_rk
            do i = 1, degree - 1
                offset(:dim) = points(vertex + step * i, :) - points(vertex, :)
                projection = dot_product(offset, directions(:, j))
                if (norm2(offset - projection * directions(:, j)) > tolerance) return
                if (projection < previous - tolerance .or. projection > lengths(j) + tolerance) return
                previous = projection
            end do
        end do
        sine = norm2(frame_cross(directions(:, 1), directions(:, 2)))
        if (sine <= 64.0_rk * epsilon(angle)) return
        angle = atan2(sine, dot_product(directions(:, 1), directions(:, 2)))
    end subroutine corner_geometry

    pure subroutine modify_corners(profile, corners, incoming, outgoing, rounded, result, detail, trim_points)
        type(nurbs_curve), intent(in) :: profile
        integer, intent(in) :: corners(:)
        real(rk), intent(in) :: incoming, outgoing
        logical, intent(in) :: rounded
        type(nurbs_curve), intent(out) :: result
        character(:), allocatable, optional, intent(out) :: detail
        real(rk), allocatable, optional, intent(out) :: trim_points(:, :, :)
        integer, allocatable :: selected(:)
        real(rk), allocatable :: points(:, :), w(:), trimmed(:, :, :), setbacks(:, :), arc_weight(:), controls(:, :), &
            weights(:), knots(:)
        real(rk) :: directions(3, 2), lengths(2), angle, limit, tangent, unit(3)
        character(80) :: available
        character(14) :: operation
        integer :: degree, spans, p, dim, i, j, k, c, vertex, total, first, last, offset
        logical :: too_large

        if (present(detail)) detail = ""
        if (.not. profile%err%ok) then
            result%err = profile%err
            if (present(detail)) detail = trim(result%err%get_message())
            return
        end if
        operation = merge("fillet_corner ", "chamfer_corner", rounded)
        if (size(corners) == 0) then
            call construction_error(result%err, operation, 1242, "No corners were selected.", &
                "Select at least one interior span endpoint.", detail)
            return
        end if
        if (.not. all(ieee_is_finite([incoming, outgoing])) .or. min(incoming, outgoing) <= 0.0_rk) then
            call construction_error(result%err, operation, 1243, "Corner sizes must be finite and positive.", &
                "Use a positive radius or positive incoming and outgoing chamfer distances.", detail)
            return
        end if
        call corner_layout(profile, degree, spans)
        if (spans < 2) then
            call construction_error(result%err, operation, 1244, &
                "Choose an open, clamped curve of connected Bezier spans.", &
                "Use a chain with at least two Bezier spans and two or three coordinates per control.", detail)
            return
        end if
        points = profile%control_points()
        dim = size(points, 2)
        w = profile%stored_weights()
        if (size(w) == 0) then
            deallocate(w)
            allocate(w(size(points, 1)), source = 1.0_rk)
        end if
        allocate(selected(0:spans), source = 0)
        allocate(trimmed(dim, 2, size(corners)), setbacks(2, 0:spans), arc_weight(size(corners)))
        setbacks = 0.0_rk
        do c = 1, size(corners)
            vertex = corners(c)
            if (vertex <= 1 .or. vertex >= size(points, 1)) then
                call construction_error(result%err, operation, 1245, "Control " // index_text(vertex) // &
                    " is outside the interior of the profile.", "Choose an interior control index from the profile.", &
                    detail)
                return
            end if
            if (mod(vertex - 1, degree) /= 0) then
                call construction_error(result%err, operation, 1246, "Control " // index_text(vertex) // &
                    " is not a span endpoint.", "Choose a control where two Bezier spans meet.", detail)
                return
            end if
            j = (vertex - 1) / degree
            if (selected(j) /= 0) then
                call construction_error(result%err, operation, 1247, "Control " // index_text(vertex) // &
                    " was selected twice.", "List each corner only once.", detail)
                return
            end if
            call corner_geometry(points, vertex, degree, directions, lengths, angle)
            if (angle <= 0.0_rk) then
                call construction_error(result%err, operation, 1248, "Control " // index_text(vertex) // &
                    " must join two straight, noncollinear spans of positive length.", &
                    "Pick a turn between two straight spans of positive length.", detail)
                return
            end if
            selected(j) = c
            setbacks(:, j) = [incoming, outgoing]
            if (rounded) then
                tangent = tan(angle / 2)
                if (tangent <= 1.0_rk) then
                    too_large = incoming >= minval(lengths) * tangent
                else
                    too_large = incoming / tangent >= minval(lengths)
                end if
                if (too_large) then
                    write(available, "(g0.8)") minval(lengths) * tangent
                    call construction_error(result%err, operation, 1249, "At control " // index_text(vertex) // &
                        " the radius must be below " // trim(available) // ".", &
                        "Reduce the radius so both trim points lie inside the adjacent spans.", detail)
                    return
                end if
                setbacks(:, j) = incoming / tangent
                arc_weight(c) = sin(angle / 2)
            else if (any(setbacks(:, j) >= lengths)) then
                write(available, "(2(g0.7,1x))") lengths
                call construction_error(result%err, operation, 1250, "At control " // index_text(vertex) // &
                    " incoming and outgoing setbacks must be below " // trim(available) // ".", &
                    "Reduce each distance to less than the length of its adjacent span.", detail)
                return
            end if
            do k = 1, 2
                trimmed(:, k, c) = points(vertex, :) + setbacks(k, j) * directions(:dim, k)
                if (dot_product(trimmed(:, k, c) - points(vertex, :), directions(:dim, k)) <= 0.0_rk .or. &
                    dot_product(points(vertex + (2 * k - 3) * degree, :) - trimmed(:, k, c), directions(:dim, &
                    k)) <= 0.0_rk) then
                    call construction_error(result%err, operation, 1251, "The trim point at control " // &
                        index_text(vertex) // " is indistinguishable from an endpoint at this precision.", &
                        "Choose a size that leaves both trim points distinct from the endpoints.", detail)
                    return
                end if
            end do
        end do
        do j = 1, spans
            if (selected(j - 1) == 0 .or. selected(j) == 0) cycle
            first = 1 + (j - 1) * degree
            last = first + degree
            limit = norm2(points(last, :) - points(first, :))
            unit(:dim) = (points(last, :) - points(first, :)) / limit
            if (setbacks(2, j - 1) >= limit - setbacks(1, j) .or. dot_product(trimmed(:, 1, selected(j)) - trimmed(:, &
                2, selected(j - 1)), unit(:dim)) <= 0.0_rk) then
                write(available, "(g0.8)") limit
                call construction_error(result%err, operation, 1252, "The combined setbacks on span " // &
                    index_text(j) // " must be below " // trim(available) // ".", &
                    "Reduce the adjacent corner sizes to leave part of the shared span intact.", detail)
                return
            end if
        end do
        p = max(degree, merge(2, 1, rounded))
        if (spans > (huge(total) - p - 2) / p - size(corners)) then
            call net_size_error(result%err, operation, detail)
            return
        end if
        total = spans + size(corners)
        allocate(controls(total * p + 1, dim), weights(total * p + 1), knots((total + 1) * p + 2))
        offset = 1
        do j = 1, spans
            first = 1 + (j - 1) * degree
            last = first + degree
            if (selected(j - 1) == 0 .and. selected(j) == 0 .and. degree == p) then
                controls(offset:offset + p, :) = points(first:last, :)
                weights(offset:offset + p) = w(first:last)
            else
                controls(offset, :) = points(first, :)
                weights(offset) = w(first)
                controls(offset + p, :) = points(last, :)
                weights(offset + p) = w(last)
                if (selected(j - 1) > 0) then
                    controls(offset, :) = trimmed(:, 2, selected(j - 1))
                    weights(offset) = 1.0_rk
                end if
                if (selected(j) > 0) then
                    controls(offset + p, :) = trimmed(:, 1, selected(j))
                    weights(offset + p) = 1.0_rk
                end if
                call linear_bezier_controls(controls(offset:offset + p, :), weights(offset:offset + p))
            end if
            offset = offset + p
            c = selected(j)
            if (c == 0) cycle
            if (rounded) then
                call fillet_bezier_controls(trimmed(:, 1, c), points(last, :), trimmed(:, 2, c), arc_weight(c), &
                    controls(offset:offset + p, :), weights(offset:offset + p))
            else
                controls(offset, :) = trimmed(:, 1, c)
                controls(offset + p, :) = trimmed(:, 2, c)
                weights(offset) = 1.0_rk
                weights(offset + p) = 1.0_rk
                call linear_bezier_controls(controls(offset:offset + p, :), weights(offset:offset + p))
            end if
            offset = offset + p
        end do
        knots(:p + 1) = 0.0_rk
        do i = 1, total
            knots(i * p + 2:(i + 1) * p + 1) = real(i, rk) / real(total, rk)
        end do
        knots(size(knots)) = 1.0_rk
        if (all(abs(weights - 1.0_rk) <= 0.0_rk)) then
            call result%define(knots, controls, degree = p)
        else
            call result%define(knots, controls, weights, p)
        end if
        if (.not. result%err%ok) then
            if (present(detail)) detail = trim(result%err%get_message())
        else if (present(trim_points)) then
            call move_alloc(trimmed, trim_points)
        end if
    end subroutine modify_corners

    pure function index_text(index) result(text)
        integer, intent(in) :: index
        character(:), allocatable :: text
        character(32) :: buffer

        write(buffer, "(i0)") index
        text = trim(buffer)
    end function index_text

    pure subroutine linear_bezier_controls(controls, weights)
        real(rk), intent(inout) :: controls(:, :), weights(:)
        real(rk) :: t, a, b
        integer :: i, n

        n = size(weights)
        do i = 2, n - 1
            t = real(i - 1, rk) / real(n - 1, rk)
            a = (1.0_rk - t) * weights(1)
            b = t * weights(n)
            weights(i) = a + b
            controls(i, :) = (a / weights(i)) * controls(1, :) + (b / weights(i)) * controls(n, :)
        end do
    end subroutine linear_bezier_controls

    pure subroutine fillet_bezier_controls(start, corner, finish, weight, controls, weights)
        real(rk), intent(in) :: start(:), corner(:), finish(:), weight
        real(rk), intent(out) :: controls(:, :), weights(:)
        integer :: i, p
        real(rk) :: a, b, c

        p = size(weights) - 1
        do i = 0, p
            a = (real(p - i, rk) / p) * (real(p - 1 - i, rk) / (p - 1))
            b = (2.0_rk * i / p) * (real(p - i, rk) / (p - 1)) * weight
            c = (real(i, rk) / p) * (real(i - 1, rk) / (p - 1))
            weights(i + 1) = a + b + c
            controls(i + 1, :) = (a / weights(i + 1)) * start + (b / weights(i + 1)) * corner + (c / weights(i + 1)) * &
                finish
        end do
    end subroutine fillet_bezier_controls
end module forcad_core_construction
