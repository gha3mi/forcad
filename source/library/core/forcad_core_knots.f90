! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Build and validate knot vectors, identify spans and map parameters.
module forcad_core_knots

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64

    use fordebug, only: debug, debug_error

    use forcad_core_algebra, only: add_scaled_term, scaled_difference, two_sum
    use forcad_core_controls, only: check_coordinates, valid_weights
    use forcad_core_diagnostics, only: empty_knot_interval, invalid_degree, invalid_knot_count, knot_size_error, &
        missing_controls, nonfinite_knot
    use forcad_core_grid, only: fill_uniform
    use forcad_core_kinds, only: rk

    implicit none(type, external)
    private

    public :: active_knot_multiplicity, active_knots, active_span, active_span_at, active_span_count, &
        affine_knot_residual, breakpoint_count, breakpoint_knots, check_axis_arguments, check_interior_parameter, &
        check_knot_requests, check_knot_vector, check_parameter_range, check_tensor_count, compute_knot_vector, &
        compute_multiplicity, knot_multiplicities, knot_multiplicity, find_span, infer_knot_shape, &
        infer_knot_shape_2d, infer_knot_shape_3d, knot_end, knot_start, knot_tolerance, map_parameter, &
        map_parameter_values, periodic_topology, query_parameter_axis, reparameterize_knots, uniform_knots, &
        uniform_space, update_knot_values, valid_knot_vector, valid_trace_side

    interface valid_trace_side
        module procedure valid_trace_scalar, valid_trace_vector
    end interface valid_trace_side

    !> Count exact knot multiplicities for one knot or an array of knots.
    !!
    !! Callers that compare independently generated floating-point knots should
    !! first apply a tolerance policy; multiplicity itself follows knot-vector
    !! representation and therefore uses exact stored values.
    interface compute_multiplicity
        module procedure knot_multiplicities
        module procedure knot_multiplicity
    end interface compute_multiplicity

    !> Infer directional control counts from flattened tensor-product knot data.
    interface infer_knot_shape
        module procedure infer_knot_shape_2d
        module procedure infer_knot_shape_3d
    end interface infer_knot_shape

contains

    !> Affine coordinates, including exterior knots, with exact endpoint assignment.
    !! Radix-scaled differences avoid overflowing an otherwise representable map.
    !! The internal target may descend; public reparameterization requires increasing bounds.
    pure subroutine map_parameter_values(values, lo, hi, a, b, mapped, err)
        real(rk), intent(in) :: values(:), lo, hi, a, b
        real(rk), allocatable, intent(out) :: mapped(:)
        type(debug), intent(inout) :: err
        real(rk) :: source, target, delta, term
        integer :: es, et, ex, power, addition, i

        if (.not. err%ok) return
        if (.not. all(ieee_is_finite([lo, hi, a, b])) .or. .not. all(ieee_is_finite(values))) then
            call err%set(code = 1163, category = "parameterization", location = "map_parameter_values", &
                message = "Affine parameter mapping requires finite coordinates.", &
                suggestion = "Supply finite parameter values and bounds.", severity = debug_error)
            return
        end if
        if (lo >= hi .or. a == b) then
            call err%set(code = 1164, category = "parameterization", location = "map_parameter_values", &
                message = "Affine parameter mapping requires nonzero intervals.", &
                suggestion = "Use lo < hi and distinct target endpoints.", severity = debug_error)
            return
        end if
        mapped = values
        if (a == lo .and. b == hi) return
        if (a == hi .and. b == lo) then
            mapped = reflected_parameter(lo, hi, values)
        else
            call scaled_difference(lo, hi, source, es)
            call scaled_difference(a, b, target, et)
            do i = 1, size(values)
                if (values(i) == lo) then
                    mapped(i) = a
                else if (values(i) == hi) then
                    mapped(i) = b
                else
                    call scaled_difference(lo, values(i), delta, ex)
                    term = fraction(delta) * fraction(target) / fraction(source)
                    power = ex + et - es + exponent(delta) + exponent(target) - exponent(source)
                    addition = max(exponent(a), power + exponent(term))
                    mapped(i) = scale(scale(a, -addition) + scale(term, power - addition), addition)
                end if
            end do
        end if
        if (.not. all(ieee_is_finite(mapped))) then
            call err%set(code = 1165, category = "parameterization", location = "map_parameter_values", &
                message = "Affine parameter mapping exceeds the finite coordinate range.", &
                suggestion = "Choose a target interval whose complete mapped coordinates are representable.", &
                severity = debug_error)
        end if
    end subroutine map_parameter_values

    !> Reflect u as lo+hi-u. Keep the rounding residuals when the midpoint cancels.
    pure elemental real(rk) function reflected_parameter(lo, hi, u) result(value)
        real(rk), intent(in) :: lo, hi, u
        real(rk) :: outer, inner, remainder, tail, low, high, twice, candidate
        ! Pair the outer terms first: opposite extremes can cancel before either sum overflows.

        call two_sum(min(lo, -u), max(hi, -u), outer, remainder)
        value = outer
        if (.not. ieee_is_finite(outer)) return
        call two_sum(max(lo, min(hi, -u)), remainder, inner, tail)
        value = inner
        if (.not. ieee_is_finite(inner)) return
        call two_sum(outer, inner, high, low)
        value = high
        if (.not. ieee_is_finite(high)) then
            ! A tail below the overflow rounding threshold can still give the last finite float.
            low = min(abs(outer), abs(inner)) - (huge(high) - max(abs(outer), abs(inner)))
            if ((low - 0.5_rk * spacing(huge(high))) + sign(1.0_rk, outer) * tail < 0.0_rk) value = sign(huge(high), &
                outer)
        else if (low == 0.0_rk) then
            value = high + tail
        else
            if ((tail > 0.0_rk .and. low > 0.0_rk) .or. (tail < 0.0_rk .and. low < 0.0_rk)) then
                ! A same-sign tail breaks a half-ulp tie toward the adjacent float.
                twice = 2.0_rk * low
                candidate = high + twice
                if (candidate - high == twice) value = candidate
            end if
        end if
    end function reflected_parameter

    !> Absolute determinant of three parameter pairs as mantissa times radix**power.
    !! Its zero identifies exact affine alignment, even for a discontinuous trace.
    !! Splitting each factor at half precision gives four exact products.
    !! FastTwoSum retains the rounding residual of each addition.
    !! Separate radix exponents keep both tiny and overflowing products comparable.
    pure subroutine affine_knot_residual(start, finish, point, mantissa, power, signed_result)
        real(rk), intent(in) :: start(2), finish(2), point(2)
        logical, optional, intent(in) :: signed_result
        real(rk), intent(out) :: mantissa
        integer, intent(out) :: power
        real(rk) :: x(3), y(3), parts(24), a(2), b(2)
        integer :: powers(24), i, j, k, u, v, shift, count

        x = [start(1), finish(1), point(1)]
        y = [start(2), finish(2), point(2)]
        count = 0
        do i = 1, 3
            do j = 1, 2
                k = 1 + mod(i - 1 + j, 3)
                if (x(i) == 0.0_rk .or. y(k) == 0.0_rk) cycle
                a = split_fraction(x(i))
                b = split_fraction(merge(y(k), -y(k), j == 1))
                shift = exponent(x(i)) + exponent(y(k))
                do u = 1, 2
                    do v = 1, 2
                        call add_scaled_term(a(u) * b(v), shift, parts, powers, count)
                    end do
                end do
            end do
        end do
        mantissa = 0.0_rk
        power = 0
        if (count == 0) return
        mantissa = parts(count)
        power = powers(count)
        if (count > 1) mantissa = mantissa + scale(parts(count - 1), powers(count - 1) - power)
        power = power + exponent(mantissa)
        mantissa = fraction(mantissa)
        if (present(signed_result)) then
            if (signed_result) return
        end if
        mantissa = abs(mantissa)

    contains

        pure function split_fraction(value) result(pair)
            real(rk), intent(in) :: value
            real(rk) :: pair(2)
            integer, parameter :: half = shiftr(digits(1.0_rk), 1)

            pair(1) = scale(anint(scale(fraction(value), half)), -half)
            pair(2) = fraction(value) - pair(1)
        end function split_fraction
    end subroutine affine_knot_residual

    !> Transform a valid full knot vector, preserving every equality and strict gap.
    pure subroutine reparameterize_knots(knot, nc, degree, a, b, mapped, err, category)
        real(rk), intent(in) :: knot(:), a, b
        integer, intent(in) :: nc, degree
        real(rk), allocatable, intent(out) :: mapped(:)
        type(debug), intent(inout) :: err
        character(*), optional, intent(in) :: category
        logical :: repeated(size(knot) - 1)
        integer :: n

        if (.not. err%ok) return
        if (present(category)) then
            call check_parameter_range(a, b, err)
            if (.not. err%ok) return
        end if
        call map_parameter_values(knot, knot(degree + 1), knot(nc + 1), a, b, mapped, err)
        if (.not. err%ok) return
        n = size(knot)
        repeated = knot(:n - 1) == knot(2:)
        if (b < a) then
            mapped = mapped(n:1:-1)
            repeated = repeated(n - 1:1:-1)
        end if
        if (.not. valid_knot_vector(mapped, nc, degree) .or. any(repeated .neqv. (mapped(:n - 1) == mapped(2:)))) then
            call err%set(code = 1116, severity = debug_error, category = "parameterization", &
                location = "reparameterize", &
                message = "Affine mapping cannot preserve distinct knots in this interval.", &
                suggestion = "Choose a target interval that preserves every distinct knot.")
        end if
    end subroutine reparameterize_knots

    !> Explicit parameters take precedence over a resolution, then a cached grid.
    pure subroutine query_parameter_axis(knot, nc, degree, cached, parameters, valid, resolution, explicit)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: nc, degree
        real(rk), allocatable, intent(in) :: cached(:)
        real(rk), allocatable, intent(out) :: parameters(:)
        logical, intent(out) :: valid
        integer, intent(in), optional :: resolution
        real(rk), intent(in), optional :: explicit(:)
        valid = .false.
        if (present(explicit)) then
            parameters = explicit
        else if (present(resolution)) then
            if (resolution < 1) return
            allocate(parameters(resolution))
            call fill_uniform(knot_start(knot, nc, degree), knot_end(knot, nc, degree), parameters)
        else if (allocated(cached)) then
            parameters = cached
        else
            return
        end if
        valid = size(parameters) > 0 .and. all(ieee_is_finite(parameters))
    end subroutine query_parameter_axis

    !> Compute a scale- and span-aware tolerance for knot comparisons.
    !!
    !! The tolerance is based on endpoint spacing and interval width, then
    !! capped at one eighth of the smallest positive inspected span so that two
    !! distinct spans cannot collapse under the comparison.
    !!
    pure function knot_tolerance(knot, first, last) result(tol)
        real(rk), intent(in), contiguous :: knot(:)
            !! Knot vector; an empty vector returns zero.
        integer, intent(in) :: first
            !! First inspected one-based index, clamped to the array.
        integer, intent(in) :: last
            !! Last inspected one-based index; reversed bounds are accepted.
        real(rk) :: tol, min_span, span, width
        integer :: i, lo, hi, tmp

        tol = 0.0_rk
        if (size(knot) == 0) return

        lo = max(1, min(first, size(knot)))
        hi = max(1, min(last, size(knot)))
        if (lo > hi) then
            tmp = lo
            lo = hi
            hi = tmp
        end if

        width = abs(knot(hi) - knot(lo))
        tol = 8.0_rk * max(spacing(knot(lo)), spacing(knot(hi)), epsilon(1.0_rk) * width)

        min_span = huge(1.0_rk)
        do i = lo + 1, hi
            span = knot(i) - knot(i - 1)
            if (span > 0.0_rk) min_span = min(min_span, span)
        end do
        if (min_span < huge(1.0_rk)) tol = min(tol, 0.125_rk * min_span)
    end function knot_tolerance

    !> Accept the default trace or one selector in {-1,0,+1} per parameter.
    pure logical function valid_trace_vector(side, ndim) result(valid)
        integer, intent(in), optional :: side(:)
        integer, intent(in) :: ndim
        valid = .true.
        if (present(side)) valid = size(side) == ndim .and. all(side >= -1 .and. side <= 1)
    end function valid_trace_vector

    pure logical function valid_trace_scalar(side) result(valid)
        integer, intent(in), optional :: side
        valid = .true.
        if (present(side)) valid = valid_trace_vector([side], 1)
    end function valid_trace_scalar

    !> Optionally wrap one spline parameter into its active interval.
    !! Disabled wrapping and invalid spline states leave the parameter unchanged.
    !! Wrapping maps into \([a,b)\), except that the left seam trace uses \(b\).
    !! It changes parameter evaluation only; cyclic geometry is not required.
    !!
    pure function map_parameter(xt, knot, nc, degree, wrap_parameter, side) result(u)
        real(rk), intent(in) :: xt
            !! Input parameter.
        real(rk), intent(in), contiguous :: knot(:)
            !! Knot vector.
        integer, intent(in) :: nc
            !! Number of control points.
        integer, intent(in) :: degree
            !! Polynomial degree.
        logical, intent(in) :: wrap_parameter
            !! Enable modulo mapping when true.
        integer, intent(in), optional :: side
            !! A negative side takes the left trace at the wrapped seam.
        real(rk) :: u
        real(rk) :: a, b, period
        logical :: left

        u = xt
        if (.not. wrap_parameter .or. .not. ieee_is_finite(xt)) return
        if (degree < 0 .or. nc < 1 .or. degree >= nc) return
        if (size(knot) < nc + degree + 1) return

        a = knot(degree + 1)
        b = knot(nc + 1)
        if (xt > a .and. xt < b) return
        left = .false.
        if (present(side)) then
            left = side < 0
            if (side /= 0 .and. (xt == a .or. xt == b)) then
                if (b > a .and. ieee_is_finite(a) .and. ieee_is_finite(b)) u = merge(b, a, left)
                return
            end if
        end if
        if (xt == a) return
        period = b - a
        if (.not. ieee_is_finite(period) .or. period <= 0.0_rk) return

        u = a + modulo(xt - a, period)
        if (u >= b) u = a
        if (left .and. u == a) u = b
    end function map_parameter

    !> Find the active 1-based span for a valid local spline space.
    !! The active parameter interval is [knot(degree+1), knot(nc+1)].
    pure subroutine active_span_at(xt, knot, nc, degree, span, u, inside, side, wrap)
        real(rk), intent(in) :: xt
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: nc, degree
        integer, intent(out) :: span
        real(rk), intent(out) :: u
        logical, intent(out) :: inside
        integer, intent(in), optional :: side
        logical, intent(in), optional :: wrap
        real(rk) :: a, b, endpoint

        span = 0
        u = xt
        inside = .false.
        if (present(wrap)) u = map_parameter(xt, knot, nc, degree, wrap, side)
        if (degree < 0 .or. nc < 1 .or. degree >= nc .or. .not. ieee_is_finite(u)) return
        if (size(knot) < nc + degree + 1) return

        a = knot(degree + 1)
        b = knot(nc + 1)
        if (b <= a) return
        if (u < a .or. u > b) then
            endpoint = max(a, min(b, u))
            if (abs(u - endpoint) > knot_tolerance(knot, degree + 1, nc + 1)) return
            u = endpoint
        end if
        span = find_span(nc - 1, degree, u, knot, side) + 1
        inside = .true.
    end subroutine active_span_at

    !> Validate the structural invariants of a one-dimensional spline space.
    !!
    !! A valid vector is finite and nondecreasing, has exactly
    !! `nc+degree+1` entries, has no run longer than `degree+1`, and has a
    !! positive active interval. Open, clamped, one-sided clamped, unclamped,
    !! uniform, nonuniform, and periodic-form vectors can all satisfy this
    !! predicate; endpoint multiplicity is not prescribed. Here
    !! "periodic-form" means only that exterior knots and unclamped active
    !! endpoints can be represented. This structural predicate does not verify
    !! periodic knot-spacing extension or repeated control data; use
    !! `periodic_topology` when those data are available.
    !!
    pure function valid_knot_vector(knot, nc, degree) result(valid)
        real(rk), intent(in), contiguous :: knot(:)
            !! Candidate knot vector.
        integer, intent(in) :: nc
            !! Number of control points.
        integer, intent(in) :: degree
            !! Candidate polynomial degree, satisfying `0<=degree<nc`.
        logical :: valid

        call check_knot_vector(knot, nc, degree, valid)
    end function valid_knot_vector

    !> Permit extra entries in fixed-size caller buffers. Never slice an undersized argument.
    pure subroutine check_axis_arguments(nd, err, degree, nc, wrapping)
        integer, intent(in) :: nd
        type(debug), intent(inout) :: err
        integer, optional, intent(in) :: degree(:), nc(:)
        logical, optional, intent(in) :: wrapping(:)

        if (present(degree)) then
            if (size(degree) < nd) then
                call err%set(code = 1140, category = "parameterization", location = "define", &
                    message = "The degree array is too short.", &
                    suggestion = "Supply one degree for each parameter direction.", severity = debug_error)
                return
            end if
        end if
        if (present(nc)) then
            if (size(nc) < nd) then
                call err%set(code = 1009, category = "geometry", location = "define", &
                    message = "The control count array is too short.", &
                    suggestion = "Supply one control count for each parameter direction.", severity = debug_error)
                return
            end if
        end if
        if (present(wrapping)) then
            if (size(wrapping) < nd) call err%set(code = 1141, category = "parameterization", location = "define", &
                message = "The parameter wrapping array is too short.", &
                suggestion = "Supply one wrapping flag for each parameter direction.", severity = debug_error)
        end if
    end subroutine check_axis_arguments

    !> Check a tensor product before using it as a control count or allocation extent.
    pure subroutine check_tensor_count(nc, ncp, err, points)
        integer, intent(in) :: nc(:)
        integer, intent(out) :: ncp
        type(debug), intent(inout) :: err
        real(rk), optional, intent(in) :: points(:, :)
        integer :: i

        ncp = 1
        do i = 1, size(nc)
            if (nc(i) < 1) then
                call err%set(code = 1010, category = "geometry", location = "define", &
                    message = "A control count is zero or negative.", &
                    suggestion = "Use a positive control count in each direction.", severity = debug_error)
                return
            end if
            if (ncp > huge(ncp) / nc(i)) then
                call err%set(code = 1011, category = "geometry", location = "define", &
                    message = "The control net exceeds the supported index range.", &
                    suggestion = "Reduce the directional counts or split the geometry into patches.", &
                    severity = debug_error)
                return
            end if
            ncp = ncp * nc(i)
        end do
        if (present(points)) then
            if (size(points, 1) /= ncp) call err%set(code = 1012, category = "geometry", location = "define", &
                message = "The control net dimensions do not match the number of point rows.", &
                suggestion = "Supply one row per control point with the first parameter direction varying fastest.", &
                severity = debug_error)
        end if
    end subroutine check_tensor_count

    !> A Bezier patch is an open uniform patch with a single span on each axis.
    pure subroutine uniform_space(nc, points, degrees, err, degree)
        integer, intent(in) :: nc(:)
        real(rk), intent(in) :: points(:, :)
        integer, intent(out) :: degrees(:)
        type(debug), intent(inout) :: err
        integer, optional, intent(in) :: degree(:)
        integer :: ncp, nd

        nd = size(degrees)
        call check_axis_arguments(nd, err, degree, nc)
        if (.not. err%ok) return
        if (size(points, 1) == 0 .or. size(points, 2) == 0) then
            call missing_controls(err, "define")
            return
        end if
        call check_tensor_count(nc(:nd), ncp, err, points)
        if (.not. err%ok) return
        if (present(degree)) then
            degrees = degree(:nd)
            if (any(degrees < 0) .or. any(degrees >= nc(:nd))) then
                call invalid_degree(err)
                return
            end if
        else
            degrees = nc(:nd) - 1
        end if
        if (any(nc(:nd) > huge(ncp) - degrees - 1)) then
            call knot_size_error(err)
            return
        end if
        ! Above this many spans, consecutive integer numerators are no longer distinct in rk.
        if (any(real(nc(:nd) - degrees - 1, rk) >= scale(1.0_rk, digits(1.0_rk)))) then
            call err%set(code = 1146, category = "parameterization", location = "define", &
                message = "The uniform spans are too fine for the selected precision.", &
                suggestion = "Use fewer spans or build with a higher real precision.", severity = debug_error)
            return
        end if
        call check_coordinates(points, "define", err)
    end subroutine uniform_space

    pure subroutine uniform_knots(nc, p, knots)
        integer, intent(in) :: nc, p
        real(rk), allocatable, intent(out) :: knots(:)
        integer :: i

        allocate(knots(nc + p + 1))
        knots(:p + 1) = 0.0_rk
        do i = 1, nc - p - 1
            knots(p + 1 + i) = real(i, rk) / real(nc - p, rk)
        end do
        knots(nc + 1:) = 1.0_rk
    end subroutine uniform_knots

    !> Validate an explicit knot vector. Boolean queries do not construct diagnostics.
    pure subroutine check_knot_vector(knot, nc, degree, valid, err)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: nc, degree
        logical, intent(out) :: valid
        type(debug), optional, intent(inout) :: err
        integer :: first, longest

        valid = .false.
        if (present(err)) then
            if (.not. err%ok) return
        end if
        if (degree < 0 .or. degree >= nc) then
            if (present(err)) call invalid_degree(err)
            return
        end if
        if (size(knot) - nc - 1 /= degree) then
            if (present(err)) call invalid_knot_count(err)
            return
        end if
        call scan_knots(knot, degree + 1, first, longest, valid, err)
        if (.not. valid) return
        valid = knot(nc + 1) > knot(degree + 1)
        if (.not. valid .and. present(err)) call empty_knot_interval(err)
    end subroutine check_knot_vector

    !> Check a nonempty vector once, recording the runs needed for degree inference.
    pure subroutine scan_knots(knot, limit, first, longest, valid, err)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: limit
        integer, intent(out) :: first, longest
        logical, intent(out) :: valid
        type(debug), optional, intent(inout) :: err
        integer :: i, run

        valid = .false.
        first = 0
        longest = 1
        run = 1
        if (.not. ieee_is_finite(knot(1))) then
            if (present(err)) call nonfinite_knot(err, "define")
            return
        end if
        do i = 2, size(knot)
            if (.not. ieee_is_finite(knot(i))) then
                if (present(err)) call nonfinite_knot(err, "define")
                return
            end if
            if (knot(i) < knot(i - 1)) then
                if (present(err)) call err%set(code = 1104, category = "parameterization", location = "define", &
                    message = "The knot vector decreases.", suggestion = "Supply knots in nondecreasing order.", &
                    severity = debug_error)
                return
            end if
            if (knot(i) == knot(i - 1)) then
                run = run + 1
                if (run > limit) then
                    if (present(err)) call err%set(code = 1105, category = "parameterization", location = "define", &
                        message = "A knot occurs more than the degree plus one times.", &
                        suggestion = "Reduce the knot multiplicity.", severity = debug_error)
                    return
                end if
                longest = max(longest, run)
            else
                if (first == 0) first = run
                run = 1
            end if
        end do
        valid = .true.
    end subroutine scan_knots

    !> Move whole interior groups atomically. Preserving every run preserves the degree and topology.
    pure subroutine update_knot_values(stored, nc, degree, values, changed, err)
        real(rk), allocatable, intent(inout) :: stored(:)
        integer, intent(in) :: nc, degree
        real(rk), intent(in) :: values(:)
        logical, intent(out) :: changed
        type(debug), intent(inout) :: err
        logical :: different
        integer :: i

        changed = .false.
        if (.not. err%ok) return
        if (.not. allocated(stored)) then
            call err%set(code = 1107, severity = debug_error, category = "parameterization", &
                location = "set_knots", message = "The patch has no knot vector.", &
                suggestion = "Initialize the patch before moving knots.")
            return
        end if
        if (size(values) /= size(stored)) then
            call err%set(code = 1108, severity = debug_error, category = "parameterization", &
                location = "set_knots", message = "Moving knots cannot change the knot count.", &
                suggestion = "Use knot insertion or removal to change the count.")
            return
        end if
        different = .false.
        do i = 1, size(values)
            if (.not. ieee_is_finite(values(i))) then
                call nonfinite_knot(err, "set_knots")
                return
            end if
            if (values(i) /= stored(i)) then
                if (stored(i) <= stored(degree + 1) .or. stored(i) >= stored(nc + 1)) then
                    call err%set(code = 1109, severity = debug_error, category = "parameterization", &
                        location = "set_knots", message = "Only interior knots can move.", &
                        suggestion = "Use reparameterization to change the active endpoints.")
                    return
                end if
                different = .true.
            end if
            if (i == 1) cycle
            if (values(i) < values(i - 1) .or. ((values(i) == values(i - 1)) .neqv. (stored(i) == stored(i - 1)))) then
                call err%set(code = 1110, severity = debug_error, category = "parameterization", &
                    location = "set_knots", message = "The edit changes knot order or multiplicity.", &
                    suggestion = "Move each repeated group between its neighbors.")
                return
            end if
        end do
        changed = different
        if (changed) stored(:) = values
    end subroutine update_knot_values

    pure subroutine check_knot_requests(values, counts, operation, err)
        real(rk), intent(in) :: values(:)
        integer, intent(in) :: counts(:)
        character(*), intent(in) :: operation
        type(debug), intent(inout) :: err

        if (size(values) /= size(counts)) then
            call err%set(code = 1111, severity = debug_error, category = "parameterization", location = operation, &
                message = "The knot and count arrays have different lengths.", &
                suggestion = "Provide one count per knot.")
        else if (any(.not. ieee_is_finite(values))) then
            call nonfinite_knot(err, operation)
        else if (any(counts < 0)) then
            call err%set(code = 1112, severity = debug_error, category = "parameterization", location = operation, &
                message = "A knot count is negative.", suggestion = "Use nonnegative counts.")
        end if
    end subroutine check_knot_requests

    pure subroutine check_interior_parameter(value, lo, hi, operation, err)
        real(rk), intent(in) :: value, lo, hi
        character(*), intent(in) :: operation
        type(debug), intent(inout) :: err

        if (.not. err%ok) return
        if (ieee_is_finite(value)) then
            if (value > lo .and. value < hi) return
        end if
        call err%set(code = 1113, severity = debug_error, category = "parameterization", location = operation, &
            message = "The parameter must lie strictly inside the active interval.", &
            suggestion = "Choose a finite value between the endpoints.")
    end subroutine check_interior_parameter

    pure subroutine check_parameter_range(a, b, err, domain)
        real(rk), intent(in) :: a, b
        type(debug), intent(inout) :: err
        real(rk), optional, intent(in) :: domain(2)
        logical :: valid

        if (.not. err%ok) return
        valid = ieee_is_finite(a) .and. ieee_is_finite(b)
        if (valid) valid = a < b
        if (.not. valid) then
            call err%set(code = 1114, severity = debug_error, category = "parameterization", &
                location = trim(merge("restrict      ", "reparameterize", present(domain))), &
                message = "The parameter interval is not finite and increasing.", &
                suggestion = "Supply finite bounds with lower < upper.")
        else if (present(domain)) then
            if (a < domain(1) .or. b > domain(2)) then
                call err%set(code = 1115, severity = debug_error, category = "parameterization", &
                    location = "restrict", message = "The range extends outside the active interval.", &
                    suggestion = "Keep both bounds inside the parameter domain.")
            end if
        end if
    end subroutine check_parameter_range

    !> Verify a cyclic tensor-product spline topology in one parameter direction.
    !!
    !! Let \(p\) be `degree`, \(n_d\) the selected directional control count,
    !! \(n_u=n_d-p\), \(a=U_p\), \(b=U_{n_d}\), and \(T=b-a\). A representation
    !! is periodic only if its ordinary knot-vector invariants hold, the seam
    !! multiplicity is at most \(p\), and
    !!
    !! \[
    !! U_{i+n_u}=U_i+T,\qquad i=0,\ldots,2p,
    !! \]
    !!
    !! while every control layer with directional index \(i+n_u\) repeats layer
    !! \(i\), for \(i=0,\ldots,p-1\). Supplied rational weights must repeat in
    !! the same way. These cyclic coefficient and knot identities imply equality
    !! of the two seam traces and their derivatives through order \(p-s\), where
    !! \(s\) is the seam-knot multiplicity. They are therefore stronger than
    !! parameter wrapping or endpoint coincidence alone.
    !!
    !! `Xc` uses direction-1-fastest tensor flattening. Omit `nc` and `dir` for
    !! a curve or packed directional control lines. Every coordinate component
    !! is compared with a tolerance proportional to its control-net diameter
    !! and to the ULPs of the two values. Weights use their global positive
    !! scale and their corresponding ULPs. No absolute unit-scale floor is
    !! introduced, so uniform scaling of coordinates or weights cannot change
    !! the topology classification.
    !!
    !! **Reference:** M. W. Blake et al., *NASA Geometry Data Exchange
    !! Specification for Computational Fluid Dynamics (NASA IGES)*, NASA
    !! Reference Publication 1338, 1994, Sections 4.7.2 and 4.8.2.
    !! [NASA publication](https://ntrs.nasa.gov/citations/19950005054).
    pure function periodic_topology(knot, degree, xc, wc, nc, dir) result(periodic)
        real(rk), intent(in), contiguous :: knot(:)
            !! Complete candidate knot vector.
        integer, intent(in) :: degree
            !! Polynomial degree in the selected direction.
        real(rk), intent(in), contiguous :: xc(:, :)
            !! Curve controls, packed lines, or flattened tensor-product controls.
        real(rk), intent(in), contiguous, optional :: wc(:)
            !! Optional flattened positive rational weights.
        integer, intent(in), contiguous, optional :: nc(:)
            !! Optional tensor-product control counts.
        integer, intent(in), optional :: dir
            !! Selected tensor direction when `nc` is present.
        logical :: periodic
        integer :: i, idx, counterpart, base, n_dir, stride, period_count, d
        integer :: seam_multiplicity
        real(rk) :: period, knot_tol, component_diameter, weight_scale
        real(rk) :: comparison_tol, ulp_a, ulp_b, roundoff_factor

        periodic = .false.
        if (size(xc, 1) < 1 .or. size(xc, 2) < 1) return
        if (present(nc) .neqv. present(dir)) return

        if (present(nc)) then
            if (size(nc) < 1 .or. any(nc < 1)) return
            if (dir < 1 .or. dir > size(nc)) return
            if (product(nc) /= size(xc, 1)) return
            n_dir = nc(dir)
            stride = 1
            if (dir > 1) stride = product(nc(1:dir - 1))
        else
            n_dir = size(xc, 1)
            stride = 1
        end if

        if (.not. valid_knot_vector(knot, n_dir, degree) .or. degree < 1) return
        if (present(wc)) then
            if (size(wc) /= size(xc, 1)) return
        end if

        period_count = n_dir - degree
        period = knot(n_dir + 1) - knot(degree + 1)
        knot_tol = knot_tolerance(knot, 1, size(knot))
        do i = 1, size(knot) - period_count
            if (abs(knot(i + period_count) - knot(i) - period) > knot_tol) return
        end do

        seam_multiplicity = compute_multiplicity(knot, knot(degree + 1))
        if (seam_multiplicity /= compute_multiplicity(knot, knot(n_dir + 1)) .or. seam_multiplicity > degree) return

        ! A bounded knot vector rules out periodicity without scanning the lattice.
        if (.not. all(ieee_is_finite(xc))) return
        if (present(wc)) then
            if (.not. valid_weights(wc)) return
        end if
        roundoff_factor = 128.0_rk * real(degree + 1, rk)
        do d = 1, size(xc, 2)
            component_diameter = maxval(xc(:, d)) - minval(xc(:, d))
            do base = 0, size(xc, 1) - 1, n_dir * stride
                do idx = base + period_count * stride, base + n_dir * stride - 1
                    counterpart = idx - period_count * stride
                    ulp_a = abs(xc(idx + 1, d) - nearest(xc(idx + 1, d), merge(-1.0_rk, 1.0_rk, xc(idx + 1, &
                        d) > 0.0_rk)))
                    ulp_b = abs(xc(counterpart + 1, d) - nearest(xc(counterpart + 1, d), merge(-1.0_rk, 1.0_rk, &
                        xc(counterpart + 1, d) > 0.0_rk)))
                    comparison_tol = roundoff_factor * max(ulp_a, ulp_b, epsilon(1.0_rk) * component_diameter)
                    if (abs(xc(idx + 1, d) - xc(counterpart + 1, d)) > comparison_tol) return
                end do
            end do
        end do

        if (present(wc)) then
            weight_scale = maxval(wc)
            do base = 0, size(xc, 1) - 1, n_dir * stride
                do idx = base + period_count * stride, base + n_dir * stride - 1
                    counterpart = idx - period_count * stride
                    ulp_a = abs(wc(idx + 1) - nearest(wc(idx + 1), -1.0_rk))
                    ulp_b = abs(wc(counterpart + 1) - nearest(wc(counterpart + 1), -1.0_rk))
                    comparison_tol = roundoff_factor * max(ulp_a, ulp_b, epsilon(1.0_rk) * weight_scale)
                    if (abs(wc(idx + 1) - wc(counterpart + 1)) > comparison_tol) return
                end do
            end do
        end if

        periodic = .true.
    end function periodic_topology

    !> Return the lower active parameter bound \(U_p\).
    !! Input is assumed to satisfy `valid_knot_vector`.
    pure function knot_start(knot, nc, degree) result(a)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: nc, degree
        real(rk) :: a

        associate (active => knot(degree + 1:nc + 1))
            a = active(1)
        end associate
    end function knot_start

    !> Return distinct stored knots on the closed active interval.
    !! A nondecreasing knot vector is a mathematical precondition. Invalid
    !! degree/count/size metadata returns an allocated zero-length array; other
    !! knot-vector invariants are not checked here.
    pure function active_knots(knot, nc, degree) result(xth)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: nc, degree
        real(rk), allocatable :: xth(:)
        integer :: nunique, i

        if (nc < 1 .or. degree < 0 .or. degree >= nc .or. size(knot) < nc + degree + 1) then
            allocate(xth(0))
            return
        end if

        nunique = 1
        do i = degree + 2, nc + 1
            if (knot(i) > knot(i - 1)) nunique = nunique + 1
        end do

        allocate(xth(nunique))
        xth(1) = knot(degree + 1)
        nunique = 1
        do i = degree + 2, nc + 1
            if (knot(i) > xth(nunique)) then
                nunique = nunique + 1
                xth(nunique) = knot(i)
            end if
        end do
    end function active_knots

    !> Count positive-length knot spans in the active interval.
    !! Repeated knots do not create zero-measure elements. A valid
    !! nondecreasing knot vector is assumed; only degree/count/size metadata is
    !! checked.
    pure function active_span_count(knot, nc, degree) result(nspan)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: nc, degree
        integer :: nspan
        integer :: i

        nspan = 0
        if (nc < 1 .or. degree < 0 .or. degree >= nc) return
        if (size(knot) < nc + degree + 1) return

        do i = degree + 1, nc
            if (knot(i + 1) > knot(i)) nspan = nspan + 1
        end do
    end function active_span_count

    !> Locate a one-based positive-length element in the stored knot vector.
    !! Return zero for an absent element or invalid degree/count/size metadata.
    pure integer function active_span(knot, nc, degree, element) result(span)
        real(rk), intent(in) :: knot(:)
        integer, intent(in) :: nc, degree, element
        integer :: i, count_

        span = 0
        if (degree < 0 .or. nc <= degree .or. element < 1) return
        if (size(knot) < nc + degree + 1) return
        count_ = 0
        do i = degree + 1, nc
            if (knot(i + 1) <= knot(i)) cycle
            count_ = count_ + 1
            if (count_ /= element) cycle
            span = i
            return
        end do
    end function active_span

    !> Return multiplicities of distinct knots on the active interval.
    !! The result includes both active endpoints and follows their order in the
    !! knot vector. A valid nondecreasing vector is assumed. Invalid
    !! degree/count/size metadata or a nonpositive active interval returns an
    !! allocated zero-length array; other invariants are not checked.
    pure function active_knot_multiplicity(knot, nc, degree) result(multiplicity)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: nc, degree
        integer, allocatable :: multiplicity(:)
        integer :: i, j, nunique, run
        real(rk) :: a, b, x

        if (nc < 1 .or. degree < 0 .or. degree >= nc .or. size(knot) < nc + degree + 1) then
            allocate(multiplicity(0))
            return
        end if

        a = knot_start(knot, nc, degree)
        b = knot_end(knot, nc, degree)
        if (b <= a) then
            allocate(multiplicity(0))
            return
        end if

        nunique = 0
        i = 1
        do while (i <= size(knot))
            x = knot(i)
            j = i + 1
            do while (j <= size(knot))
                if (knot(j) /= x) exit
                j = j + 1
            end do
            if (x >= a .and. x <= b) nunique = nunique + 1
            i = j
        end do

        allocate(multiplicity(nunique))

        nunique = 0
        i = 1
        do while (i <= size(knot))
            x = knot(i)
            j = i + 1
            do while (j <= size(knot))
                if (knot(j) /= x) exit
                j = j + 1
            end do
            if (x >= a .and. x <= b) then
                nunique = nunique + 1
                run = j - i
                multiplicity(nunique) = run
            end if
            i = j
        end do
    end function active_knot_multiplicity

    !> Return the upper active parameter bound \(U_{n_c}\).
    !! Input is assumed to satisfy `valid_knot_vector`.
    pure function knot_end(knot, nc, degree) result(b)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: nc, degree
        real(rk) :: b

        associate (active => knot(degree + 1:nc + 1))
            b = active(size(active))
        end associate
    end function knot_end

    !> Infer directional counts. Prefer the leading multiplicities when they give a valid fit.
    !! Otherwise require exactly one valid factorization of the supplied number of rows.
    pure subroutine infer_knot_shape_2d(knot1, knot2, ncp, degree, nc, ok, err)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:)
        integer, intent(in) :: ncp
        integer, intent(out) :: degree(2), nc(2)
        logical, intent(out) :: ok
        type(debug), optional, intent(inout) :: err

        call infer_shape(knot1, knot2, ncp, degree, nc, ok, err)
    end subroutine infer_knot_shape_2d

    !> Infer a volume using the same leading-multiplicity and uniqueness rules as a surface.
    pure subroutine infer_knot_shape_3d(knot1, knot2, knot3, ncp, degree, nc, ok, err)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:), knot3(:)
        integer, intent(in) :: ncp
        integer, intent(out) :: degree(3), nc(3)
        logical, intent(out) :: ok
        type(debug), optional, intent(inout) :: err

        call infer_shape(knot1, knot2, ncp, degree, nc, ok, err, knot3)
    end subroutine infer_knot_shape_3d

    !> A valid degree is at least the longest run minus one. Its active interval must be nonempty.
    !! Increasing the degree only shrinks that interval, so the possible counts form a single range.
    pure subroutine axis_counts(knot, lower, upper, preferred, ok, err)
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(out) :: lower, upper, preferred
        logical, intent(out) :: ok
        type(debug), optional, intent(inout) :: err
        integer :: m, first, longest, p

        m = size(knot)
        if (m < 2) then
            ok = .false.
            if (present(err)) call invalid_knot_count(err)
            return
        end if
        call scan_knots(knot, m / 2, first, longest, ok, err)
        if (.not. ok) return
        p = m / 2 - 1
        do while (p >= longest - 1)
            if (knot(p + 1) < knot(m - p)) exit
            p = p - 1
        end do
        lower = m - p - 1
        upper = m - longest
        preferred = m - first
        ok = lower <= upper
        if (.not. ok .and. present(err)) call empty_knot_interval(err)
    end subroutine axis_counts

    pure subroutine infer_shape(u, v, ncp, degree, nc, ok, err, w)
        real(rk), intent(in), contiguous :: u(:), v(:)
        real(rk), optional, intent(in), contiguous :: w(:)
        integer, intent(in) :: ncp
        integer, intent(out) :: degree(:), nc(:)
        logical, intent(out) :: ok
        type(debug), optional, intent(inout) :: err
        integer :: lo(3), hi(3), preferred(3), fit(3), lengths(3), a, b, c, rest
        logical :: found

        degree = 0
        nc = 0
        ok = .false.
        if (present(err)) then
            if (.not. err%ok) return
        end if
        if (ncp < 1) then
            if (present(err)) call missing_controls(err, "define")
            return
        end if
        call axis_counts(u, lo(1), hi(1), preferred(1), ok, err)
        if (.not. ok) return
        call axis_counts(v, lo(2), hi(2), preferred(2), ok, err)
        if (.not. ok) return
        lengths = [size(u), size(v), 2]
        lo(3) = 1
        hi(3) = 1
        preferred(3) = 1
        if (present(w)) then
            lengths(3) = size(w)
            call axis_counts(w, lo(3), hi(3), preferred(3), ok, err)
            if (.not. ok) return
        end if

        ! Divide the row count instead of multiplying trial extents, even for the preferred fit.
        found = .false.
        if (all(preferred <= hi)) then
            if (mod(ncp, preferred(1)) == 0) then
                rest = ncp / preferred(1)
                found = mod(rest, preferred(2)) == 0 .and. rest / preferred(2) == preferred(3)
                if (found) fit = preferred
            end if
        end if
        if (.not. found) then
            do a = min(hi(1), ncp / lo(2) / lo(3)), lo(1), -1
                if (mod(ncp, a) /= 0) cycle
                rest = ncp / a
                do b = min(hi(2), rest / lo(3)), max(lo(2), 1 + (rest - 1) / hi(3)), -1
                    if (mod(rest, b) /= 0) cycle
                    c = rest / b
                    if (found) then
                        ok = .false.
                        if (present(err)) call err%set(code = 1138, category = "parameterization", location = "define", &
                            message = "Several degree combinations fit the knot vectors and control net.", &
                            suggestion = "Supply an explicit degree for each parameter direction.", &
                            severity = debug_error)
                        return
                    end if
                    fit = [a, b, c]
                    found = .true.
                end do
            end do
        end if
        ok = found
        if (found) then
            nc = fit(:size(nc))
            degree = lengths(:size(nc)) - nc - 1
        else if (present(err)) then
            call err%set(code = 1139, category = "parameterization", location = "define", &
                message = "No degree combination fits the knot vectors and control net.", &
                suggestion = "Check the knot lengths and the number of control points in each direction.", &
                severity = debug_error)
        end if
    end subroutine infer_shape

    !> Return exact consecutive run lengths in stored knot order.
    !! For a nondecreasing knot vector, each value occupies one run and these
    !! are its mathematical knot multiplicities. For arbitrary input, equal
    !! values in separated runs produce separate entries. Equality is exact.
    pure function knot_multiplicities(knot) result(multiplicity)
        real(rk), intent(in), contiguous :: knot(:)
        integer, allocatable :: multiplicity(:)
        integer :: i, nunique

        if (size(knot) == 0) then
            allocate(multiplicity(0))
            return
        end if

        nunique = 1
        do i = 2, size(knot)
            if (knot(i) /= knot(i - 1)) nunique = nunique + 1
        end do

        allocate(multiplicity(nunique))

        multiplicity(1) = 1
        nunique = 1

        do i = 2, size(knot)
            if (knot(i) /= knot(i - 1)) then
                nunique = nunique + 1
                multiplicity(nunique) = 1
            else
                multiplicity(nunique) = multiplicity(nunique) + 1
            end if
        end do
    end function knot_multiplicities

    !> Return the longest exact consecutive run of one stored knot value.
    !! For a nondecreasing knot vector this is its knot multiplicity. For
    !! arbitrary input with separated equal runs, the result is the maximum run
    !! length rather than the total occurrence count. Zero means absent.
    pure function knot_multiplicity(knot, xth) result(multiplicity)
        real(rk), intent(in), contiguous :: knot(:)
        real(rk), intent(in) :: xth
        integer :: multiplicity
        integer :: i, run_length, size_knot

        size_knot = size(knot)
        multiplicity = 0
        if (size_knot == 0) return

        i = 1
        do while (i <= size_knot)
            if (knot(i) == xth) then
                run_length = 1
                do while ((i + run_length) <= size_knot)
                    if (knot(i + run_length) /= xth) exit
                    run_length = run_length + 1
                end do
                if (run_length > multiplicity) then
                    multiplicity = run_length
                end if
                i = i + run_length
            else
                i = i + 1
            end if
        end do
    end function knot_multiplicity

    !> Construct a knot vector from breakpoints and requested continuity.
    !!
    !! Breakpoint `Xth_dir(i)` is repeated `degree-continuity(i)` times. Thus an
    !! interior continuity \(c_i\) has multiplicity \(p-c_i\); clamped
    !! endpoints use `continuity=-1` and therefore multiplicity \(p+1\).
    !! `continuity=degree` omits that breakpoint. Values are not checked for
    !! finiteness or ordering and are not sorted or normalized by this routine.
    !! To construct a standard valid knot vector, supply nondecreasing finite
    !! breakpoints and use \(-1\leq c_i\leq p-1\) for retained knots, then
    !! validate the resulting spline space. Values below `-1` produce
    !! multiplicity greater than \(p+1\) and are not rejected here.
    !!
    pure function compute_knot_vector(xth_dir, degree, continuity) result(knot)
        real(rk), intent(in), contiguous :: xth_dir(:)
            !! Ordered breakpoint values.
        integer, intent(in) :: degree
            !! Nonnegative polynomial degree \(p\).
        integer, intent(in), contiguous :: continuity(:)
            !! Repetition specification for every breakpoint. Shape mismatch, negative degree, or any value greater than
            !! `degree` returns an allocated empty vector.
        real(rk), allocatable :: knot(:)
        integer(int64) :: total

        if (degree < 0 .or. size(xth_dir) /= size(continuity) .or. any(continuity > degree)) then
            allocate(knot(0))
            return
        end if
        total = expanded_length(degree, continuity)
        if (total > huge(degree)) then
            allocate(knot(0))
            return
        end if
        call breakpoint_knots(xth_dir, degree, continuity, int(total), knot)
    end function compute_knot_vector

    pure integer(int64) function expanded_length(p, continuity)
        integer, intent(in) :: p, continuity(:)

        expanded_length = int(p, int64) * size(continuity) - sum(int(continuity, int64))
    end function expanded_length

    !> Size the spline space before allocating any of its axes. Check even omitted breakpoints.
    pure subroutine breakpoint_count(nodes, p, continuity, nc, err)
        real(rk), intent(in) :: nodes(:)
        integer, intent(in) :: p, continuity(:)
        integer, intent(out) :: nc
        type(debug), intent(inout) :: err
        integer(int64) :: total
        integer :: i, last

        if (p < 0) then
            call invalid_degree(err)
            return
        end if
        if (size(nodes) /= size(continuity)) then
            call err%set(code = 1143, category = "parameterization", location = "define", &
                message = "The breakpoint and continuity counts differ.", &
                suggestion = "Supply a continuity value for each breakpoint.", severity = debug_error)
            return
        end if
        if (any(continuity < -1) .or. any(continuity > p)) then
            call err%set(code = 1144, category = "parameterization", location = "define", &
                message = "A continuity value is outside the degree range.", &
                suggestion = "Use values from minus one to the degree. The degree omits a breakpoint.", &
                severity = debug_error)
            return
        end if
        total = expanded_length(p, continuity)
        if (total > huge(nc)) then
            call knot_size_error(err)
            return
        end if
        if (total < 2_int64 * (int(p, int64) + 1)) then
            call invalid_degree(err)
            return
        end if
        if (.not. all(ieee_is_finite(nodes))) then
            call nonfinite_knot(err, "define")
            return
        end if
        if (any(nodes(2:) <= nodes(:size(nodes) - 1))) then
            call err%set(code = 1145, category = "parameterization", location = "define", &
                message = "The breakpoints are not strictly increasing.", &
                suggestion = "List each breakpoint once in increasing order and set its continuity.", &
                severity = debug_error)
            return
        end if
        nc = int(total) - p - 1
        ! The run containing knot p+1 must end before knot nc+1.
        last = 0
        do i = 1, size(nodes)
            last = last + (p - continuity(i))
            if (last > p) exit
        end do
        if (last > nc) call empty_knot_interval(err)
    end subroutine breakpoint_count

    !> Expand the checked multiplicities into an exactly sized knot vector.
    pure subroutine breakpoint_knots(nodes, p, continuity, total, knots)
        real(rk), intent(in) :: nodes(:)
        integer, intent(in) :: p, continuity(:), total
        real(rk), allocatable, intent(out) :: knots(:)
        integer :: i, j, m

        allocate(knots(total))
        j = 0
        do i = 1, size(nodes)
            m = p - continuity(i)
            if (m == 0) cycle
            knots(j + 1:j + m) = nodes(i)
            j = j + m
        end do
    end subroutine breakpoint_knots

    !> Locate the zero-based knot span containing a parameter.
    !!
    !! Binary search follows Piegl and Tiller, Algorithm A2.1. Here `n` is the
    !! highest zero-based control index. Outside parameters saturate to the
    !! first or last positive active span. The left trace chooses the last
    !! start strictly below the knot, the right trace the last start at or below.
    !! Nonfinite parameters or invalid metadata return zero; otherwise `degree<=s<=n`.
    pure function find_span(n, degree, xth, knot, side) result(s)
        integer, intent(in) :: n, degree
        real(rk), intent(in) :: xth
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in), optional :: side
            !! -1 for the left trace; omitted, 0 or +1 for the right trace.
        integer :: s
        integer :: low, high, mid
        logical :: left
        real(rk) :: u

        s = 0
        if (degree < 0 .or. n < degree .or. size(knot) < n + degree + 2 .or. .not. ieee_is_finite(xth)) return

        u = max(knot(degree + 1), min(xth, knot(n + 2)))
        left = u == knot(n + 2)
        if (present(side)) left = left .or. side < 0
        if (u == knot(degree + 1)) left = .false.
        low = degree
        high = n + 1
        do while (high - low > 1)
            mid = (low + high) / 2
            if (u < knot(mid + 1) .or. (left .and. u == knot(mid + 1))) then
                high = mid
            else
                low = mid
            end if
        end do
        s = low
    end function find_span
end module forcad_core_knots
