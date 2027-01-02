! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Refine, restrict and coarsen spline control nets by directional sweeps.
module forcad_core_refinement

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use, intrinsic :: iso_fortran_env, only: int64

    use fordebug, only: debug, debug_error, debug_warning

    use forcad_core_algebra, only: eye, repelem, scaled_norm, sparse_left_matmul, unique
    use forcad_core_controls, only: nonuniform_weights, project_control_layers, valid_weights
    use forcad_core_diagnostics, only: invalid_knot_direction
    use forcad_core_kinds, only: rk
    use forcad_core_knots, only: active_knot_multiplicity, active_knots, affine_knot_residual, check_knot_requests, &
        check_parameter_range, compute_multiplicity, find_span, knot_end, knot_start, knot_tolerance, map_parameter, &
        periodic_topology, valid_knot_vector
    use forcad_core_splines, only: basis_bspline_der_order_active, interval_ratio

    implicit none(type, external)
    private

    public :: axis_transfer, check_refinement_source, coarsen_control_lines, elevate_degree, insert_knot, &
        isoparametric_grid, nested_edge_transfer, pack_refinement_controls, reduce_control_lines, refine_control_net, &
        check_refinement, refinement_growth, refinement_limits, refinement_operators, remove_knots, &
        restrict_control_net, slice_control_net, tensor_transfer, unpack_refinement_controls

    !> Fine coefficients by row, coarse coefficients by column.
    type :: axis_transfer
        integer, allocatable :: ptr(:), col(:)
        real(rk), allocatable :: val(:)
    end type axis_transfer

contains

    pure subroutine check_refinement_source(valid, dir, rank, operation, err)
        logical, intent(in) :: valid
        integer, intent(in) :: dir, rank
        character(*), intent(in) :: operation
        type(debug), intent(inout) :: err

        if (dir < 1 .or. dir > rank) then
            call invalid_knot_direction(err, operation)
        else if (.not. valid) then
            call err%set(code = 1122, category = "parameterization", location = operation, severity = debug_error, &
                message = "Refinement requires valid spline geometry.", &
                suggestion = "Initialize the knots, controls and weights first.")
        end if
    end subroutine check_refinement_source

    !> Number of additional controls per subdivision and degree increment.
    !! Reserve one extra strip for periodic elevation on unclamped inputs.
    pure function refinement_growth(knot, nc, p) result(growth)
        real(rk), intent(in) :: knot(:)
        integer, intent(in) :: nc, p
        integer :: growth(2)

        growth = count(knot(p + 1:nc) < knot(p + 2:nc + 1))
        if (any(knot(:p + 1) /= knot(p + 1)) .or. any(knot(nc + 1:) /= knot(nc + 1))) growth(2) = growth(2) + 1
    end function refinement_growth

    !> Consume the index budget for one tensor direction. The caller supplies valid patch sizes.
    pure subroutine refinement_fits(nc, p, growth, divisions, increase, remaining)
        integer, intent(in) :: nc, p, growth(2), divisions, increase
        integer, intent(inout) :: remaining
        integer(int64) :: projected

        if (divisions < 1 .or. increase < 0 .or. nc < 1) then
            remaining = 0
            return
        end if
        projected = nc + int(growth(1), int64) * (divisions - 1) + int(growth(2), int64) * increase
        if (projected > remaining .or. projected + p + 1_int64 + increase > huge(nc)) then
            remaining = 0
        else
            remaining = remaining / int(projected)
        end if
    end subroutine refinement_fits

    !> Test the complete tensor product. A zero growth column keeps that direction fixed.
    pure logical function tensor_fits(counts, degree, growth, divisions, degree_steps) result(fits)
        integer, intent(in) :: counts(:), degree(:), growth(:, :), divisions, degree_steps
        integer :: axis, remaining

        fits = .false.
        if (size(counts) < 1 .or. size(degree) /= size(counts)) return
        if (any(shape(growth) /= [2, size(counts)])) return
        if (any(degree < 0) .or. any(growth < 0) .or. degree_steps < 0) return
        remaining = huge(remaining)
        do axis = 1, size(counts)
            call refinement_fits(counts(axis), degree(axis), growth(:, axis), divisions, &
                merge(degree_steps, 0, growth(2, axis) > 0), remaining)
            if (remaining == 0) return
        end do
        fits = .true.
    end function tensor_fits

    !> Check a simultaneous refinement before allocating any of the intermediate control nets.
    pure subroutine check_refinement(counts, degree, growth, divisions, degree_steps, diagnostic)
        integer, intent(in) :: counts(:), degree(:), growth(:, :), divisions, degree_steps
        type(debug), intent(out) :: diagnostic

        if (.not. tensor_fits(counts, degree, growth, divisions, degree_steps)) then
            call refinement_overflow(diagnostic, "refine")
        end if
    end subroutine check_refinement

    !> Independent upper bounds with the other operation held at identity.
    pure subroutine refinement_limits(counts, degree, growth, max_divisions, max_steps)
        integer, intent(in) :: counts(:), degree(:), growth(:, :)
        integer, optional, intent(out) :: max_divisions, max_steps
        integer :: direction, lower, upper, middle, divisions, steps

        do direction = 1, 2
            if (direction == 1 .and. .not. present(max_divisions)) cycle
            if (direction == 2 .and. .not. present(max_steps)) cycle
            lower = 0
            upper = huge(upper)
            do while (upper - lower > 1)
                middle = lower + (upper - lower) / 2
                divisions = 1 + merge(middle, 0, direction == 1)
                steps = merge(middle, 0, direction == 2)
                if (tensor_fits(counts, degree, growth, divisions, steps)) then
                    lower = middle
                else
                    upper = middle
                end if
            end do
            if (direction == 1) then
                max_divisions = 1 + lower
            else
                max_steps = lower
            end if
        end do
    end subroutine refinement_limits

    pure subroutine excessive_multiplicity(err)
        type(debug), intent(out) :: err

        call err%set(code = 1118, severity = debug_error, category = "parameterization", &
            location = "insert_knots", message = "Knot insertion exceeds the topology's multiplicity limit.", &
            suggestion = "Use final multiplicity <= degree+1, or <= degree for periodic geometry.")
    end subroutine excessive_multiplicity

    pure subroutine refinement_overflow(err, operation)
        type(debug), intent(out) :: err
        character(*), intent(in) :: operation
        call err%set(code = 1123, category = "parameterization", location = operation, severity = debug_error, &
            message = "The refined control net or knot vector exceeds the supported index range.", &
            suggestion = "Use fewer subdivisions or a smaller degree increase.")
    end subroutine refinement_overflow

    !> Calculate all interior insertions on the active interval before changing the control net.
    pure subroutine span_insertions(knot, nc, p, parts, spans, values, err)
        real(rk), intent(in) :: knot(:)
        integer, intent(in) :: nc, p, parts, spans
        real(rk), allocatable, intent(out) :: values(:)
        type(debug), intent(inout) :: err
        integer :: i, j, m, stat
        real(rk) :: t, previous

        allocate(values(spans * (parts - 1)), stat = stat)
        if (stat /= 0) then
            call err%set(code = 1124, category = "parameterization", location = "refine", severity = debug_error, &
                message = "The span subdivision workspace could not be allocated.", &
                suggestion = "Reduce the number of subdivisions.")
            return
        end if
        m = 0
        do i = p + 1, nc
            if (knot(i) == knot(i + 1)) cycle
            previous = knot(i)
            do j = 1, parts - 1
                t = real(j, rk) / parts
                m = m + 1
                values(m) = (1.0_rk - t) * knot(i) + t * knot(i + 1)
                if (.not. ieee_is_finite(values(m)) .or. values(m) <= previous .or. values(m) >= knot(i + 1)) then
                    call err%set(code = 1125, category = "parameterization", location = "refine", &
                        severity = debug_error, message = "A subdivision cannot be represented inside its knot span.", &
                        suggestion = "Use fewer divisions or rescale the parameter interval.")
                    return
                end if
                previous = values(m)
            end do
        end do
    end subroutine span_insertions

    !> Share homogeneous insertion/elevation, decoding and optional fixed-weight maps.
    !! Valid source geometry and direction are preconditions. Supply either t,
    !! or matching Xth/r arrays. Only requested maps allocate; identity requests
    !! leave Xout unallocated so callers retain their sampling caches.
    pure subroutine refine_control_net(knot, degree, xc, wc, nc, dir, knots, xout, wout, err, b, bs, xth, r, t, &
        divisions)
        real(rk), intent(in), contiguous :: knot(:), xc(:, :)
        real(rk), allocatable, intent(in) :: wc(:)
        integer, intent(in) :: degree, nc(:), dir
        real(rk), allocatable, intent(out) :: knots(:), xout(:, :), wout(:)
        type(debug), intent(inout) :: err
        real(rk), allocatable, optional, intent(out) :: b(:, :), bs(:, :)
        real(rk), optional, intent(in) :: xth(:)
        integer, optional, intent(in) :: r(:), t, divisions
        integer :: parts, remaining, growth(2)
        real(rk), allocatable :: controls(:, :), elevated(:, :), a(:, :), values(:), step(:, :), composed(:, :)
        integer :: counts(size(nc)), new_degree, new_count, weight_exponent
        character(len = 14) :: operation
        logical :: need_map, identity, success, cyclic

        if (.not. err%ok) return
        operation = "insert_knots"
        new_degree = degree
        parts = 1
        if (present(t)) operation = "elevate_degree"
        if (present(divisions)) then
            operation = "refine"
            parts = divisions
        end if
        if (dir < 1 .or. dir > size(nc)) then
            call invalid_knot_direction(err, trim(operation))
            return
        end if
        if (present(t)) then
            if (t < 0 .or. parts < 1) then
                call err%set(code = 1126, category = "parameterization", location = trim(operation), &
                    severity = debug_error, message = "Invalid degree increase or subdivision count.", &
                    suggestion = "Use a nonnegative increase and at least one division per span.")
                return
            end if
            identity = t == 0 .and. parts == 1
            if (.not. identity) then
                growth = refinement_growth(knot, nc(dir), degree)
                remaining = huge(remaining) / (product(nc) / nc(dir))
                call refinement_fits(nc(dir), degree, growth, parts, t, remaining)
                if (remaining == 0) then
                    call refinement_overflow(err, trim(operation))
                    return
                end if
                if (parts > 1) then
                    call span_insertions(knot, nc(dir), degree, parts, growth(1), values, err)
                    if (.not. err%ok) return
                end if
            end if
            new_degree = degree + t
        else
            call check_knot_requests(xth, r, trim(operation), err)
            if (.not. err%ok) return
            identity = .not. any(r > 0)
            if (.not. identity) then
                remaining = huge(remaining) / (product(nc) / nc(dir))
                if (sum(int(r, int64)) > min(remaining, huge(remaining) - degree - 1) - nc(dir)) then
                    if (any(r > degree + 1)) then
                        call excessive_multiplicity(err)
                    else
                        call refinement_overflow(err, trim(operation))
                    end if
                    return
                end if
            end if
        end if
        need_map = present(b) .or. present(bs)
        if (identity) then
            if (need_map) call refinement_operators(eye(nc(dir)), nc, nc, dir, size(xc, 2), wc, wc, b, bs)
            return
        end if
        cyclic = periodic_topology(knot, degree, xc, wc, nc, dir)
        call pack_refinement_controls(xc, wc, nc, dir, controls, weight_exponent, err)
        if (.not. err%ok) return
        if (new_degree > degree) then
            if (need_map) then
                if (cyclic) then
                    call elevate_periodic_degree(t, knot, degree, controls, new_count, knots, elevated, a, success)
                else
                    call elevate_bounded_degree(t, knot, degree, controls, new_count, knots, elevated, a, success)
                end if
            else
                if (cyclic) then
                    call elevate_periodic_degree(t, knot, degree, controls, new_count, knots, elevated, &
                        success = success)
                else
                    call elevate_bounded_degree(t, knot, degree, controls, new_count, knots, elevated, &
                        success = success)
                end if
            end if
            if (.not. success) then
                call err%set(code = 1127, severity = debug_error, category = "parameterization", &
                    location = trim(operation), &
                    message = "Degree elevation failed to construct a valid directional transformation.", &
                    suggestion = "Check the knot vector, degree and active interval.")
                return
            end if
            call move_alloc(elevated, controls)
        else
            knots = knot
        end if
        if (parts > 1) then
            if (need_map) then
                call refine_control_lines(knots, new_degree, controls, values, spread(1, 1, size(values)), err, step, &
                    bounded = .not. cyclic)
                if (.not. err%ok) return
                if (allocated(a)) then
                    call sparse_left_matmul(step, a, composed)
                    call move_alloc(composed, a)
                else
                    call move_alloc(step, a)
                end if
            else
                call refine_control_lines(knots, new_degree, controls, values, spread(1, 1, size(values)), err, &
                    bounded = .not. cyclic)
            end if
            if (.not. err%ok) return
        else if (.not. present(t)) then
            if (need_map) then
                call refine_control_lines(knots, degree, controls, xth, r, err, a, bounded = .not. cyclic)
            else
                call refine_control_lines(knots, degree, controls, xth, r, err, bounded = .not. cyclic)
            end if
            if (.not. err%ok) return
        end if
        counts = nc
        counts(dir) = size(controls, 1)
        call unpack_refinement_controls(controls, counts, dir, size(xc, 2), weight_exponent, xout, wout)
        success = valid_knot_vector(knots, counts(dir), new_degree) .and. all(ieee_is_finite(xout))
        if (allocated(wout)) success = success .and. valid_weights(wout)
        if (.not. success) then
            call err%set(code = 1128, severity = debug_error, category = "parameterization", &
                location = trim(operation), message = "Refinement produced invalid knots, coordinates or weights.", &
                suggestion = "Rescale coordinates or relative weights before refinement.")
            return
        end if
        if (need_map) call refinement_operators(a, nc, counts, dir, size(xc, 2), wc, wout, b, bs)
    end subroutine refine_control_net

    !> Refine packed control lines with one shared knot-insertion policy.
    !! Source data and finite, matching requests with nonnegative counts are prevalidated.
    !! Work arrays may change before failure; callers commit only when err is OK.
    !! Zero counts need no control workspace. Dense maps allocate only on request.
    !! Bounded mode cuts the stored spline rather than its periodic extension.
    pure subroutine refine_control_lines(knot, degree, controls, xth, r, err, tmap, bounded)
        real(rk), allocatable, intent(inout) :: knot(:), controls(:, :)
        integer, intent(in) :: degree, r(:)
        real(rk), intent(in) :: xth(:)
        type(debug), intent(inout) :: err
        real(rk), allocatable, optional, intent(out) :: tmap(:, :)
        logical, intent(in), optional :: bounded
        real(rk), allocatable :: knots(:), refined(:, :), step(:, :), composed(:, :)
        real(rk) :: lo, hi, tol
        integer :: nc, i, s, k, nq
        logical :: periodic

        if (.not. err%ok) return
        nc = size(knot) - degree - 1
        if (present(tmap)) tmap = eye(nc)
        if (.not. any(r > 0)) return
        periodic = .true.
        if (present(bounded)) periodic = .not. bounded
        if (periodic) periodic = periodic_topology(knot, degree, controls)
        do i = 1, size(xth)
            if (r(i) == 0) cycle
            nc = size(controls, 1)
            lo = knot_start(knot, nc, degree)
            hi = knot_end(knot, nc, degree)
            tol = knot_tolerance(knot, degree + 1, nc + 1)
            if (xth(i) < lo - tol .or. xth(i) > hi + tol) then
                call err%set(code = 1117, severity = debug_error, category = "parameterization", &
                    location = "insert_knots", message = "Knot insertion is outside the active interval.", &
                    suggestion = "Insert inside the active domain.")
                return
            end if
            s = compute_multiplicity(knot, xth(i))
            if (r(i) > degree + merge(0, 1, periodic) - s) then
                call excessive_multiplicity(err)
                return
            end if
            k = find_span(nc - 1, degree, xth(i), knot)
            if (periodic) then
                if (present(tmap)) then
                    call insert_periodic_knot(degree, knot, controls, xth(i), k, s, r(i), nq, knots, refined, step)
                else
                    call insert_periodic_knot(degree, knot, controls, xth(i), k, s, r(i), nq, knots, refined)
                end if
            else
                if (present(tmap)) then
                    call insert_knot(degree, knot, controls, xth(i), k, s, r(i), nq, knots, refined, step)
                else
                    call insert_knot(degree, knot, controls, xth(i), k, s, r(i), nq, knots, refined)
                end if
            end if
            if (nq < 0) then
                call err%set(code = 1131, severity = debug_error, category = "parameterization", &
                    location = "insert_knots", message = "Knot insertion failed to preserve spline topology.", &
                    suggestion = "Check the knot value, multiplicity and periodic representation.")
                return
            end if
            if (present(tmap)) then
                call sparse_left_matmul(step, tmap, composed)
                call move_alloc(composed, tmap)
            end if
            call move_alloc(knots, knot)
            call move_alloc(refined, controls)
        end do
    end subroutine refine_control_lines

    !> Remove knots transactionally in packed directional control lines.
    !! An explicit physical tolerance replaces A5.8's coefficient equality test.
    !! Each candidate and source are clamped for comparison, then reinserted on
    !! the call-entry interior knots, so one budget
    !! controls the complete update, including every earlier accepted request.
    !! Bounds follow nonnegative partition of unity, with no sampling or dense map.
    pure subroutine coarsen_control_lines(knot, degree, xc, wc, nc, dir, xth, r, err, controls, weight_exponent, &
        counts, tol, error_bound)
        real(rk), allocatable, intent(inout) :: knot(:)
        real(rk), contiguous, intent(in) :: xc(:, :)
        real(rk), allocatable, intent(in) :: wc(:)
        integer, intent(in) :: degree, nc(:), dir, r(:)
        real(rk), allocatable, intent(out) :: controls(:, :)
        integer, intent(out) :: weight_exponent
        real(rk), intent(in) :: xth(:)
        type(debug), intent(inout) :: err
        integer, allocatable, intent(out) :: counts(:)
        real(rk), optional, intent(in) :: tol
        real(rk), optional, intent(out) :: error_bound
        real(rk), allocatable :: entry_knots(:), entry(:, :), knots(:), candidate(:, :), restored_knots(:), &
            restored(:, :), common(:, :)
        real(rk) :: bound, trial_bound, lo, hi
        integer :: i, attempt, ncontrol, ncoord, nline, multiplicity, k, accepted, history(size(r))
        logical :: measure, certified, cyclic
        type(debug) :: status

        allocate(counts(size(r)), source = 0)
        if (present(error_bound)) error_bound = 0.0_rk
        if (.not. err%ok) return
        call check_knot_requests(xth, r, "remove_knots", err)
        if (.not. err%ok) return
        if (present(tol)) then
            if (.not. ieee_is_finite(tol) .or. tol < 0.0_rk) then
                call err%set(code = 1120, severity = debug_error, category = "parameterization", &
                    location = "remove_knots", message = "Invalid physical knot removal tolerance.", &
                    suggestion = "Use finite tol >= 0 in physical units.")
                return
            end if
        end if
        if (.not. any(r > 0)) return
        cyclic = periodic_topology(knot, degree, xc, wc, nc, dir)
        call pack_refinement_controls(xc, wc, nc, dir, controls, weight_exponent, err)
        if (.not. err%ok) return
        ncoord = size(xc, 2)
        nline = product(nc) / nc(dir)
        measure = present(tol) .or. present(error_bound)
        bound = 0.0_rk
        if (measure) then
            call prepare_geometry_bound(knot, degree, controls, ncoord, nline, entry_knots, entry, err)
            if (.not. err%ok) return
        end if
        do i = 1, size(xth)
            if (r(i) == 0) cycle
            ncontrol = size(controls, 1)
            lo = knot_start(knot, ncontrol, degree)
            hi = knot_end(knot, ncontrol, degree)
            multiplicity = compute_multiplicity(knot, xth(i))
            if (xth(i) <= lo .or. xth(i) >= hi .or. multiplicity == 0 .or. r(i) > multiplicity) then
                call err%set(code = 1119, severity = debug_error, category = "parameterization", &
                    location = "remove_knots", message = "Requested interior knot multiplicity is unavailable.", &
                    suggestion = "Use exact stored interior knots and r <= their current multiplicity.")
                return
            end if
            do attempt = 1, r(i)
                k = find_span(size(controls, 1) - 1, degree, xth(i), knot) + 1
                if (attempt > 1) multiplicity = compute_multiplicity(knot, xth(i))
                if (cyclic) then
                    call remove_periodic_knots(degree, knot, controls, xth(i), k, multiplicity, merge(1, r(i), &
                        present(tol)), accepted, knots, candidate, approximate = present(tol))
                else
                    call remove_bounded_knots(degree, knot, controls, xth(i), k, multiplicity, merge(1, r(i), &
                        present(tol)), accepted, knots, candidate, approximate = present(tol))
                end if
                if (accepted == 0) exit
                if (.not. all(ieee_is_finite(candidate))) exit
                if (size(candidate, 2) > ncoord * nline) then
                    if (any(candidate(:, ncoord * nline + 1:) <= 0.0_rk)) exit
                end if
                if (measure) then
                    call roundtrip_control_lines(candidate, ncoord, nline, weight_exponent)
                    if (.not. all(ieee_is_finite(candidate))) exit
                    if (size(candidate, 2) > ncoord * nline) then
                        if (any(candidate(:, ncoord * nline + 1:) <= 0.0_rk)) exit
                    end if
                    restored = evaluated_control_lines(candidate, ncoord, nline)
                    call restrict_spline(knots, degree, restored, lo, hi, restored_knots, common, success = certified)
                    if (.not. certified) exit
                    call move_alloc(common, restored)
                    history = counts
                    history(i) = history(i) + accepted
                    call status%reset()
                    call refine_control_lines(restored_knots, degree, restored, xth(:i), history(:i), status, &
                        bounded = .true.)
                    if (.not. status%ok) exit
                    if (size(restored_knots) /= size(entry_knots)) exit
                    if (any(restored_knots /= entry_knots)) exit
                    trial_bound = control_geometry_bound(entry, restored, ncoord, nline)
                    if (.not. ieee_is_finite(trial_bound)) exit
                    if (present(tol)) then
                        if (trial_bound > tol) exit
                    end if
                    bound = trial_bound
                end if
                counts(i) = counts(i) + accepted
                call move_alloc(knots, knot)
                call move_alloc(candidate, controls)
                if (.not. present(tol)) exit
            end do
        end do
        if (present(error_bound)) error_bound = bound
    end subroutine coarsen_control_lines

    !> Degree reduction with one physical budget against the call-entry geometry.
    !! Local inverse elevation and candidate-only knot removal construct proposals;
    !! re-elevation on a common basis bounds their complete Euclidean deviation.
    pure subroutine reduce_control_lines(knot, degree, xc, wc, nc, dir, t, tol, err, controls, weight_exponent, &
        reduced, error_bound, notice)
        real(rk), allocatable, intent(inout) :: knot(:)
        integer, intent(in) :: degree, nc(:), dir, t
        real(rk), contiguous, intent(in) :: xc(:, :)
        real(rk), intent(in) :: tol
        real(rk), allocatable, intent(in) :: wc(:)
        type(debug), intent(inout) :: err
        real(rk), allocatable, intent(out) :: controls(:, :)
        integer, intent(out) :: weight_exponent, reduced
        real(rk), intent(out) :: error_bound
        type(debug), optional, intent(out) :: notice
        real(rk), allocatable :: reference(:, :), entry_knots(:), entry(:, :), candidate(:, :), knots(:)
        real(rk), allocatable :: common(:, :), common_knots(:), breaks(:)
        integer, allocatable :: missing(:)
        integer :: ncoord, nline, p, n, i
        real(rk) :: trial_bound
        logical :: success, cyclic

        reduced = 0
        error_bound = 0.0_rk
        if (.not. err%ok) return
        if (t < 0 .or. t > degree) then
            call err%set(code = 1132, category = "parameterization", location = "reduce_degree", &
                severity = debug_error, message = "The requested reduction is outside the available degree range.", &
                suggestion = "Use a decrement from zero to the current degree in this direction.")
            return
        end if
        if (.not. ieee_is_finite(tol) .or. tol < 0.0_rk) then
            call err%set(code = 1133, category = "parameterization", location = "reduce_degree", &
                severity = debug_error, message = "Invalid degree reduction tolerance.", &
                suggestion = "Use a finite nonnegative tolerance in model units.")
            return
        end if
        if (t == 0) return
        cyclic = periodic_topology(knot, degree, xc, wc, nc, dir)
        call pack_refinement_controls(xc, wc, nc, dir, controls, weight_exponent, err)
        if (.not. err%ok) return
        ncoord = size(xc, 2)
        nline = product(nc) / nc(dir)
        call prepare_geometry_bound(knot, degree, controls, ncoord, nline, entry_knots, entry, err)
        if (.not. err%ok) return
        breaks = active_knots(entry_knots, size(entry, 1), degree)
        do p = degree, degree - t + 1, -1
            if (cyclic) then
                if (p == 1) then
                    if (present(notice)) call notice%set(code = 1134, category = "parameterization", &
                        location = "reduce_degree", severity = debug_warning, &
                        message = "A periodic direction cannot be reduced below degree one.", &
                        suggestion = "Keep at least degree one in the periodic direction.")
                    exit
                end if
                call reduce_degree_periodic(knot, p, controls, knots, candidate, success)
            else
                call reduce_degree_bounded(knot, p, controls, knots, candidate, success)
            end if
            if (.not. success) then
                call err%set(code = 1135, category = "parameterization", location = "reduce_degree", &
                    severity = debug_error, message = "The reduced control lines could not be constructed.", &
                    suggestion = "Check the active knot intervals and try a smaller reduction.")
                exit
            end if
            if (.not. all(ieee_is_finite(candidate))) then
                call geometry_bound_error(err)
                exit
            end if
            if (size(candidate, 2) > ncoord * nline) then
                if (any(candidate(:, ncoord * nline + 1:) <= 0.0_rk)) then
                    call rejected_weights(notice)
                    exit
                end if
            end if
            call roundtrip_control_lines(candidate, ncoord, nline, weight_exponent)
            if (.not. all(ieee_is_finite(candidate))) then
                call geometry_bound_error(err)
                exit
            end if
            if (size(candidate, 2) > ncoord * nline) then
                if (any(candidate(:, ncoord * nline + 1:) <= 0.0_rk)) then
                    call rejected_weights(notice)
                    exit
                end if
            end if
            reference = evaluated_control_lines(candidate, ncoord, nline)
            call elevate_bounded_degree(degree - p + 1, knots, p - 1, reference, n, common_knots, common, &
                success = success)
            if (success) then
                missing = [(count(entry_knots == breaks(i)) - count(common_knots == breaks(i)), i = 1, size(breaks))]
                call refine_control_lines(common_knots, degree, common, breaks, missing, err, bounded = .true.)
                if (.not. err%ok) exit
                success = size(common_knots) == size(entry_knots)
            end if
            if (success) success = all(common_knots == entry_knots)
            if (.not. success) then
                call geometry_bound_error(err)
                exit
            end if
            trial_bound = control_geometry_bound(entry, common, ncoord, nline)
            if (.not. ieee_is_finite(trial_bound)) then
                call geometry_bound_error(err)
                exit
            end if
            if (trial_bound > tol) then
                if (present(notice)) call notice%set(code = 1136, category = "parameterization", &
                    location = "reduce_degree", severity = debug_warning, &
                    message = "The next degree reduction exceeds the geometry error tolerance.", &
                    suggestion = "Keep the current degree or increase the tolerance in model units.")
                exit
            end if
            call move_alloc(knots, knot)
            call move_alloc(candidate, controls)
            reduced = reduced + 1
            error_bound = trial_bound
        end do
        if (.not. err%ok) then
            reduced = 0
            error_bound = 0.0_rk
        end if

    contains

        pure subroutine rejected_weights(issue)
            type(debug), optional, intent(out) :: issue
            if (present(issue)) call issue%set(code = 1137, category = "parameterization", location = "reduce_degree", &
                severity = debug_warning, message = "The next degree reduction would produce nonpositive weights.", &
                suggestion = "Keep the current degree or adjust the relative weights.")
        end subroutine rejected_weights
    end subroutine reduce_control_lines

    !> Prepare the common bounded reference for physical coarsening error control.
    pure subroutine prepare_geometry_bound(knot, degree, controls, ncoord, nline, knots, reference, err)
        real(rk), contiguous, intent(in) :: knot(:), controls(:, :)
        integer, intent(in) :: degree, ncoord, nline
        real(rk), allocatable, intent(out) :: knots(:), reference(:, :)
        type(debug), intent(inout) :: err
        real(rk), allocatable :: evaluated(:, :)
        logical :: success
        if (any(controls /= 0.0_rk .and. abs(controls) < tiny(1.0_rk))) then
            call geometry_bound_error(err)
            return
        end if
        evaluated = evaluated_control_lines(controls, ncoord, nline)
        call restrict_spline(knot, degree, evaluated, knot(degree + 1), knot(size(controls, 1) + 1), knots, reference, &
            success = success)
        if (.not. success) call geometry_bound_error(err)
    end subroutine prepare_geometry_bound

    pure subroutine geometry_bound_error(err)
        type(debug), intent(inout) :: err
        call err%set(code = 1129, severity = debug_error, category = "parameterization", &
            location = "control_geometry_bound", &
            message = "The physical geometry-error workspace is not representable.", &
            suggestion = "Rescale coordinates, relative weights or the knot parameter domain.")
    end subroutine geometry_bound_error

    !> A5.11 construction: reduce independent Bezier pieces, then restore m-1 knots.
    !! Knot removal is candidate-only; the caller must test the complete physical error.
    pure subroutine reduce_degree_bounded(knot, p, controls, knots, reduced, success)
        real(rk), contiguous, intent(in) :: knot(:), controls(:, :)
        integer, intent(in) :: p
        real(rk), allocatable, intent(out) :: knots(:), reduced(:, :)
        logical, intent(out) :: success
        real(rk), allocatable :: work(:, :), work_knots(:), breaks(:), next(:, :), next_knots(:)
        integer, allocatable :: multiplicity(:)
        integer :: e, n, s, r, removed, first
        type(debug) :: status

        n = size(controls, 1)
        call restrict_spline(knot, p, controls, knot(p + 1), knot(n + 1), work_knots, work, success = success)
        if (.not. success) return
        breaks = active_knots(work_knots, size(work, 1), p)
        multiplicity = [(count(work_knots == breaks(e)), e = 1, size(breaks))]
        call refine_control_lines(work_knots, p, work, breaks, p + 1 - multiplicity, status, bounded = .true.)
        success = status%ok
        if (.not. success) return
        allocate(reduced((size(breaks) - 1) * p, size(controls, 2)))
        do e = 1, size(breaks) - 1
            first = lbound(work, 1) + (e - 1) * (p + 1)
            reduced((e - 1) * p + 1:e * p, :) = reduce_bezier_controls(work(first:first + p, :), p)
        end do
        knots = repelem(breaks, [(p, e = 1, size(breaks))])
        do e = 2, size(breaks) - 1
            r = p + 1 - multiplicity(e)
            if (r == 0) cycle
            s = count(knots == breaks(e))
            n = find_span(size(reduced, 1) - 1, p - 1, breaks(e), knots) + 1
            call remove_bounded_knots(p - 1, knots, reduced, breaks(e), n, s, r, removed, next_knots, next, &
                approximate = .true.)
            success = removed == r
            if (.not. success) return
            call move_alloc(next_knots, knots)
            call move_alloc(next, reduced)
        end do
        success = valid_knot_vector(knots, size(reduced, 1), p - 1)
    end subroutine reduce_degree_bounded

    !> Construct a cyclic reduced-degree candidate from guarded bounded work.
    !! Reinsert vanished seam orbits, then repeat the q trailing control rows.
    !! The caller must bound the final stored candidate against the original.
    !! Degree zero has no native cyclic representation in periodic_topology.
    pure subroutine reduce_degree_periodic(knot, p, controls, knots, reduced, success)
        real(rk), intent(in), contiguous :: knot(:), controls(:, :)
        integer, intent(in) :: p
        real(rk), allocatable, intent(out) :: knots(:), reduced(:, :)
        logical, intent(out) :: success
        real(rk), allocatable :: extended_knots(:), extended(:, :), work_knots(:), work(:, :)
        real(rk), allocatable :: candidate_knots(:), candidate(:, :), seams(:)
        integer, allocatable :: multiplicity(:), insertions(:)
        real(rk) :: a, b, period
        integer :: q, unique, unique_new, guards, n, i, index_, base, shift, first, last, start
        type(debug) :: status

        success = .false.
        allocate(knots(0), reduced(0, size(controls, 2)))
        q = p - 1
        if (q < 1) return
        n = size(controls, 1)
        unique = n - p
        a = knot(p + 1)
        b = knot(n + 1)
        period = b - a
        if (.not. ieee_is_finite(period)) return
        multiplicity = active_knot_multiplicity(knot, n, p)
        unique_new = sum(multiplicity(:size(multiplicity) - 1) - 1)
        if (multiplicity(1) == 1) unique_new = unique_new + 1
        guards = (q + unique_new - 1) / unique_new + 1
        n = (2 * guards + 1) * unique + p
        allocate(extended_knots(n + p + 1), extended(n, size(controls, 2)))
        do i = 1, n
            extended(i, :) = controls(mod(i - 1, unique) + 1, :)
        end do
        do i = 1, size(extended_knots)
            index_ = i - 1 - guards * unique
            base = p + modulo(index_ - p, unique)
            shift = (index_ - base) / unique
            extended_knots(i) = knot(base + 1) + real(shift, rk) * period
            ! Keep the stored central period, including its endpoint traces, literal.
            if (index_ >= 0 .and. index_ < size(knot)) extended_knots(i) = knot(index_ + 1)
        end do
        if (.not. valid_knot_vector(extended_knots, n, p)) return
        call reduce_degree_bounded(extended_knots, p, extended, work_knots, work, success)
        if (.not. success) return
        success = .false.
        if (multiplicity(1) == 1) then
            seams = [(a + real(i, rk) * period, i = -guards + 1, guards)]
            seams(guards) = a
            seams(guards + 1) = b
            if (.not. all(ieee_is_finite(seams))) return
            insertions = [(max(0, 1 - count(work_knots == seams(i))), i = 1, size(seams))]
            call refine_control_lines(work_knots, q, work, seams, insertions, status, bounded = .true.)
            if (.not. status%ok) return
        end if
        first = findloc(work_knots, a, dim = 1)
        last = findloc(work_knots, b, dim = 1)
        start = first - q
        unique_new = last - first
        if (start < 1 .or. unique_new < 1 .or. last + q > size(work_knots)) return
        if (start + unique_new + q - 1 > size(work, 1)) return
        candidate_knots = work_knots(lbound(work_knots, 1) + start - 1:lbound(work_knots, 1) + last + q - 1)
        candidate = work(lbound(work, 1) + start - 1:lbound(work, 1) + start + unique_new + q - 2, :)
        do i = unique_new + 1, size(candidate, 1)
            candidate(i, :) = candidate(mod(i - 1, unique_new) + 1, :)
        end do
        if (.not. periodic_topology(candidate_knots, q, candidate)) return
        call move_alloc(candidate_knots, knots)
        call move_alloc(candidate, reduced)
        success = .true.
    end subroutine reduce_degree_periodic

    !> Invert the Bernstein elevation recurrence inward from both endpoints.
    !! Average the middle estimates for odd p; p=1 uses a constant midpoint.
    pure function reduce_bezier_controls(pc, p) result(qc)
        integer, intent(in) :: p
        real(rk), intent(in) :: pc(:, :)
        real(rk) :: qc(p, size(pc, 2)), right(size(pc, 2)), alpha
        integer :: i
        if (p == 1) then
            qc(1, :) = 0.5_rk * pc(1, :) + 0.5_rk * pc(2, :)
            return
        end if
        qc(1, :) = pc(1, :)
        qc(p, :) = pc(p + 1, :)
        do i = 1, (p - 1) / 2
            alpha = real(i, rk) / real(p, rk)
            qc(i + 1, :) = (pc(i + 1, :) - alpha * qc(i, :)) / (1.0_rk - alpha)
            right = (pc(p - i + 1, :) - alpha * qc(p - i + 1, :)) / (1.0_rk - alpha)
            if (i + 1 == p - i) then
                qc(i + 1, :) = 0.5_rk * qc(i + 1, :) + 0.5_rk * right
            else
                qc(p - i, :) = right
            end if
        end do
    end function reduce_bezier_controls

    !> Include stored-weight quantization before testing or committing a candidate.
    pure subroutine roundtrip_control_lines(controls, ncoord, nline, weight_exponent)
        real(rk), intent(inout) :: controls(:, :)
        integer, intent(in) :: ncoord, nline, weight_exponent
        real(rk) :: weight, restored, point
        integer :: i, line, c, column

        if (size(controls, 2) == ncoord * nline) return
        do line = 1, nline
            do i = 1, size(controls, 1)
                weight = controls(i, ncoord * nline + line)
                restored = scale(scale(weight, weight_exponent), -weight_exponent)
                do c = 1, ncoord
                    column = line + (c - 1) * nline
                    point = controls(i, column) / weight
                    controls(i, column) = scale(fraction(point) * fraction(restored), &
                        exponent(point) + exponent(restored))
                end do
                controls(i, ncoord * nline + line) = restored
            end do
        end do
    end subroutine roundtrip_control_lines

    !> Match the existing evaluator's uniform-weight polynomial classification.
    pure function evaluated_control_lines(controls, ncoord, nline) result(evaluated)
        real(rk), intent(in) :: controls(:, :)
        integer, intent(in) :: ncoord, nline
        real(rk), allocatable :: evaluated(:, :)
        integer :: c

        evaluated = controls
        if (size(controls, 2) == ncoord * nline) return
        if (maxval(controls(:, ncoord * nline + 1:)) /= minval(controls(:, ncoord * nline + 1:))) return
        do c = 1, ncoord
            evaluated(:, (c - 1) * nline + 1:c * nline) = controls(:, (c - 1) * nline + 1:c * nline) / controls(:, &
                ncoord * nline + 1:)
        end do
        evaluated(:, ncoord * nline + 1:) = 1.0_rk
    end function evaluated_control_lines

    !> Bound physical distance for two positive-weight nets on a common basis.
    !! With anchor b, candidate radius R, original (A,w), candidate (B,v):
    !! E = max_i (norm((A_i-w_i*b)-(B_i-v_i*b)) + R*abs(w_i-v_i))/w_i.
    !! Nonnegative tensor basis functions make this a global bound on the active
    !! domain and both traces of full breaks. Each net uses a minimum-weight-one
    !! projective gauge. Centering avoids translation-sized
    !! cancellation. Floating arithmetic is used, not interval certification.
    pure function control_geometry_bound(original, candidate, ncoord, nline) result(bound)
        real(rk), intent(in) :: original(:, :), candidate(:, :)
        integer, intent(in) :: ncoord, nline
        real(rk) :: bound, anchor(ncoord), point(ncoord), residual(ncoord), radius, w, v, ratio, value, wmin, vmin
        integer :: i, line, columns(ncoord)
        logical :: weighted

        bound = ieee_value(1.0_rk, ieee_quiet_nan)
        if (any(shape(original) /= shape(candidate))) return
        weighted = size(original, 2) > ncoord * nline
        if (.not. all(ieee_is_finite(original)) .or. .not. all(ieee_is_finite(candidate))) return
        if (weighted) then
            if (any(original(:, ncoord * nline + 1:) <= 0.0_rk) .or. any(candidate(:, ncoord * nline + 1:) <= &
                0.0_rk)) return
        end if
        wmin = 1.0_rk
        vmin = 1.0_rk
        if (weighted) then
            wmin = minval(original(:, ncoord * nline + 1:))
            vmin = minval(candidate(:, ncoord * nline + 1:))
        end if
        w = 1.0_rk
        if (weighted) w = candidate(1, ncoord * nline + 1)
        anchor = candidate(1, 1:ncoord * nline:nline) / w
        radius = 0.0_rk
        do line = 1, nline
            columns = [(line + (i - 1) * nline, i = 1, ncoord)]
            do i = 1, size(candidate, 1)
                v = 1.0_rk
                if (weighted) v = candidate(i, ncoord * nline + line)
                point = candidate(i, columns) / v - anchor
                if (.not. all(ieee_is_finite(point))) return
                radius = max(radius, scaled_norm(point))
            end do
        end do
        if (.not. ieee_is_finite(radius)) return
        value = 0.0_rk
        do line = 1, nline
            columns = [(line + (i - 1) * nline, i = 1, ncoord)]
            do i = 1, size(original, 1)
                w = 1.0_rk
                v = 1.0_rk
                if (weighted) then
                    w = original(i, ncoord * nline + line)
                    v = candidate(i, ncoord * nline + line)
                end if
                ! Independent projective gauges put each minimum weight at one.
                ratio = scale((fraction(v) / fraction(w)) * (fraction(wmin) / fraction(vmin)), &
                    exponent(v) - exponent(w) + exponent(wmin) - exponent(vmin))
                residual = (original(i, columns) / w - anchor) - ratio * (candidate(i, columns) / v - anchor)
                if (.not. all(ieee_is_finite(residual)) .or. .not. ieee_is_finite(ratio)) return
                value = max(value, scaled_norm(residual) + radius * abs(1.0_rk - ratio))
            end do
        end do
        bound = value
    end function control_geometry_bound

    !> Restrict validated polynomial or homogeneous control lines by full-multiplicity insertion.
    !! The lower endpoint retains its right trace and the upper its left trace.
    !! Original parameter values and interior knots are retained, including C^-1 breaks.
    pure subroutine restrict_spline(knot, degree, controls, a, b, knots, restricted, tmap, success)
        real(rk), intent(in), contiguous :: knot(:), controls(:, :)
        integer, intent(in) :: degree
        real(rk), intent(in) :: a, b
        real(rk), allocatable, intent(out) :: knots(:), restricted(:, :)
        real(rk), allocatable, optional, intent(out) :: tmap(:, :)
        logical, intent(out) :: success
        real(rk), allocatable :: work(:, :), work_knots(:), transform(:, :)
        integer :: first, last, lower, upper, r(2)
        type(debug) :: err

        success = .false.
        allocate(knots(0), restricted(0, size(controls, 2)))
        work_knots = knot
        work = controls
        r = degree + 1 - [compute_multiplicity(knot, a), compute_multiplicity(knot, b)]
        if (present(tmap)) then
            call refine_control_lines(work_knots, degree, work, [a, b], r, err, transform, bounded = .true.)
        else
            call refine_control_lines(work_knots, degree, work, [a, b], r, err, bounded = .true.)
        end if
        if (.not. err%ok) return
        first = findloc(work_knots, a, dim = 1)
        last = findloc(work_knots, b, dim = 1, back = .true.)
        lower = findloc(work_knots, a, dim = 1, back = .true.) - degree
        upper = findloc(work_knots, b, dim = 1) - 1
        knots = work_knots(lbound(work_knots, 1) + first - 1:lbound(work_knots, 1) + last - 1)
        restricted = work(lbound(work, 1) + lower - 1:lbound(work, 1) + upper - 1, :)
        if (present(tmap)) tmap = transform(lower:upper, :)
        success = valid_knot_vector(knots, size(restricted, 1), degree) .and. all(ieee_is_finite(restricted))
    end subroutine restrict_spline

    !> Restrict one tensor direction without sampling or a dense extraction map.
    !! Complete source geometry and a valid direction are caller preconditions.
    !! Output weights retain a common workspace gauge to avoid rounding small
    !! weights independently when restoring the source's arbitrary projective scale.
    pure subroutine restrict_control_net(xc, wc, nc, dir, knot, degree, a, b, knots, xout, wout, err)
        real(rk), intent(in), contiguous :: xc(:, :), knot(:)
        real(rk), allocatable, intent(in) :: wc(:)
        integer, intent(in) :: nc(:), dir, degree
        real(rk), intent(in) :: a, b
        real(rk), allocatable, intent(out) :: knots(:), xout(:, :), wout(:)
        type(debug), intent(inout) :: err
        real(rk), allocatable :: controls(:, :), restricted(:, :)
        integer :: weight_exponent, counts(size(nc))
        logical :: weighted, success

        if (.not. err%ok) return
        call check_parameter_range(a, b, err, [knot(degree + 1), knot(nc(dir) + 1)])
        if (.not. err%ok) return
        weighted = .false.
        if (allocated(wc)) weighted = nonuniform_weights(wc)
        if (weighted) then
            call pack_refinement_controls(xc, wc, nc, dir, controls, weight_exponent, err)
        else
            call pack_refinement_controls(xc, nc = nc, dir = dir, xdir = controls, weight_exponent = weight_exponent, &
                err = err)
        end if
        if (.not. err%ok) return
        call restrict_spline(knot, degree, controls, a, b, knots, restricted, success = success)
        if (success) then
            counts = nc
            counts(dir) = size(restricted, 1)
            call unpack_refinement_controls(restricted, counts, dir, size(xc, 2), 0, xout, wout)
            success = all(ieee_is_finite(xout))
            if (allocated(wout)) success = success .and. valid_weights(wout)
            if (success) return
        end if
        call err%set(code = 1034, category = "geometry", location = "restrict", &
            message = "Restriction could not represent finite controls and positive weights.", &
            suggestion = "Check the knot data or rescale coordinates and relative weights.", severity = debug_error)
    end subroutine restrict_control_net

    !> Contract one tensor direction in homogeneous coordinates, retaining the others in order.
    !! The source geometry and direction must be valid. Only the active degree+1
    !! controls on each line are read; no full homogeneous net or dense operator
    !! is allocated. Coordinate numerators and weight denominators use separate
    !! radix gauges so normalizing a small weight cannot erase a finite control.
    !! Output weights share one representable gauge; lossy subnormal scaling is rejected.
    pure subroutine slice_control_net(xc, wc, nc, dir, knot, degree, xt, wrap_parameter, xout, wout, err)
        real(rk), intent(in), contiguous :: xc(:, :), knot(:)
        real(rk), intent(in) :: xt
        real(rk), allocatable, intent(in) :: wc(:)
        integer, intent(in) :: nc(:), dir, degree
        logical, intent(in) :: wrap_parameter
        real(rk), allocatable, intent(out) :: xout(:, :), wout(:)
        type(debug), intent(inout) :: err
        real(rk) :: n(0:degree)
        integer :: first
        logical :: weighted

        if (.not. err%ok) return
        call basis_bspline_der_order_active(map_parameter(xt, knot, nc(dir), degree, wrap_parameter), knot, nc(dir), &
            degree, 0, first, n)
        if (.not. all(ieee_is_finite(n))) then
            call err%set(code = 1166, category = "parameterization", location = "slice", &
                message = "The slice basis is outside the floating-point range.", &
                suggestion = "Rescale the knot parameter domain.", severity = debug_error)
            return
        end if
        if (.not. ieee_is_finite(xt) .or. sum(n) <= 0.0_rk) then
            call err%set(code = 1167, category = "parameterization", location = "slice", &
                message = &
                "The slice parameter must be finite and inside the active interval unless wrapping is enabled.", &
                suggestion = "Use an active knot endpoint or an interior parameter.", severity = debug_error)
            return
        end if
        weighted = .false.
        if (allocated(wc)) weighted = nonuniform_weights(wc)
        call project_control_layers(xc, wc, nc, dir, first, reshape(n, [1, degree + 1]), weighted, xout, wout, err)
    end subroutine slice_control_net

    !> Sample active isoparametric grid lines in direction order with a common point count.
    !! Valid source knot vectors and counts are required. Within each line family
    !! the lowest remaining parameter direction varies fastest, matching control order.
    pure subroutine isoparametric_grid(knot1, knot2, nc, degree, xt, elemconn, res, knot3)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:)
        real(rk), intent(in), contiguous, optional :: knot3(:)
        integer, intent(in) :: nc(:), degree(:)
        real(rk), allocatable, intent(out) :: xt(:, :)
        integer, allocatable, intent(out) :: elemconn(:, :)
        integer, intent(in), optional :: res
        type :: parameter_axis
            real(rk), allocatable :: knots(:), samples(:)
        end type parameter_axis

        type(parameter_axis) :: axis(size(nc))
        integer :: counts(size(nc)), spans(size(nc)), d, j, a, b, t, intervals, resolution, n, s, r, o, line, q, row, &
            offset

        axis(1)%knots = active_knots(knot1, nc(1), degree(1))
        axis(2)%knots = active_knots(knot2, nc(2), degree(2))
        if (present(knot3)) axis(3)%knots = active_knots(knot3, nc(3), degree(3))
        do d = 1, size(nc)
            counts(d) = size(axis(d)%knots)
        end do
        spans = counts - 1
        intervals = 1
        do d = 1, size(nc)
            a = intervals
            b = spans(d)
            do
                t = mod(a, b)
                if (t == 0) exit
                a = b
                b = t
            end do
            intervals = (intervals / b) * spans(d)
        end do
        resolution = 10
        if (present(res)) resolution = max(2, res)
        intervals = intervals * (resolution - 1)
        n = intervals + 1
        do d = 1, size(nc)
            resolution = intervals / spans(d)
            allocate(axis(d)%samples(n))
            do s = 1, spans(d)
                o = (s - 1) * resolution
                do r = 1, resolution
                    axis(d)%samples(o + r) = axis(d)%knots(s) + (axis(d)%knots(s + 1) - axis(d)%knots(s)) * real(r - &
                        1, rk) / real(resolution, rk)
                end do
            end do
            axis(d)%samples(n) = axis(d)%knots(counts(d))
        end do
        allocate(elemconn(sum(product(counts) / counts), n))
        allocate(xt(size(elemconn, 1) * n, size(nc)))
        row = 0
        do d = 1, size(nc)
            do line = 0, product(counts) / counts(d) - 1
                offset = row * n
                q = line
                do j = 1, size(nc)
                    if (j == d) then
                        xt(offset + 1:offset + n, j) = axis(j)%samples
                    else
                        xt(offset + 1:offset + n, j) = axis(j)%knots(mod(q, counts(j)) + 1)
                        q = q / counts(j)
                    end if
                end do
                row = row + 1
                elemconn(row, :) = [(offset + r, r = 1, n)]
            end do
        end do
    end subroutine isoparametric_grid

    !> Pack any tensor direction as rows, with orthogonal lines then coordinates in columns.
    !! Counts, controls and optional stored weights must describe a valid geometry.
    !! Omitted or unallocated weights select polynomial controls. One radix-power gauge is
    !! shared by the complete homogeneous net and restored by unpacking. Prefer
    !! a gauge keeping every nonzero homogeneous component normal; use subnormal
    !! range only when necessary. An unrepresentable workspace returns empty
    !! Xdir and optionally sets err, before any geometry is changed.
    pure subroutine pack_refinement_controls(xc, wc, nc, dir, xdir, weight_exponent, err)
        real(rk), intent(in) :: xc(:, :)
        real(rk), optional, intent(in) :: wc(:)
        integer, intent(in) :: nc(:), dir
        real(rk), allocatable, intent(out) :: xdir(:, :)
        integer, intent(out) :: weight_exponent
        type(debug), intent(inout), optional :: err
        integer :: stride, nline, point, row, line, c, ncoord, smallest, largest, power, lower, upper
        real(rk) :: weight, value

        stride = product(nc(:dir - 1))
        nline = product(nc) / nc(dir)
        ncoord = size(xc, 2)
        weight_exponent = 0
        packing: block
            if (present(wc)) then
                smallest = minval(exponent(wc))
                largest = maxval(exponent(wc))
                do c = 1, ncoord
                    do point = 1, size(xc, 1)
                        if (xc(point, c) == 0.0_rk) cycle
                        power = exponent(wc(point)) + exponent(xc(point, c)) + exponent(fraction(wc(point)) * &
                            fraction(xc(point, c)))
                        smallest = min(smallest, power)
                        largest = max(largest, power)
                    end do
                end do
                lower = largest - maxexponent(1.0_rk)
                upper = smallest - minexponent(1.0_rk)
                if (lower > upper) upper = upper + digits(1.0_rk) - 1
                if (lower > upper) exit packing
                weight_exponent = max(lower, min(exponent(maxval(wc)), upper))
            end if
            allocate(xdir(nc(dir), nline * (ncoord + merge(1, 0, present(wc)))))
            do point = 1, size(xc, 1)
                row = mod((point - 1) / stride, nc(dir)) + 1
                line = mod(point - 1, stride) + 1 + stride * ((point - 1) / (stride * nc(dir)))
                if (present(wc)) then
                    weight = scale(wc(point), -weight_exponent)
                    if (.not. ieee_is_finite(weight) .or. weight <= 0.0_rk) exit packing
                    xdir(row, line + ncoord * nline) = weight
                end if
                do c = 1, ncoord
                    value = xc(point, c)
                    if (present(wc)) value = scale(fraction(value) * fraction(wc(point)), &
                        exponent(value) + exponent(wc(point)) - weight_exponent)
                    if (.not. ieee_is_finite(value) .or. (value == 0.0_rk .and. xc(point, c) /= 0.0_rk)) exit packing
                    xdir(row, line + (c - 1) * nline) = value
                end do
            end do
            return
        end block packing
        if (allocated(xdir)) deallocate(xdir)
        allocate(xdir(0, 0))
        if (present(err)) call err%set(code = 1130, severity = debug_error, category = "parameterization", &
            location = "pack_refinement_controls", &
            message = "The homogeneous refinement workspace is outside the floating-point range.", &
            suggestion = "Rescale coordinates or reduce the relative weight range before refinement.")
    end subroutine pack_refinement_controls

    !> Reverse the tensor layout and dehomogenize when a final weight component is present.
    !! The layout and positive homogeneous weights must match the supplied counts.
    !! Polynomial input leaves Wc unallocated, for forwarding to optional weight arguments.
    pure subroutine unpack_refinement_controls(xdir, nc, dir, ncoord, weight_exponent, xc, wc)
        real(rk), intent(in) :: xdir(:, :)
        integer, intent(in) :: nc(:), dir, ncoord, weight_exponent
        real(rk), allocatable, intent(out) :: xc(:, :), wc(:)
        integer :: stride, nline, point, row, line, c
        real(rk) :: weight
        logical :: weighted

        stride = product(nc(:dir - 1))
        nline = product(nc) / nc(dir)
        weighted = size(xdir, 2) > ncoord * nline
        allocate(xc(product(nc), ncoord))
        if (weighted) allocate(wc(product(nc)))
        do point = 1, size(xc, 1)
            row = mod((point - 1) / stride, nc(dir)) + 1
            line = mod(point - 1, stride) + 1 + stride * ((point - 1) / (stride * nc(dir)))
            weight = 1.0_rk
            if (weighted) then
                weight = xdir(row, line + ncoord * nline)
                wc(point) = scale(weight, weight_exponent)
            end if
            do c = 1, ncoord
                xc(point, c) = xdir(row, line + (c - 1) * nline) / weight
            end do
        end do
    end subroutine unpack_refinement_controls

    !> Lift a directional refinement map into the stored tensor control order.
    !! Bs=D_new^(-1)*A_tensor*D_old maps Euclidean controls at fixed weights;
    !! B=Bs (x) I_ncoord uses point-major coordinate packing. Unallocated weights
    !! represent a polynomial space. Counts and weights must match the map.
    !! Only requested outputs allocate; B alone does not require a dense Bs.
    pure subroutine refinement_operators(a, nc_old, nc_new, dir, ncoord, wc_old, wc_new, coordinate_map, scalar_map)
        real(rk), intent(in) :: a(:, :)
        integer, intent(in) :: nc_old(:), nc_new(:), dir, ncoord
        real(rk), allocatable, intent(in) :: wc_old(:), wc_new(:)
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :), scalar_map(:, :)
        real(rk) :: value
        integer :: stride, blocks, block_, lane, i, j, row, col, c, nrow, ncol

        stride = product(nc_old(:dir - 1))
        blocks = product(nc_old(dir + 1:))
        nrow = product(nc_new)
        ncol = product(nc_old)
        if (present(coordinate_map)) allocate(coordinate_map(nrow * ncoord, ncol * ncoord), source = 0.0_rk)
        if (present(scalar_map)) allocate(scalar_map(nrow, ncol), source = 0.0_rk)
        do j = 1, size(a, 2)
            do i = 1, size(a, 1)
                if (a(i, j) == 0.0_rk) cycle
                do block_ = 0, blocks - 1
                    do lane = 1, stride
                        row = lane + stride * (i - 1 + size(a, 1) * block_)
                        col = lane + stride * (j - 1 + size(a, 2) * block_)
                        value = a(i, j)
                        if (allocated(wc_old)) value = scale(fraction(value) * fraction(wc_old(col)) / &
                            fraction(wc_new(row)), exponent(value) + exponent(wc_old(col)) - exponent(wc_new(row)))
                        if (present(scalar_map)) scalar_map(row, col) = value
                        if (present(coordinate_map)) then
                            do c = 1, ncoord
                                coordinate_map((row - 1) * ncoord + c, (col - 1) * ncoord + c) = value
                            end do
                        end if
                    end do
                end do
            end do
        end do
    end subroutine refinement_operators

    ! Sparse refinement of whole clamped edges and tensor-product faces.

    !> Oslo refinement evaluates the coarse blossom at fine(i+1), ..., fine(i+p) to obtain Q_i.
    !! Both input vectors are ascending. CSR rows and columns retain their original
    !! fine and coarse storage orders, including when the edge orientation reverses.
    !! [Lyche, A note on the Oslo algorithm, Eq. 1](https://doi.org/10.1016/0010-4485%2888%2990118-2).
    pure subroutine nested_edge_transfer(coarse, fine, degree, rowptr, col, val, ok, reverse)
        real(rk), contiguous, intent(in) :: coarse(:), fine(:)
        integer, intent(in) :: degree
        integer, allocatable, intent(out) :: rowptr(:), col(:)
        real(rk), allocatable, intent(out) :: val(:)
        logical, intent(out) :: ok
        logical, optional, intent(in) :: reverse
        real(rk) :: k(size(coarse)), a(0:degree), ends(2, 2), point(2), det, lo, hi, x, left, right
        integer :: nc, nf, i, j, h, m, power, span, r, b, first, last, step
        logical :: backward, same_domain

        ok = .false.
        nc = size(coarse) - degree - 1
        nf = size(fine) - degree - 1
        if (nf < nc .or. .not. valid_knot_vector(coarse, nc, degree) .or. .not. valid_knot_vector(fine, nf, &
            degree)) return
        if (coarse(1) /= coarse(degree + 1) .or. coarse(nc + 1) /= coarse(size(coarse))) return
        if (fine(1) /= fine(degree + 1) .or. fine(nf + 1) /= fine(size(fine))) return
        backward = .false.
        if (present(reverse)) backward = reverse
        first = merge(size(coarse), 1, backward)
        last = size(coarse) + 1 - first
        step = merge(-1, 1, backward)
        ends(:, 1) = [coarse(first), fine(1)]
        ends(:, 2) = [coarse(last), fine(size(fine))]
        same_domain = all(ends(1, :) == ends(2, :))

        ! Embed the coarse knot multiset in the fine vector. Exact determinants
        ! distinguish adjacent representable knots even on reflected or rescaled axes.
        j = 1
        do i = 1, size(coarse)
            h = first + (i - 1) * step
            do
                if (j > size(fine)) return
                if (same_domain) then
                    if (coarse(h) == fine(j)) exit
                else
                    point = [coarse(h), fine(j)]
                    if (all(point == ends(:, 1)) .or. all(point == ends(:, 2))) exit
                    call affine_knot_residual(ends(:, 1), ends(:, 2), point, det, power)
                    if (det == 0.0_rk) exit
                end if
                j = j + 1
            end do
            k(i) = fine(j)
            j = j + 1
        end do

        if (nf == nc) then
            rowptr = [(i, i = 1, nf + 1)]
            col = [(merge(nc + 1 - i, i, backward), i = 1, nf)]
            allocate(val(nf), source = 1.0_rk)
            ok = .true.
            return
        end if
        if (nf > (huge(nf) - 1) / (degree + 1)) return
        allocate(rowptr(nf + 1), col(nf * (degree + 1)), val(nf * (degree + 1)))
        span = degree + 1
        m = 0
        do i = 1, nf
            do while (k(span + 1) <= fine(i))
                span = span + 1
            end do
            a = 0.0_rk
            a(degree) = 1.0_rk
            do r = 1, degree
                x = fine(i + r)
                do b = degree - r + 1, degree
                    if (a(b) == 0.0_rk) cycle
                    h = span - degree + b
                    lo = k(h)
                    hi = k(h + r)
                    left = a(b) * interval_ratio(x, hi, lo, hi)
                    right = a(b) * interval_ratio(lo, x, lo, hi)
                    if ((x < hi .and. left == 0.0_rk) .or. (x > lo .and. right == 0.0_rk)) then
                        deallocate(rowptr, col, val)
                        return
                    end if
                    a(b - 1) = a(b - 1) + left
                    a(b) = right
                end do
            end do
            rowptr(i) = m + 1
            do b = 0, degree
                j = merge(degree - b, b, backward)
                if (a(j) == 0.0_rk) cycle
                h = span - degree + j
                m = m + 1
                col(m) = merge(nc + 1 - h, h, backward)
                val(m) = a(j)
            end do
        end do
        rowptr(nf + 1) = m + 1
        col = col(:m)
        val = val(:m)
        ok = .true.
    end subroutine nested_edge_transfer

    !> Form T(i,j)=T1(i1,j1)*T2(i2,j2) from successful Oslo transfers.
    !! The axis list is in common tangent order. Rows follow the fine patch's native
    !! order and columns increase in the coarse patch's native order within each row.
    !! With one tangent, the existing CSR arrays move directly to the outputs.
    pure subroutine tensor_transfer(axis, ncoarse, swap_coarse, swap_fine, rowptr, col, val, ok)
        type(axis_transfer), intent(inout) :: axis(:)
        integer, intent(in) :: ncoarse(:)
        logical, intent(in) :: swap_coarse, swap_fine
        integer, allocatable, intent(out) :: rowptr(:), col(:)
        real(rk), allocatable, intent(out) :: val(:)
        logical, intent(out) :: ok
        integer :: c, f, nfine(2), i(2), nnz, row, fast, slow, m

        ok = .false.
        if (size(axis) == 1) then
            call move_alloc(axis(1)%ptr, rowptr)
            call move_alloc(axis(1)%col, col)
            call move_alloc(axis(1)%val, val)
        else
            if (size(axis) /= 2 .or. size(ncoarse) /= 2) return
            nfine = [size(axis(1)%ptr) - 1, size(axis(2)%ptr) - 1]
            if (size(axis(1)%val) > (huge(nnz) - 1) / size(axis(2)%val)) return
            nnz = size(axis(1)%val) * size(axis(2)%val)
            allocate(rowptr(product(nfine) + 1), col(nnz), val(nnz))
            c = merge(2, 1, swap_coarse) ! Fast native coarse tangent.
            f = merge(2, 1, swap_fine) ! Fast native fine tangent.
            m = 0
            do row = 1, product(nfine)
                rowptr(row) = m + 1
                i(f) = mod(row - 1, nfine(f)) + 1
                i(3 - f) = (row - 1) / nfine(f) + 1
                do slow = axis(3 - c)%ptr(i(3 - c)), axis(3 - c)%ptr(i(3 - c) + 1) - 1
                    do fast = axis(c)%ptr(i(c)), axis(c)%ptr(i(c) + 1) - 1
                        m = m + 1
                        col(m) = axis(c)%col(fast) + ncoarse(c) * (axis(3 - c)%col(slow) - 1)
                        val(m) = axis(c)%val(fast) * axis(3 - c)%val(slow)
                        if (val(m) == 0.0_rk) then
                            deallocate(rowptr, col, val)
                            return
                        end if
                    end do
                end do
            end do
            rowptr(size(rowptr)) = m + 1
        end if
        ok = .true.
    end subroutine tensor_transfer

    !> Elevate a verified periodic spline without replacing its cyclic topology.
    !!
    !! The periodic coefficients are extended over guarded periods, the resulting
    !! bounded workspace is elevated by Algorithm A5.9, and one interior period
    !! with \(p+t\) exterior knots is extracted. Because the extracted period is
    !! separated from the artificial clamped boundaries by at least the elevated
    !! support width, its coefficients are the cyclic degree-elevated
    !! representation. Repeated trailing rows are assigned from the leading rows
    !! exactly after the floating-point transformation.
    pure subroutine elevate_periodic_degree(t, knot, degree, xcw, nc_new, knot_new, xcw_new, tmap, success)
        integer, intent(in) :: t
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: degree
        real(rk), intent(in), contiguous :: xcw(:, :)
        integer, intent(out) :: nc_new
        real(rk), allocatable, intent(out) :: knot_new(:)
        real(rk), allocatable, intent(out) :: xcw_new(:, :)
        real(rk), allocatable, intent(out), optional :: tmap(:, :)
        logical, intent(out), optional :: success

        real(rk), allocatable :: knot_extended(:), knot_elevated(:)
        real(rk), allocatable :: xcw_extended(:, :), xcw_elevated(:, :), textended(:, :)
        real(rk) :: a, b, period, tol
        integer :: nc, elevated_degree, unique_count, guard_periods, period_count
        integer :: nc_extended, infinite_index, base_index, shift
        integer :: i, j, first_knot, first_start, first_end, unique_new
        logical :: ok

        if (present(success)) success = .false.
        nc = size(xcw, 1)
        nc_new = 0
        if (t < 1 .or. .not. periodic_topology(knot, degree, xcw)) then
            allocate(knot_new(0), xcw_new(0, size(xcw, 2)))
            if (present(tmap)) allocate(tmap(0, 0))
            return
        end if

        elevated_degree = degree + t
        unique_count = nc - degree
        guard_periods = (elevated_degree + unique_count - 1) / unique_count + 1
        period_count = 2 * guard_periods + 1
        nc_extended = period_count * unique_count + degree
        a = knot(degree + 1)
        b = knot(nc + 1)
        period = b - a

        allocate(knot_extended(nc_extended + degree + 1))
        allocate(xcw_extended(nc_extended, size(xcw, 2)))
        do concurrent (i = 1:nc_extended)
            xcw_extended(i, :) = xcw(mod(i - 1, unique_count) + 1, :)
        end do
        do concurrent (i = 1:size(knot_extended)) local(infinite_index, base_index, shift)
            infinite_index = i - 1 - guard_periods * unique_count
            base_index = degree + modulo(infinite_index - degree, unique_count)
            shift = (infinite_index - base_index) / unique_count
            knot_extended(i) = knot(base_index + 1) + real(shift, rk) * period
        end do

        if (present(tmap)) then
            call elevate_bounded_degree(t = t, knot = knot_extended, degree = degree, xcw = xcw_extended, &
                nc_new = nc_extended, knot_new = knot_elevated, xcw_new = xcw_elevated, tmap = textended, success = ok)
        else
            call elevate_bounded_degree(t = t, knot = knot_extended, degree = degree, xcw = xcw_extended, &
                nc_new = nc_extended, knot_new = knot_elevated, xcw_new = xcw_elevated, success = ok)
        end if
        if (.not. ok) then
            allocate(knot_new(0), xcw_new(0, size(xcw, 2)))
            if (present(tmap)) allocate(tmap(0, 0))
            return
        end if

        tol = knot_tolerance(knot_elevated, 1, size(knot_elevated))
        first_start = 0
        first_end = 0
        do i = 1, size(knot_elevated)
            if (first_start == 0 .and. abs(knot_elevated(i) - a) <= tol) first_start = i
            if (first_end == 0 .and. abs(knot_elevated(i) - b) <= tol) first_end = i
        end do
        first_knot = first_start - elevated_degree
        unique_new = first_end - first_start
        nc_new = unique_new + elevated_degree
        if (first_start < 1 .or. first_end <= first_start .or. first_knot < 1 .or. &
            first_end + elevated_degree > size(knot_elevated) .or. first_knot + nc_new - 1 > size(xcw_elevated, 1)) then
            nc_new = 0
            allocate(knot_new(0), xcw_new(0, size(xcw, 2)))
            if (present(tmap)) allocate(tmap(0, 0))
            return
        end if

        knot_new = knot_elevated(first_knot:first_end + elevated_degree)
        xcw_new = xcw_elevated(first_knot:first_knot + nc_new - 1, :)
        xcw_new(unique_new + 1:nc_new, :) = xcw_new(1:elevated_degree, :)

        if (present(tmap)) then
            allocate(tmap(nc_new, nc), source = 0.0_rk)
            do j = 1, size(xcw_extended, 1)
                i = mod(j - 1, unique_count) + 1
                tmap(:, i) = tmap(:, i) + textended(first_knot:first_knot + nc_new - 1, j)
            end do
            tmap(unique_new + 1:nc_new, :) = tmap(1:elevated_degree, :)
            xcw_new = matmul(tmap, xcw)
        end if

        if (.not. valid_knot_vector(knot_new, nc_new, elevated_degree) .or. .not. periodic_topology(knot_new, &
            elevated_degree, xcw_new)) then
            nc_new = 0
            deallocate(knot_new, xcw_new)
            allocate(knot_new(0), xcw_new(0, size(xcw, 2)))
            if (present(tmap)) then
                deallocate(tmap)
                allocate(tmap(0, 0))
            end if
            return
        end if

        if (present(success)) success = .true.
    end subroutine elevate_periodic_degree

    !> Insert a knot while retaining a verified cyclic B-spline representation.
    !!
    !! This is repeated Boehm insertion with Dierckx's periodic boundary update.
    !! After each insertion, the \(p\) exterior knots and repeated coefficient
    !! rows on the affected side are regenerated from the opposite side of the
    !! period. The result therefore satisfies `periodic_topology` rather than
    !! merely preserving the mapping on the active interval. `T`, when requested,
    !! includes these cyclic row identifications and satisfies
    !! `Qw=matmul(T,Pw)`.
    !!
    !! The seam multiplicity must remain at most \(p\); a full \(C^{-1}\) break
    !! is not a periodic topology. Inputs and outputs follow the zero-based
    !! bounds of `insert_knot`.
    !!
    !! **References:**
    !!
    !! - W. Boehm, "Inserting New Knots into B-Spline Curves,"
    !!   *Computer-Aided Design* 12 (1980), 199--201.
    !!   [doi:10.1016/0010-4485(80)90154-2](https://doi.org/10.1016/0010-4485(80)90154-2).
    !! - P. Dierckx, *Curve and Surface Fitting with Splines*, Oxford
    !!   University Press, 1993, periodic knot insertion.
    pure subroutine insert_periodic_knot(p, up, pw, u, k, s, r, nq, uq, qw, t)
        integer, intent(in) :: p
            !! Polynomial degree.
        real(rk), intent(in), contiguous :: up(0:)
            !! Verified periodic knot vector.
        real(rk), intent(in), contiguous :: pw(0:, :)
            !! Periodic homogeneous or polynomial control variables.
        real(rk), intent(in) :: u
            !! Knot value in the active interval.
        integer, intent(in) :: k
            !! Initial zero-based span containing `u`.
        integer, intent(in) :: s
            !! Initial multiplicity of `u`.
        integer, intent(in) :: r
            !! Nonnegative insertion count.
        integer, intent(out) :: nq
            !! New highest zero-based control index.
        real(rk), allocatable, intent(out) :: uq(:)
            !! Refined periodic knot vector.
        real(rk), allocatable, intent(out) :: qw(:, :)
            !! Refined periodic control variables.
        real(rk), allocatable, intent(out), optional :: t(:, :)
            !! Optional periodic refinement transformation.

        real(rk), allocatable :: knot_work(:), knot_step(:)
        real(rk), allocatable :: control_work(:, :), control_step(:, :)
        real(rk), allocatable :: twork(:, :), tstep(:, :), tcomposed(:, :)
        real(rk) :: period
        integer :: insertion, span, multiplicity, nc_step, unique_count

        nq = -1
        if (p < 1 .or. r < 0 .or. .not. ieee_is_finite(u) .or. .not. periodic_topology(up, p, pw)) then
            allocate(uq(0:-1), qw(0:-1, size(pw, 2)))
            if (present(t)) allocate(t(0:-1, 0:-1))
            return
        end if
        if (k /= find_span(size(pw, 1) - 1, p, u, up) .or. s /= compute_multiplicity(up, u) .or. s + r > p) then
            allocate(uq(0:-1), qw(0:-1, size(pw, 2)))
            if (present(t)) allocate(t(0:-1, 0:-1))
            return
        end if
        if (r == 0) then
            if (present(t)) then
                call insert_knot(p = p, up = up, pw = pw, u = u, k = k, s = s, r = 0, nq = nq, uq = uq, qw = qw, t = t)
            else
                call insert_knot(p = p, up = up, pw = pw, u = u, k = k, s = s, r = 0, nq = nq, uq = uq, qw = qw)
            end if
            return
        end if

        knot_work = up
        control_work = pw
        if (present(t)) then
            allocate(twork(size(pw, 1), size(pw, 1)), source = 0.0_rk)
            do concurrent (integer :: i = 1:size(pw, 1))
                twork(i, i) = 1.0_rk
            end do
        end if

        do insertion = 1, r
            span = find_span(size(control_work, 1) - 1, p, u, knot_work)
            multiplicity = compute_multiplicity(knot_work, u)
            if (present(t)) then
                call insert_knot(p = p, up = knot_work, pw = control_work, u = u, k = span, s = multiplicity, r = 1, &
                    nq = nq, uq = knot_step, qw = control_step, t = tstep)
            else
                call insert_knot(p = p, up = knot_work, pw = control_work, u = u, k = span, s = multiplicity, r = 1, &
                    nq = nq, uq = knot_step, qw = control_step)
            end if

            nc_step = size(control_step, 1)
            unique_count = nc_step - p
            period = knot_step(nc_step) - knot_step(p)

            if (span >= nc_step - p - 1) then
                knot_step(0:p - 1) = knot_step(nc_step - p:nc_step - 1) - period
                control_step(0:p - 1, :) = control_step(unique_count:unique_count + p - 1, :)
                if (present(t)) tstep(0:p - 1, :) = tstep(unique_count:unique_count + p - 1, :)
            end if
            if (span <= 2 * p - 1) then
                knot_step(size(knot_step) - p:size(knot_step) - 1) = knot_step(p + 1:2 * p) + period
                control_step(unique_count:unique_count + p - 1, :) = control_step(0:p - 1, :)
                if (present(t)) tstep(unique_count:unique_count + p - 1, :) = tstep(0:p - 1, :)
            end if

            if (present(t)) then
                call sparse_left_matmul(a = tstep, b = twork, c = tcomposed)
                call move_alloc(tcomposed, twork)
            end if
            call move_alloc(knot_step, knot_work)
            call move_alloc(control_step, control_work)
        end do

        if (.not. periodic_topology(knot_work, p, control_work)) then
            nq = -1
            allocate(uq(0:-1), qw(0:-1, size(pw, 2)))
            if (present(t)) allocate(t(0:-1, 0:-1))
            return
        end if

        nq = size(control_work, 1) - 1
        call move_alloc(knot_work, uq)
        call move_alloc(control_work, qw)
        if (present(t)) call move_alloc(twork, t)
    end subroutine insert_periodic_knot

    !> Insert a knot without changing the represented homogeneous geometry.
    !!
    !! For `s+r<=p`, this is Algorithm A5.1 of Piegl and Tiller, equivalent to
    !! repeated Boehm knot insertion. The `s+r=p+1` extension first applies the
    !! standard insertion through multiplicity \(p\), then duplicates the
    !! interface control row to represent the same two one-sided pieces in a
    !! discontinuous \(C^{-1}\) space. Arrays use the algorithm's zero-based
    !! bounds. When requested, `T` satisfies `Qw=matmul(T,Pw)` and can transform
    !! any field in the same spline space. `r=0` returns the exact identity
    !! operation.
    !!
    pure recursive subroutine insert_knot(p, up, pw, u, k, s, r, nq, uq, qw, t)
        integer, intent(in) :: p
            !! Polynomial degree.
        integer, intent(in) :: k
            !! Zero-based span containing `u`.
        integer, intent(in) :: s
            !! Existing multiplicity of `u`.
        integer, intent(in) :: r
            !! Number of insertions, satisfying `s+r<=p+1`.
        real(rk), intent(in), contiguous :: up(0:)
            !! Original valid knot vector, lower bound zero.
        real(rk), intent(in), contiguous :: pw(0:, :)
            !! Original homogeneous or polynomial control variables by row.
        real(rk), intent(in) :: u
            !! Knot value to insert.
        real(rk), allocatable, intent(out) :: uq(:)
            !! Refined knot vector.
        real(rk), allocatable, intent(out) :: qw(:, :)
            !! Refined control variables.
        integer, intent(out) :: nq
            !! New highest zero-based control index; `-1` signals invalid input.
        real(rk), allocatable, intent(out), optional :: t(:, :)
            !! Optional refinement transformation.

        real(rk), allocatable :: rw(:, :), utemp(:), qtemp(:, :), ttemp(:, :)
        real(rk) :: alpha
        integer :: i, j, l, mp, d, np, lf, bw, nq_temp, k_full, shared, span

        d = size(pw, 2)
        np = size(pw, 1) - 1
        mp = np + p + 1
        nq = -1

        if (p < 0 .or. np < p .or. d < 1 .or. size(up) /= np + p + 2 .or. k < p .or. s < 0 .or. s > p + 1 .or. &
            k - s > np .or. r < 0 .or. s + r > p + 1 .or. .not. valid_knot_vector(up, np + 1, p) .or. &
            .not. all(ieee_is_finite(pw)) .or. .not. ieee_is_finite(u)) then
            allocate(uq(0:-1), qw(0:-1, d))
            if (present(t)) allocate(t(0:-1, 0:-1))
            return
        end if

        if (r == 0) then
            nq = np
            allocate(uq(0:mp), qw(0:np, d))
            uq = up
            qw = pw
            if (present(t)) then
                allocate(t(0:np, 0:np), source = 0.0_rk)
                do concurrent (i = 0:np)
                    t(i, i) = 1.0_rk
                end do
            end if
            return
        end if

        ! Insertion follows the last stored occurrence, while evaluation uses
        ! the interior trace at a closed endpoint with exterior or repeated knots.
        span = k
        do while (span < mp)
            if (up(span + 1) > u) exit
            span = span + 1
        end do
        if (up(span) > u .or. span - s > np) then
            allocate(uq(0:-1), qw(0:-1, d))
            if (present(t)) allocate(t(0:-1, 0:-1))
            return
        end if

        if (s + r == p + 1) then
            if (r > 1) then
                if (present(t)) then
                    call insert_knot(p = p, up = up, pw = pw, u = u, k = span, s = s, r = r - 1, nq = nq_temp, &
                        uq = utemp, qw = qtemp, t = ttemp)
                else
                    call insert_knot(p = p, up = up, pw = pw, u = u, k = span, s = s, r = r - 1, nq = nq_temp, &
                        uq = utemp, qw = qtemp)
                end if
            else
                nq_temp = np
                allocate(utemp(0:mp), qtemp(0:np, d))
                utemp = up
                qtemp = pw
                if (present(t)) then
                    allocate(ttemp(0:np, 0:np), source = 0.0_rk)
                    do concurrent (i = 0:np)
                        ttemp(i, i) = 1.0_rk
                    end do
                end if
            end if

            nq = nq_temp + 1
            k_full = span + r - 1
            shared = k_full - p
            allocate(uq(0:mp + r), qw(0:nq, d))
            uq(0:k_full) = utemp(0:k_full)
            uq(k_full + 1) = u
            uq(k_full + 2:mp + r) = utemp(k_full + 1:mp + r - 1)
            qw(0:shared, :) = qtemp(0:shared, :)
            qw(shared + 1, :) = qtemp(shared, :)
            qw(shared + 2:nq, :) = qtemp(shared + 1:nq - 1, :)
            if (present(t)) then
                allocate(t(0:nq, 0:np))
                t(0:shared, :) = ttemp(0:shared, :)
                t(shared + 1, :) = ttemp(shared, :)
                t(shared + 2:nq, :) = ttemp(shared + 1:nq - 1, :)
            end if
            return
        end if

        nq = np + r

        allocate(uq(0:mp + r))
        allocate(qw(0:nq, 1:d))
        allocate(rw(0:p, 1:d))

        uq(0:span) = up(0:span)
        uq(span + 1:span + r) = u
        uq(span + 1 + r:mp + r) = up(span + 1:mp)
        qw(0:span - p, :) = pw(0:span - p, :)
        qw(span - s + r:np + r, :) = pw(span - s:np, :)
        rw(0:p - s, :) = pw(span - p:span - s, :)
        if (present(t)) then
            allocate(t(0:nq, 0:np), source = 0.0_rk)
            do concurrent (i = 0:span - p)
                t(i, i) = 1.0_rk
            end do
            do concurrent (i = span - s + r:nq)
                t(i, i - r) = 1.0_rk
            end do
            lf = span - p + r
            bw = p - s
            do concurrent (i = 0:bw)
                t(lf + i, span - p + i) = 1.0_rk
            end do
        end if
        do j = 1, r
            l = span - p + j
            do i = 0, p - j - s
                alpha = (u - up(l + i)) / (up(i + span + 1) - up(l + i))
                rw(i, :) = alpha * rw(i + 1, :) + (1.0_rk - alpha) * rw(i, :)
                if (present(t)) then
                    t(lf + i, :) = alpha * t(lf + i + 1, :) + (1.0_rk - alpha) * t(lf + i, :)
                end if
            end do
            qw(l, :) = rw(0, :)
            qw(span + r - j - s, :) = rw(p - j - s, :)
            if (present(t)) then
                t(l, :) = t(lf + 0, :)
                t(span + r - j - s, :) = t(lf + (p - j - s), :)
            end if
        end do
        qw(l + 1:span - s - 1, :) = rw(1:span - s - 1 - l, :)
    end subroutine insert_knot

    !> Elevate a spline degree while preserving bounded or periodic topology.
    !!
    !! Homogeneous coordinates must be supplied for rational geometry. A
    !! representation satisfying `periodic_topology` is elevated cyclically:
    !! each seam and interior multiplicity increases by `degree_steps`, the knot extension
    !! remains periodic, and the final elevated-degree control rows repeat the
    !! first rows. Other valid inputs are elevated on their active interval; a
    !! non-clamped bounded representation is first restricted to an equivalent
    !! open-clamped representation.
    !!
    !! `Tmap`, when requested, satisfies `Xcw_new=matmul(Tmap,Xcw)` for either
    !! topology. `degree_steps=0` is the exact identity. Invalid input returns empty arrays
    !! and `success=.false.` when present.
    !!
    !! **References:**
    !!
    !! - H. Prautzsch, "Degree Elevation of B-Spline Curves,"
    !!   *Computer Aided Geometric Design* 1 (1984), 193--198.
    !!   [doi:10.1016/0167-8396(84)90031-1](https://doi.org/10.1016/0167-8396(84)90031-1).
    !! - L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., Springer, 1997,
    !!   Algorithm A5.9.
    !!
    pure subroutine elevate_degree(degree_steps, knot, degree, xcw, nc_new, knot_new, xcw_new, tmap, success)
        integer, intent(in) :: degree_steps
            !! Nonnegative number of degree elevations.
        real(rk), intent(in), contiguous :: xcw(:, :)
            !! Original control variables, one point per row.
        real(rk), intent(in), contiguous :: knot(:)
            !! Original valid knot vector.
        integer, intent(in) :: degree
            !! Original polynomial degree.
        integer, intent(out) :: nc_new
            !! New control-point count.
        real(rk), allocatable, intent(out) :: xcw_new(:, :)
            !! Elevated control variables.
        real(rk), allocatable, intent(out) :: knot_new(:)
            !! Elevated knot vector.
        real(rk), allocatable, intent(out), optional :: tmap(:, :)
            !! Optional transformation satisfying `Xcw_new=matmul(Tmap,Xcw)`.
        logical, intent(out), optional :: success
            !! Optional operation status.

        if (degree_steps > 0 .and. periodic_topology(knot, degree, xcw)) then
            call elevate_periodic_degree(degree_steps, knot, degree, xcw, nc_new, knot_new, xcw_new, tmap, success)
        else
            call elevate_bounded_degree(degree_steps, knot, degree, xcw, nc_new, knot_new, xcw_new, tmap, success)
        end if
    end subroutine elevate_degree

    !> Elevate a bounded spline after periodic topology has been excluded.
    !!
    !! Open-clamped input is elevated directly. Any other valid representation
    !! is restricted to an equivalent open-clamped representation on its active
    !! interval before Algorithm A5.9 is applied.
    pure subroutine elevate_bounded_degree(t, knot, degree, xcw, nc_new, knot_new, xcw_new, tmap, success)
        integer, intent(in) :: t, degree
        real(rk), intent(in), contiguous :: xcw(:, :), knot(:)
        integer, intent(out) :: nc_new
        real(rk), allocatable, intent(out) :: xcw_new(:, :), knot_new(:)
        real(rk), allocatable, intent(out), optional :: tmap(:, :)
        logical, intent(out), optional :: success
        real(rk), allocatable :: clamped(:, :), clamped_knots(:), telev(:, :), composed(:, :)
        integer :: nc
        logical :: open_knot, ok

        if (present(success)) success = .false.
        nc = size(xcw, 1)
        nc_new = 0
        if (t < 0 .or. size(xcw, 2) < 1 .or. .not. valid_knot_vector(knot, nc, degree) .or. &
            .not. all(ieee_is_finite(xcw))) then
            allocate(knot_new(0), xcw_new(0, size(xcw, 2)))
            if (present(tmap)) tmap = eye(0)
            return
        end if
        if (t == 0) then
            nc_new = nc
            knot_new = knot
            xcw_new = xcw
            if (present(tmap)) tmap = eye(nc)
            if (present(success)) success = .true.
            return
        end if
        open_knot = all(knot(1:degree + 1) == knot(degree + 1)) .and. all(knot(nc + 1:nc + degree + 1) == knot(nc + 1))
        if (open_knot) then
            call elevate_open_degree(t, knot, degree, xcw, nc_new, knot_new, xcw_new, tmap)
        else
            call restrict_spline(knot, degree, xcw, knot(degree + 1), knot(nc + 1), clamped_knots, clamped, tmap, ok)
            if (.not. ok) then
                allocate(knot_new(0), xcw_new(0, size(xcw, 2)))
                if (present(tmap)) tmap = eye(0)
                return
            end if
            if (present(tmap)) then
                call elevate_open_degree(t, clamped_knots, degree, clamped, nc_new, knot_new, xcw_new, telev)
                call sparse_left_matmul(telev, tmap, composed)
                call move_alloc(composed, tmap)
            else
                call elevate_open_degree(t, clamped_knots, degree, clamped, nc_new, knot_new, xcw_new)
            end if
        end if
        if (present(success)) success = nc_new > 0 .and. size(knot_new) == nc_new + degree + t + 1 .and. size(xcw_new, &
            1) == nc_new .and. all(ieee_is_finite(xcw_new))
    end subroutine elevate_bounded_degree

    !> Elevate an open B-spline representation using Algorithm A5.9.
    !!
    !! The routine raises degree `degree` by `t`, preserves every geometric or
    !! homogeneous coordinate column of `Xcw`, and optionally returns the dense
    !! linear operator satisfying `Xcw_new=matmul(Tmap,Xcw)`. The input is the
    !! open-clamped workspace prepared by `elevate_degree`.
    !!
    !! **Reference:** L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed.,
    !! Springer, 1997, Algorithm A5.9.
    pure subroutine elevate_open_degree(t, knot, degree, xcw, nc_new, knot_new, xcw_new, tmap)
        integer, intent(in) :: t
            !! Nonnegative degree increment.
        real(rk), intent(in), contiguous :: xcw(:, :)
            !! Control or homogeneous-control rows `[nc,nvalue]`.
        real(rk), intent(in), contiguous :: knot(:)
            !! Open-clamped knot vector of degree `degree`.
        integer, intent(in) :: degree
            !! Original polynomial degree.
        integer, intent(out) :: nc_new
            !! Elevated control count.
        real(rk), allocatable, intent(out) :: xcw_new(:, :)
            !! Elevated control or homogeneous-control rows.
        real(rk), allocatable, intent(out) :: knot_new(:)
            !! Elevated knot vector; each distinct multiplicity increases by `t`.
        real(rk), allocatable, intent(out), optional :: tmap(:, :)
            !! Optional elevation operator `[nc_new,nc]`.

        real(rk), allocatable :: bezalfs(:, :), bpts(:, :), ebpts(:, :), nextbpts(:, :), alfs(:)
        real(rk), allocatable :: bc(:, :), ebc(:, :), nextbc(:, :) ! only used if Tmap present

        real(rk) :: alpha1, alpha2, xth1, xth2, numer, den, alpha3
        integer :: n, lbz, rbz, sv, tr, kj, first, knoti, last, d, nc
        integer :: i, j, q, s, m, ph, ph2, mpi, mh, r, a, b, xcwi, oldr, mul, lo
        integer, allocatable :: mlp(:)

        nc = size(xcw, 1)
        d = size(xcw, 2)

        ! A constant piece is a Bezier segment with every elevated control equal.
        if (degree == 0) then
            nc_new = nc * (t + 1)
            allocate(knot_new(size(knot) * (t + 1)), xcw_new(nc_new, d))
            if (present(tmap)) allocate(tmap(nc_new, nc), source = 0.0_rk)
            do i = 1, size(knot)
                knot_new((i - 1) * (t + 1) + 1:i * (t + 1)) = knot(i)
            end do
            do i = 1, nc
                do j = (i - 1) * (t + 1) + 1, i * (t + 1)
                    xcw_new(j, :) = xcw(i, :)
                    if (present(tmap)) tmap(j, i) = 1.0_rk
                end do
            end do
            return
        end if

        mlp = compute_multiplicity(knot)
        mlp = mlp + t
        nc_new = sum(mlp) - (mlp(1) - 1) - 1

        allocate(xcw_new(nc_new, d), source = 0.0_rk)
        allocate(bezalfs(degree + 1, degree + t + 1), source = 0.0_rk)
        allocate(bpts(degree + 1, d), source = 0.0_rk)
        allocate(ebpts(degree + t + 1, d), source = 0.0_rk)
        allocate(nextbpts(degree + 1, d), source = 0.0_rk)
        allocate(alfs(degree), source = 0.0_rk)

        if (present(tmap)) then
            allocate(tmap(nc_new, nc), source = 0.0_rk)
            allocate(bc(degree + 1, nc), ebc(degree + t + 1, nc), nextbc(degree + 1, nc), source = 0.0_rk)
        end if

        n = nc - 1
        m = n + degree + 1
        ph = degree + t
        ph2 = ph / 2

        bezalfs(1, 1) = 1.0_rk
        bezalfs(degree + 1, ph + 1) = 1.0_rk
        do i = 1, ph2
            lo = max(0, i - t)
            mpi = min(degree, i)
            bezalfs(lo + 1, i + 1) = 1.0_rk
            if (i <= t) then
                do q = 0, i - 1
                    bezalfs(lo + 1, i + 1) = bezalfs(lo + 1, i + 1) * real(t - q, rk) / real(ph - q, rk)
                end do
            else
                do q = 1, t
                    bezalfs(lo + 1, i + 1) = bezalfs(lo + 1, i + 1) * real(lo + q, rk) / real(degree + q, rk)
                end do
            end if
            do j = lo, mpi - 1
                bezalfs(j + 2, i + 1) = bezalfs(j + 1, i + 1) * real(degree - j, rk) * real(i - j, rk) / (real(j + 1, &
                    rk) * real(t - i + j + 1, rk))
            end do
        end do
        do i = ph2 + 1, ph - 1
            mpi = min(degree, i)
            do j = max(0, i - t), mpi
                bezalfs(j + 1, i + 1) = bezalfs(degree - j + 1, ph - i + 1)
            end do
        end do

        mh = ph
        knoti = ph + 1
        r = -1
        a = degree
        b = degree + 1
        xcwi = 1

        xth1 = knot(1)
        xcw_new(1, :) = xcw(1, :)
        if (present(tmap)) tmap(1, 1) = 1.0_rk

        allocate(knot_new(sum(mlp)), source = 0.0_rk)
        knot_new(1:ph + 1) = xth1

        do i = 0, degree
            bpts(i + 1, :) = xcw(i + 1, :)
            if (present(tmap)) bc(i + 1, i + 1) = 1.0_rk
        end do

        do while (b < m)
            i = b
            do while (b < m .and. knot(b + 1) == knot(b + 2))
                b = b + 1
                if (b + 2 > size(knot)) exit
            end do
            mul = b - i + 1
            mh = mh + mul + t
            xth2 = knot(b + 1)
            oldr = r
            r = degree - mul

            if (oldr < 0 .and. a /= degree) then
                ! A full break shares no endpoint control point with the
                ! preceding Bezier piece, so retain this piece's first point.
                lbz = 0
            else
                lbz = merge((oldr + 2) / 2, 1, oldr > 0)
            end if
            rbz = merge(ph - (r + 1) / 2, ph, r > 0)

            if (r > 0) then
                numer = xth2 - xth1
                do q = degree, mul + 1, -1
                    alfs(q - mul) = numer / (knot(a + q + 1) - xth1)
                end do
                do j = 1, r
                    sv = r - j
                    s = mul + j
                    do q = degree, s, -1
                        bpts(q + 1, :) = (1.0_rk - alfs(q - s + 1)) * bpts(q, :) + alfs(q - s + 1) * bpts(q + 1, :)
                        if (present(tmap)) bc(q + 1, :) = (1.0_rk - alfs(q - s + 1)) * bc(q, :) + alfs(q - s + 1) * &
                            bc(q + 1, :)
                    end do
                    nextbpts(sv + 1, :) = bpts(degree + 1, :)
                    if (present(tmap)) nextbc(sv + 1, :) = bc(degree + 1, :)
                end do
            end if

            do i = lbz, ph
                ebpts(i + 1, :) = 0.0_rk
                if (present(tmap)) ebc(i + 1, :) = 0.0_rk
                mpi = min(degree, i)
                do j = max(0, i - t), mpi
                    ebpts(i + 1, :) = ebpts(i + 1, :) + bezalfs(j + 1, i + 1) * bpts(j + 1, :)
                    if (present(tmap)) ebc(i + 1, :) = ebc(i + 1, :) + bezalfs(j + 1, i + 1) * bc(j + 1, :)
                end do
            end do

            if (oldr > 1) then
                first = knoti - 2
                last = knoti
                den = xth2 - xth1
                if (abs(den) <= 32.0_rk * epsilon(1.0_rk) * max(abs(xth1), abs(xth2))) then
                    alpha3 = 0.0_rk
                else
                    alpha3 = (xth2 - knot_new(knoti)) / den
                end if

                do tr = 1, oldr - 1
                    i = first
                    j = last
                    kj = j - knoti + 1
                    do while (j - i > tr)
                        if (i < xcwi) then
                            alpha1 = (xth2 - knot_new(i + 1)) / (xth1 - knot_new(i + 1))
                            xcw_new(i + 1, :) = (1.0_rk - alpha1) * xcw_new(i, :) + alpha1 * xcw_new(i + 1, :)
                            if (present(tmap)) tmap(i + 1, :) = (1.0_rk - alpha1) * tmap(i, :) + alpha1 * tmap(i + 1, :)
                        end if
                        if (j >= lbz) then
                            if (j - tr <= knoti - ph + oldr) then
                                alpha2 = (xth2 - knot_new(j - tr + 1)) / den
                                ebpts(kj + 1, :) = alpha2 * ebpts(kj + 1, :) + (1.0_rk - alpha2) * ebpts(kj + 2, :)
                                if (present(tmap)) ebc(kj + 1, :) = alpha2 * ebc(kj + 1, :) + (1.0_rk - alpha2) * &
                                    ebc(kj + 2, :)
                            else
                                ebpts(kj + 1, :) = (1.0_rk - alpha3) * ebpts(kj + 2, :) + alpha3 * ebpts(kj + 1, :)
                                if (present(tmap)) ebc(kj + 1, :) = (1.0_rk - alpha3) * ebc(kj + 2, &
                                    :) + alpha3 * ebc(kj + 1, :)
                            end if
                        end if
                        i = i + 1
                        j = j - 1
                        kj = kj - 1
                    end do
                    first = first - 1
                    last = last + 1
                end do
            end if

            if (a /= degree) then
                do i = 0, ph - oldr - 1
                    knot_new(knoti + 1) = xth1
                    knoti = knoti + 1
                end do
            end if

            do j = lbz, rbz
                xcw_new(xcwi + 1, :) = ebpts(j + 1, :)
                if (present(tmap)) tmap(xcwi + 1, :) = ebc(j + 1, :)
                xcwi = xcwi + 1
            end do

            if (b < m) then
                do j = 0, r - 1
                    bpts(j + 1, :) = nextbpts(j + 1, :)
                    if (present(tmap)) bc(j + 1, :) = nextbc(j + 1, :)
                end do
                ! A knot of multiplicity degree+1 separates two independent
                ! spline pieces and gives r=-1.  The next piece starts at its
                ! first control point; there is no control point at index zero.
                do j = max(0, r), degree
                    bpts(j + 1, :) = xcw(b - degree + j + 1, :)
                    if (present(tmap)) then
                        bc(j + 1, :) = 0.0_rk
                        bc(j + 1, b - degree + j + 1) = 1.0_rk
                    end if
                end do
                a = b
                b = b + 1
                xth1 = xth2
            else
                do i = 0, ph
                    knot_new(knoti + i + 1) = xth2
                end do
            end if
        end do
    end subroutine elevate_open_degree

    !> Attempt knot removal using Algorithm A5.8 of Piegl and Tiller.
    !! `r` must be the one-based index of the final occurrence of the interior
    !! knot `u`, `s` must be its complete current multiplicity, and
    !! `1<=num<=s`. Each removal is accepted by componentwise comparisons in the
    !! supplied control-variable space using
    !!
    !! \[
    !! |a-b|\le128\,\epsilon_{rk}\max(|a|,|b|,C_c),
    !! \]
    !!
    !! where C_c is the largest magnitude among the affected control
    !! coefficients in that coordinate.
    !! Polynomial callers pass control coordinates. Rational callers must pass
    !! homogeneous controls \((w\mathbf P,w)\); the resulting test is then in
    !! homogeneous coordinate space and is not a certified Euclidean geometry
    !! error bound. The two acceptance branches are mutually exclusive:
    !! `j-i<t` compares the opposing temporary controls, whereas `j-i==t`
    !! compares the current control with its reconstructed value. If no removal
    !! is accepted, `t=0` and both outputs are copies of the inputs.
    !!
    pure subroutine remove_knots(p, knot, pw, u, r, s, num, t, knot_new, pw_new, approximate)
        integer, intent(in) :: p, r, s, num
        real(rk), intent(in) :: u
        real(rk), intent(in), contiguous :: knot(:), pw(:, :)
        logical, optional, intent(in) :: approximate
            !! Candidate-only mode; callers must separately bound physical error.
        integer, intent(out) :: t
        real(rk), allocatable, intent(out) :: knot_new(:), pw_new(:, :)

        if (periodic_topology(knot, p, pw)) then
            call remove_periodic_knots(p, knot, pw, u, r, s, num, t, knot_new, pw_new, approximate)
        else
            call remove_bounded_knots(p, knot, pw, u, r, s, num, t, knot_new, pw_new, approximate)
        end if
    end subroutine remove_knots

    !> Remove complete cyclic knot orbits using the bounded coefficient test.
    !! Guard periods keep every extracted control support away from artificial
    !! ends. Each accepted orbit removes one copy per period; a failed orbit
    !! leaves the previously accepted prefix intact. The active endpoints stay fixed.
    pure subroutine remove_periodic_knots(p, knot, pw, u, r, s, num, t, knot_new, pw_new, approximate)
        integer, intent(in) :: p, r, s, num
        real(rk), intent(in) :: u
        real(rk), intent(in), contiguous :: knot(:), pw(:, :)
        logical, optional, intent(in) :: approximate
        integer, intent(out) :: t
        real(rk), allocatable, intent(out) :: knot_new(:), pw_new(:, :)
        real(rk), allocatable :: knots(:), controls(:, :), trial_knots(:), trial_controls(:, :)
        real(rk), allocatable :: next_knots(:), next_controls(:, :), candidate_knots(:), candidate_controls(:, :)
        real(rk) :: a, b, period, translated
        integer :: nc, unique_count, target_count, guards, extended_count, i, base, shift, index_, attempt, accepted
        integer :: last, multiplicity, first_start, first_end, first_knot, candidate_count

        t = 0
        knot_new = knot
        pw_new = pw
        nc = size(pw, 1)
        if (r < 1 .or. r > size(knot) .or. num < 1 .or. num > s .or. s > p) return
        if (knot(r) /= u .or. count(knot == u) /= s) return
        if (r < size(knot)) then
            if (knot(r + 1) == u) return
        end if
        a = knot(p + 1)
        b = knot(nc + 1)
        if (u <= a .or. u >= b) return
        period = b - a
        if (.not. ieee_is_finite(period)) return
        unique_count = nc - p
        target_count = unique_count - num
        if (target_count < 1) return
        guards = (p + target_count - 1) / target_count + 1
        extended_count = (2 * guards + 1) * unique_count + p
        allocate(knots(extended_count + p + 1), controls(extended_count, size(pw, 2)))
        do i = 1, extended_count
            controls(i, :) = pw(mod(i - 1, unique_count) + 1, :)
        end do
        do i = 1, size(knots)
            index_ = i - 1 - guards * unique_count
            base = p + modulo(index_ - p, unique_count)
            shift = (index_ - base) / unique_count
            knots(i) = knot(base + 1) + real(shift, rk) * period
        end do
        if (.not. valid_knot_vector(knots, extended_count, p)) return

        removal_loop: do attempt = 1, num
            trial_knots = knots
            trial_controls = controls
            do shift = -guards, guards
                translated = u + real(shift, rk) * period
                multiplicity = count(trial_knots == translated)
                last = find_span(size(trial_controls, 1) - 1, p, translated, trial_knots) + 1
                call remove_bounded_knots(p, trial_knots, trial_controls, translated, last, multiplicity, 1, accepted, &
                    next_knots, next_controls, approximate)
                if (accepted /= 1) exit removal_loop
                call move_alloc(next_knots, trial_knots)
                call move_alloc(next_controls, trial_controls)
            end do
            first_start = findloc(trial_knots, a, dim = 1)
            first_end = findloc(trial_knots, b, dim = 1)
            first_knot = first_start - p
            candidate_count = first_end - first_start + p
            if (first_knot < 1 .or. first_end + p > size(trial_knots) .or. candidate_count <= p) exit removal_loop
            candidate_knots = trial_knots(first_knot:first_end + p)
            candidate_controls = trial_controls(first_knot:first_knot + candidate_count - 1, :)
            if (.not. periodic_topology(candidate_knots, p, candidate_controls)) exit removal_loop
            candidate_controls(candidate_count - p + 1:, :) = candidate_controls(:p, :)
            call move_alloc(candidate_knots, knot_new)
            call move_alloc(candidate_controls, pw_new)
            call move_alloc(trial_knots, knots)
            call move_alloc(trial_controls, controls)
            t = t + 1
        end do removal_loop
    end subroutine remove_periodic_knots

    !> Shared componentwise roundoff policy for both A5.8 consistency branches.
    pure logical function removal_coefficients_equal(a, b, magnitude) result(equal)
        real(rk), intent(in) :: a(:), b(:), magnitude(:)
        equal = all(abs(a - b) <= 128.0_rk * epsilon(1.0_rk) * max(abs(a), abs(b), magnitude))
    end function removal_coefficients_equal

    pure recursive subroutine remove_bounded_knots(p, knot, pw, u, r, s, num, t, knot_new, pw_new, approximate)
        integer, intent(in) :: p, r, s, num
        real(rk), intent(in) :: u
        real(rk), contiguous, intent(in) :: knot(:), pw(:, :)
        logical, optional, intent(in) :: approximate
        integer, intent(out) :: t
        real(rk), allocatable, intent(out) :: knot_new(:), pw_new(:, :)
        real(rk), allocatable :: pw_copy(:, :), knot_copy(:)
        real(rk) :: alfi, alfj, denominator_i, denominator_j, candidate(size(pw, 2))
        real(rk) :: coefficient_scale(size(pw, 2))
        real(rk), allocatable :: temp(:, :)
        logical :: candidate_only
        integer :: i, j, ii, jj, remflag, off, first, last, ord, fout, m, k, n, nc, d, tt, t_more

        d = size(pw, 2)
        nc = size(pw, 1)
        t = 0
        candidate_only = .false.
        if (present(approximate)) candidate_only = approximate
        knot_new = knot
        pw_new = pw

        if (p < 0 .or. nc <= p .or. size(knot) /= nc + p + 1 .or. num < 1 .or. s < 1 .or. num > s) return
        if (.not. valid_knot_vector(knot, nc, p)) return
        if (r < 1 .or. r > size(knot) .or. s > p + 1 .or. knot(r) /= u) return
        if (r - s + 1 < 1 .or. any(knot(r - s + 1:r) /= u)) return
        if (r - s >= 1) then
            if (knot(r - s) == u) return
        end if
        if (r < size(knot)) then
            if (knot(r + 1) == u) return
        end if
        if (u <= knot(p + 1) .or. u >= knot(nc + 1)) return

        if (s == p + 1) then
            first = r - p
            if (first - 1 < 1 .or. first > nc) return

            if (.not. candidate_only) then
                if (.not. removal_coefficients_equal(pw(first - 1, :), pw(first, :), abs(pw(first, :)))) return
            end if

            deallocate(pw_new, knot_new)
            allocate(pw_new(nc - 1, d))
            pw_new(1:first - 2, :) = pw(1:first - 2, :)
            pw_new(first - 1, :) = 0.5_rk * pw(first - 1, :) + 0.5_rk * pw(first, :)
            pw_new(first:nc - 1, :) = pw(first + 1:nc, :)

            allocate(knot_new(size(knot) - 1))
            knot_new(1:r - 1) = knot(1:r - 1)
            knot_new(r:size(knot) - 1) = knot(r + 1:size(knot))
            t = 1

            if (num > 1) then
                call remove_bounded_knots(p, knot_new, pw_new, u, r - 1, s - 1, num - 1, t_more, knot_copy, pw_copy, &
                    approximate)
                if (t_more > 0) then
                    t = t + t_more
                    call move_alloc(knot_copy, knot_new)
                    call move_alloc(pw_copy, pw_new)
                end if
            end if
            return
        end if

        n = nc
        m = n + p + 1
        ord = p + 1
        fout = (2 * r - s - p) / 2
        last = r - s
        first = r - p

        if (first - 1 < 1 .or. last + 1 > nc) return

        pw_copy = pw
        knot_copy = knot

        allocate(temp(2 * p + 1, d), source = 0.0_rk)
        removal_loop: do tt = 0, num - 1
            off = first - 1
            coefficient_scale = maxval(abs(pw_copy(off:last + 1, :)), dim = 1)
            temp(1, :) = pw_copy(off, :)
            temp(last + 1 - off + 1, :) = pw_copy(last + 1, :)
            i = first
            j = last
            ii = 1
            jj = last - off
            remflag = 0
            do while (j - i > t)
                denominator_i = knot_copy(i + ord + t) - knot_copy(i)
                denominator_j = knot_copy(j + ord) - knot_copy(j - t)
                if (denominator_i == 0.0_rk .or. denominator_j == 0.0_rk) exit removal_loop
                alfi = (u - knot_copy(i)) / denominator_i
                alfj = (u - knot_copy(j - t)) / denominator_j
                if (alfi == 0.0_rk .or. alfj == 1.0_rk) exit removal_loop
                temp(ii + 1, :) = (pw_copy(i, :) - (1.0_rk - alfi) * temp(ii - 1 + 1, :)) / alfi
                temp(jj + 1, :) = (pw_copy(j, :) - alfj * temp(jj + 1 + 1, :)) / (1.0_rk - alfj)
                i = i + 1
                ii = ii + 1
                j = j - 1
                jj = jj - 1
            end do
            if (j - i < t) then
                remflag = merge(1, 0, candidate_only .or. removal_coefficients_equal(temp(ii, :), temp(jj + 2, :), &
                    coefficient_scale))
            else if (j - i == t) then
                denominator_i = knot_copy(i + ord + t) - knot_copy(i)
                if (denominator_i /= 0.0_rk) then
                    alfi = (u - knot_copy(i)) / denominator_i
                    candidate = alfi * temp(ii + t + 2, :) + (1.0_rk - alfi) * temp(ii, :)
                    remflag = merge(1, 0, candidate_only .or. removal_coefficients_equal(pw_copy(i, :), candidate, &
                        coefficient_scale))
                end if
            end if
            if (remflag == 0) then
                exit removal_loop
            else
                i = first
                j = last
                do while (j - i > t)
                    pw_copy(i, :) = temp(i - off + 1, :)
                    pw_copy(j, :) = temp(j - off + 1, :)
                    i = i + 1
                    j = j - 1
                end do
            end if
            first = first - 1
            last = last + 1
            t = t + 1
        end do removal_loop
        if (t == 0) then
            return
        end if
        do k = r + 1, m
            knot_copy(k - t) = knot_copy(k)
        end do
        j = fout
        i = j
        do k = 1, t - 1
            if (mod(k, 2) == 1) then
                i = i + 1
            else
                j = j - 1
            end if
        end do
        do k = i + 1, n
            pw_copy(j, :) = pw_copy(k, :)
            j = j + 1
        end do
        knot_new = knot_copy(1:size(knot_copy) - t)
        pw_new = pw_copy(1:size(pw_copy, 1) - t, :)
    end subroutine remove_bounded_knots
end module forcad_core_refinement
