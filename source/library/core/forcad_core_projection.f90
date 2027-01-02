! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Locate the nearest sample or closest point on a spline patch.
module forcad_core_projection

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error

    use forcad_core_algebra, only: scaled_difference, scaled_norm
    use forcad_core_controls, only: check_coordinates, check_weight_count, nonuniform_weights, valid_weights
    use forcad_core_diagnostics, only: invalid_weight, missing_knots
    use forcad_core_kinds, only: rk
    use forcad_core_knots, only: check_knot_vector, check_tensor_count, map_parameter, map_parameter_values, &
        periodic_topology, reparameterize_knots
    use forcad_core_splines, only: basis_bspline_der_all_active, tensor_basis_derivative_local, &
        tensor_basis_derivatives2_local

    implicit none(type, external)
    private

    public :: nearest_sample_index, nearest_spline_point

    ! A query and its control points are fixed throughout the search. Only a
    ! change of active span can change the scaled control-point offsets.
    type :: projection_span
        integer :: first(3) = 0
        integer :: power = 0
        logical :: valid = .false.
        real(rk), allocatable :: delta(:, :)
    end type projection_span

contains

    !> Stream finite metric rows and compare distances as fraction*radix**power.
    !! Each coordinate pair is scaled before subtraction, so a huge common
    !! coordinate cannot erase a tiny residual in another coordinate. Only the
    !! shared query/point prefix participates; exact ties retain the first row.
    pure integer function nearest_sample_index(points, query) result(index)
        real(rk), intent(in) :: points(:, :), query(:)
        real(rk) :: difference, component, squares, distance, best_distance
        integer :: row, d, ndim, coordinate_power, component_power, distance_power
        integer :: power, best_power

        index = 0
        ndim = min(size(points, 2), size(query))
        if (ndim == 0) return
        if (.not. all(ieee_is_finite(query(:ndim)))) return
        if (ndim <= 3 .and. radix(1.0_rk) == 2) then
            index = bounded_nearest(points, query, ndim)
            if (index > 0) return
        end if
        best_power = 0
        best_distance = 0.0_rk
        do row = 1, size(points, 1)
            if (.not. all(ieee_is_finite(points(row, :ndim)))) cycle
            squares = 0.0_rk
            distance_power = 0
            do d = 1, ndim
                if (points(row, d) == query(d)) cycle
                if (points(row, d) == 0.0_rk) then
                    coordinate_power = exponent(query(d))
                else if (query(d) == 0.0_rk) then
                    coordinate_power = exponent(points(row, d))
                else
                    coordinate_power = max(exponent(points(row, d)), exponent(query(d)))
                end if
                difference = scale(points(row, d), -coordinate_power) - scale(query(d), -coordinate_power)
                component = fraction(difference)
                component_power = coordinate_power + exponent(difference)
                if (squares == 0.0_rk) then
                    distance_power = component_power
                    squares = component * component
                else if (component_power > distance_power) then
                    squares = scale(squares, 2 * (distance_power - component_power)) + component * component
                    distance_power = component_power
                else
                    squares = squares + scale(component, component_power - distance_power)**2
                end if
            end do
            if (squares == 0.0_rk) then
                index = row
                return
            end if
            distance = fraction(squares)
            power = 2 * distance_power + exponent(squares)
            if (index == 0 .or. power < best_power .or. (power == best_power .and. distance < best_distance)) then
                index = row
                best_power = power
                best_distance = distance
            end if
        end do
    end function nearest_sample_index

    ! Even adjacent distinct coordinates have a normal squared difference
    ! in this range. Three opposite-sign pairs sum to at most 3*huge/4.
    ! Return zero to recheck extremes or near ties with the scaled comparator.
    pure integer function bounded_nearest(points, query, ndim) result(index)
        real(rk), intent(in) :: points(:, :), query(:)
        integer, intent(in) :: ndim
        real(rk), parameter :: lower = 4 * sqrt(tiny(1.0_rk)) / epsilon(1.0_rk), upper = sqrt(huge(1.0_rk)) / 4
        real(rk) :: x, best, second, distance
        integer :: row, d, closest

        index = 0
        do d = 1, ndim
            x = abs(query(d))
            if (x > upper .or. (x < lower .and. x /= 0)) return
        end do
        best = huge(best)
        second = best
        closest = 0
        do row = 1, size(points, 1)
            if (.not. all(ieee_is_finite(points(row, :ndim)))) cycle
            distance = 0
            do d = 1, ndim
                x = abs(points(row, d))
                if (x > upper .or. (x < lower .and. x /= 0)) return
                distance = distance + (points(row, d) - query(d))**2
            end do
            if (distance == 0) then
                index = row
                return
            end if
            if (distance < best) then
                second = best
                best = distance
                closest = row
            else
                second = min(distance, second)
            end if
        end do
        ! A subtraction and square per component, then a short sum. The
        ! margin covers both evaluation orders and multiply-add contraction.
        if (closest /= 0) then
            if (second > best * (1 + 32 * epsilon(best))) index = closest
        end if
    end function bounded_nearest

    !> Solve a small symmetric positive-definite Newton system on free variables.
    !! The matrix and negative gradient share one radix scale; active rows and
    !! columns become an identity block. Relative pivots below 64 epsilon, a
    !! nonfinite scaled right-hand side, or an unrepresentable solve reject this
    !! direction so the caller can try Gauss-Newton or projected descent instead.
    pure subroutine projection_direction(matrix, gradient, active, step, valid)
        real(rk), intent(in) :: matrix(:, :), gradient(:)
        logical, intent(in) :: active(:)
        real(rk), intent(out) :: step(:)
        logical, intent(out) :: valid
        real(rk) :: factor(3, 3), system(3, 3), rhs(3), y(3), solution(3)
        real(rk) :: matrix_scale, pivot, threshold
        integer :: n, i, j, power

        step = 0.0_rk
        valid = .false.
        n = size(gradient)
        if (n < 1 .or. n > 3) return
        if (any(shape(matrix) /= [n, n]) .or. size(active) /= n .or. size(step) /= n) return
        if (.not. all(ieee_is_finite(matrix)) .or. .not. all(ieee_is_finite(gradient))) return
        if (all(active)) then
            valid = .true.
            return
        end if
        matrix_scale = 0.0_rk
        do i = 1, n
            if (active(i)) cycle
            do j = 1, n
                if (.not. active(j)) matrix_scale = max(matrix_scale, abs(matrix(i, j)))
            end do
        end do
        if (matrix_scale == 0.0_rk) return
        power = exponent(matrix_scale)
        system = 0.0_rk
        rhs = 0.0_rk
        do i = 1, n
            if (active(i)) then
                system(i, i) = 1.0_rk
                cycle
            end if
            if (gradient(i) /= 0.0_rk) then
                if (exponent(gradient(i)) - power > maxexponent(1.0_rk)) return
                rhs(i) = -scale(gradient(i), -power)
                if (rhs(i) == 0.0_rk) return
            end if
            do j = 1, n
                if (.not. active(j)) system(i, j) = scale(matrix(i, j), -power)
            end do
        end do
        if (.not. all(ieee_is_finite(system(:n, :n))) .or. .not. all(ieee_is_finite(rhs(:n)))) return
        threshold = 64.0_rk * epsilon(1.0_rk) * maxval(abs(system(:n, :n)))
        if (any(abs(system(:n, :n) - transpose(system(:n, :n))) > threshold)) return
        factor = 0.0_rk
        do i = 1, n
            do j = 1, i
                pivot = system(i, j) - dot_product(factor(i, :j - 1), factor(j, :j - 1))
                if (i == j) then
                    if (.not. ieee_is_finite(pivot) .or. pivot <= threshold) return
                    factor(i, j) = sqrt(pivot)
                else
                    factor(i, j) = pivot / factor(j, j)
                end if
            end do
            y(i) = (rhs(i) - dot_product(factor(i, :i - 1), y(:i - 1))) / factor(i, i)
            if (.not. ieee_is_finite(y(i))) return
        end do
        do i = n, 1, -1
            solution(i) = (y(i) - dot_product(factor(i + 1:n, i), solution(i + 1:n))) / factor(i, i)
            if (.not. ieee_is_finite(solution(i))) return
        end do
        step = solution(:n)
        valid = .true.
    end subroutine projection_direction

    !> Stream span-aware seeds, then minimize distance with local spline jets.
    !! Work is support-sized; knots and physical offsets use independent radix gauges.
    !! Full breaks bound the selected continuous component. This is a local candidate,
    !! not a global certificate. Armijo (1966), Bertsekas (1982), Piegl--Tiller sec.6.1.
    pure subroutine nearest_spline_point(xc, wc, nc, degree, knot1, point, tol, maxit, nearest_xt, nearest_xg, err, &
        knot2, knot3, initial_xt, wrap)
        real(rk), intent(in) :: xc(:, :), knot1(:), point(:), tol
        real(rk), allocatable, intent(in) :: wc(:)
        integer, intent(in) :: nc(:), degree(:), maxit
        real(rk), intent(out) :: nearest_xt(:)
        real(rk), intent(out), optional :: nearest_xg(:)
        type(debug), intent(inout) :: err
        real(rk), intent(in), optional :: knot2(:), knot3(:), initial_xt(:)
        logical, intent(in), optional :: wrap(:)
        type :: parameter_axis
            real(rk), allocatable :: source(:), knots(:), seeds(:)
            real(rk) :: lo, hi
        end type parameter_axis

        type(projection_span) :: span
        type(parameter_axis) :: axis(3)
        type(debug) :: final_status
        real(rk), allocatable :: basis(:), gradient(:, :), hessian(:, :, :), ders1(:, :), ders2(:, :), ders3(:, :)
        real(rk), allocatable :: residual(:), trial_residual(:), jacobian(:, :), curvature(:, :, :), mapped(:)
        real(rk) :: x(size(nc)), trial(size(nc)), lower(size(nc)), upper(size(nc)), tolerance(size(nc))
        real(rk) :: g(size(nc)), h(size(nc), size(nc)), ggn(size(nc), size(nc)), step(size(nc)), projected(size(nc))
        real(rk) :: objective, trial_objective, best, alpha, slope, row_scale, width, norm_, fraction_
        real(rk) :: source_lower(size(nc)), source_upper(size(nc))
        integer :: ndim, ncoord, n(3), p(3), counts(3), index_, d, i, j, k, iteration, attempt, power, gauge, e, &
            trial_gauge, score_power, best_power
        logical :: wrapped(3), cyclic(size(nc)), active(size(nc)), valid, accepted, converged, rational

        nearest_xt = 0.0_rk
        if (present(nearest_xg)) nearest_xg = 0.0_rk
        if (.not. err%ok) return
        ndim = size(nc)
        ncoord = size(xc, 2)
        if (ndim < 1 .or. ndim > 3 .or. size(degree) /= ndim .or. size(nearest_xt) /= ndim) then
            call projection_error(err, 1304, "Inconsistent spline parameter dimensions.", &
                "Match the degrees, control counts and result size to the parameter rank.")
            return
        end if
        call check_tensor_count(nc, i, err, xc)
        if (.not. err%ok) return
        call check_coordinates(xc, "closest_point", err)
        if (.not. err%ok) return
        if (size(point) < ncoord) then
            call projection_error(err, 1305, "The query must cover every physical coordinate.", &
                "Provide at least one query value per physical coordinate.")
            return
        end if
        if (present(nearest_xg)) then
            if (size(nearest_xg) /= ncoord) then
                call projection_error(err, 1306, "The output point must match the physical dimension.", &
                    "Use an output array with one entry per physical coordinate.")
                return
            end if
        end if
        if (.not. all(ieee_is_finite(point(:ncoord)))) then
            call projection_error(err, 1307, "The query contains a nonfinite coordinate.", &
                "Use only finite coordinates for the query point.")
            return
        end if
        if (.not. ieee_is_finite(tol) .or. tol < 0) then
            call projection_error(err, 1308, "The projection tolerance is negative or nonfinite.", &
                "Use a finite tolerance of zero or greater.")
            return
        end if
        if (maxit < 0) then
            call projection_error(err, 1309, "The projection iteration limit is negative.", &
                "Use a nonnegative iteration count.")
            return
        end if
        rational = .false.
        if (allocated(wc)) then
            call check_weight_count(size(wc), size(xc, 1), "closest_point", err)
            if (.not. err%ok) return
            if (.not. valid_weights(wc)) then
                call invalid_weight(err, "closest_point")
                return
            end if
            rational = nonuniform_weights(wc)
        end if
        n = 1
        p = 0
        n(:ndim) = nc
        p(:ndim) = degree
        wrapped = .false.
        if (present(wrap)) then
            if (size(wrap) /= ndim) then
                call projection_error(err, 1310, "Wrapping flags must match the parameter dimension.", &
                    "Supply one wrapping flag per parameter direction.")
                return
            end if
            wrapped(:ndim) = wrap
        end if
        axis(1)%source = knot1
        if (present(knot2)) axis(2)%source = knot2
        if (present(knot3)) axis(3)%source = knot3
        cyclic = .false.
        do d = 1, ndim
            if (.not. allocated(axis(d)%source)) then
                call missing_knots(err, "closest_point")
                return
            end if
            call check_knot_vector(axis(d)%source, nc(d), degree(d), valid, err)
            if (.not. valid) return
            cyclic(d) = wrapped(d) .and. periodic_topology(axis(d)%source, degree(d), xc, wc, nc, d)
            do i = degree(d) + 2, nc(d) - degree(d)
                if (axis(d)%source(i) == axis(d)%source(i + degree(d))) cyclic(d) = .false.
            end do
            axis(d)%lo = axis(d)%source(degree(d) + 1)
            axis(d)%hi = axis(d)%source(nc(d) + 1)
            call reparameterize_knots(axis(d)%source, nc(d), degree(d), 0.0_rk, 1.0_rk, axis(d)%knots, err)
            if (.not. err%ok) return
            call scaled_difference(axis(d)%lo, axis(d)%hi, width, e)
            tolerance(d) = 1.0_rk
            if (tol == 0) then
                tolerance(d) = 0.0_rk
            else if (exponent(tol) - e - exponent(width) <= 2) then
                tolerance(d) = min(1.0_rk, scale(fraction(tol) / fraction(width), exponent(tol) - e - exponent(width)))
            end if
            tolerance(d) = max(tolerance(d), 64.0_rk * epsilon(1.0_rk))
        end do
        if (present(initial_xt)) then
            if (size(initial_xt) /= ndim) then
                call projection_error(err, 1311, "Initial parameters must match the parameter dimension.", &
                    "Provide one initial parameter per direction.")
                return
            end if
            do d = 1, ndim
                if (.not. ieee_is_finite(initial_xt(d)) .or. initial_xt(d) < axis(d)%lo .or. &
                    initial_xt(d) > axis(d)%hi) then
                    call projection_error(err, 1312, &
                        "Initial parameters must be finite and inside the active domain.", &
                        "Start from a finite parameter inside each active knot interval.")
                    return
                end if
                call map_parameter_values([initial_xt(d)], axis(d)%lo, axis(d)%hi, 0.0_rk, 1.0_rk, mapped, err)
                if (.not. err%ok) return
                x(d) = mapped(1)
            end do
        end if
        allocate(basis(0:product(p + 1) - 1), gradient(0:product(p + 1) - 1, ndim), hessian(0:product(p + 1) - 1, &
            ndim, ndim), residual(ncoord), trial_residual(ncoord), jacobian(ncoord, ndim), curvature(ncoord, ndim, &
            ndim), ders1(0:2, 0:p(1)), ders2(0:2, 0:p(2)), ders3(0:2, 0:p(3)))
        allocate(span%delta(ncoord, 0:size(basis) - 1))
        if (.not. present(initial_xt)) then
            counts = 1
            do d = 1, ndim
                axis(d)%seeds = projection_seeds(axis(d)%knots, nc(d), degree(d))
                counts(d) = size(axis(d)%seeds)
            end do
            best = huge(1.0_rk)
            best_power = huge(1)
            do index_ = 0, product(counts) - 1
                k = index_
                do d = 1, ndim
                    trial(d) = axis(d)%seeds(mod(k, counts(d)) + 1)
                    k = k / counts(d)
                end do
                call evaluate(trial, 0, .false., trial_residual, valid, trial_gauge, basis, gradient, hessian, ders1, &
                    ders2, ders3, jacobian, curvature, span)
                if (.not. valid) exit
                norm_ = scaled_norm(trial_residual)
                score_power = exponent(norm_) + trial_gauge
                fraction_ = fraction(norm_)
                if (norm_ == 0.0_rk) score_power = -huge(1)
                if (score_power < best_power .or. (score_power == best_power .and. fraction_ < best)) then
                    best_power = score_power
                    best = fraction_
                    x = trial
                end if
            end do
            if (.not. valid) then
                call projection_error(err, 1313, "A seed cannot be evaluated in the finite working range.", &
                    "Rescale the controls or choose a different initial point.")
                return
            end if
        end if
        do d = 1, ndim
            if (wrapped(d) .and. x(d) == 1.0_rk) x(d) = 0.0_rk
        end do
        lower = 0.0_rk
        upper = 1.0_rk
        do d = 1, ndim
            source_lower(d) = axis(d)%lo
            source_upper(d) = axis(d)%hi
            if (wrapped(d) .and. .not. cyclic(d)) then
                upper(d) = nearest(1.0_rk, -1.0_rk)
                source_upper(d) = nearest(axis(d)%hi, -1.0_rk)
            end if
        end do
        do d = 1, ndim
            ! A full break separates independent one-sided geometry components.
            do i = degree(d) + 2, nc(d) - degree(d)
                width = axis(d)%knots(i)
                if (width <= 0 .or. width >= 1) cycle
                if (axis(d)%knots(i + degree(d)) /= width) cycle
                if (width <= x(d)) then
                    lower(d) = max(lower(d), width)
                    source_lower(d) = max(source_lower(d), axis(d)%source(i))
                else
                    upper(d) = min(upper(d), nearest(width, -1.0_rk))
                    source_upper(d) = min(source_upper(d), nearest(axis(d)%source(i), -1.0_rk))
                end if
            end do
        end do
        converged = .false.
        do iteration = 0, maxit
            call evaluate(x, 2, .false., residual, valid, gauge, basis, gradient, hessian, ders1, ders2, ders3, &
                jacobian, curvature, span)
            if (.not. valid) then
                call projection_error(err, 1314, "Local spline derivatives exceed the finite working range.", &
                    "Rescale the knot intervals and relative weights.")
                exit
            end if
            objective = 0.5_rk * dot_product(residual, residual)
            g = matmul(transpose(jacobian), residual)
            ggn = matmul(transpose(jacobian), jacobian)
            h = ggn
            do j = 1, ndim
                do i = 1, ndim
                    h(i, j) = h(i, j) + dot_product(residual, curvature(:, i, j))
                end do
            end do
            if (.not. all(ieee_is_finite(h)) .or. .not. all(ieee_is_finite(g))) then
                call projection_error(err, 1315, "Distance derivatives exceed the finite working range.", &
                    "Move the query closer or rescale the geometry.")
                exit
            end if
            active = (x <= lower .and. g >= 0) .or. (x >= upper .and. g <= 0)
            where (cyclic) active = .false.
            projected = 0.0_rk
            do d = 1, ndim
                row_scale = max(maxval(abs(h(d, :))), maxval(abs(ggn(d, :))))
                if (.not. active(d) .and. row_scale > 0) projected(d) = g(d) / row_scale
            end do
            if (maxit > 0 .and. all(abs(projected) <= tolerance)) then
                converged = .true.
                exit
            end if
            if (iteration == maxit) exit
            accepted = .false.
            do attempt = 1, 3
                select case (attempt)
                case (1)
                    call projection_direction(h, g, active, step, valid)
                case (2)
                    call projection_direction(ggn, g, active, step, valid)
                case default
                    step = -projected
                    valid = all(ieee_is_finite(step))
                end select
                if (.not. valid) cycle
                trial = step
                step = max(lower, min(upper, x + step)) - x
                where (cyclic) step = max(-0.5_rk, min(0.5_rk, trial))
                slope = dot_product(g, step)
                if (.not. ieee_is_finite(slope) .or. slope >= 0) cycle
                alpha = 1.0_rk
                do k = 1, 50
                    trial = max(lower, min(upper, x + alpha * step))
                    where (cyclic) trial = modulo(x + alpha * step, 1.0_rk)
                    call evaluate(trial, 0, .false., trial_residual, valid, trial_gauge, basis, gradient, hessian, &
                        ders1, ders2, ders3, jacobian, curvature, span)
                    if (valid) then
                        norm_ = scaled_norm(trial_residual)
                        power = exponent(norm_) + trial_gauge - gauge
                        if (norm_ == 0.0_rk) power = 0
                        if (power <= maxexponent(1.0_rk) / 2) then
                            norm_ = scale(fraction(norm_), power)
                            trial_objective = 0.5_rk * norm_ * norm_
                            ! Account for roundoff in both squared distances without relaxing the gradient tolerance.
                            if (trial_objective <= objective * (1.0_rk + 8.0_rk * epsilon(1.0_rk)) + 1.0e-4_rk * &
                                alpha * slope) then
                                accepted = .true.
                                exit
                            end if
                        end if
                    end if
                    alpha = 0.5_rk * alpha
                end do
                if (accepted) exit
            end do
            if (.not. accepted) exit
            x = trial
        end do
        if (err%ok .and. .not. converged) then
            call projection_error(err, 1316, "Nearest-point iteration did not converge.", &
                "Use a closer initial parameter or increase the iteration limit.")
        end if
        ! Re-evaluate the literal returned parameter with the source trace convention.
        do d = 1, ndim
            call map_parameter_values([x(d)], 0.0_rk, 1.0_rk, axis(d)%lo, axis(d)%hi, mapped, err = final_status)
            if (.not. final_status%ok) then
                err = final_status
                return
            end if
            nearest_xt(d) = max(source_lower(d), min(source_upper(d), mapped(1)))
            call map_parameter_values([nearest_xt(d)], axis(d)%lo, axis(d)%hi, 0.0_rk, 1.0_rk, mapped, final_status)
            if (err%ok .and. abs(mapped(1) - x(d)) > tolerance(d)) then
                call projection_error(err, 1317, &
                    "The stationary parameter is not representable in the source domain.", &
                    "Rescale the source parameter domain.")
            end if
        end do
        call evaluate(nearest_xt, 0, .true., residual, valid, gauge, basis, gradient, hessian, ders1, ders2, ders3, &
            jacobian, curvature, span)
        if (.not. valid .and. err%ok) then
            call projection_error(err, 1318, "The returned parameter cannot be evaluated.", &
                "Rescale the controls or the source parameter domain.")
        end if
        if (valid .and. present(nearest_xg)) nearest_xg = residual

    contains

        !> Reuse the same power-of-two scale across seeds, Newton steps and line searches in one span.
        pure subroutine prepare_span(first, span)
            integer, intent(in) :: first(3)
            type(projection_span), intent(inout) :: span
            real(rk) :: delta, component
            integer :: pass, l1, l2, l3, row, local, coordinate, shift, largest

            span%first = first
            span%valid = .true.
            largest = -huge(1)
            ! Determine the common exponent before storing the normalized differences.
            do pass = 1, 2
                local = 0
                do l3 = 0, p(3)
                    do l2 = 0, p(2)
                        row = first(1) + n(1) * (first(2) + l2 - 1 + n(2) * (first(3) + l3 - 1))
                        do l1 = 0, p(1)
                            do coordinate = 1, ncoord
                                call scaled_difference(point(coordinate), xc(row + l1, coordinate), delta, shift)
                                if (pass == 1) then
                                    if (delta /= 0) largest = max(largest, shift + exponent(delta))
                                else
                                    component = scale(delta, shift - largest)
                                    if (delta /= 0 .and. component == 0) span%valid = .false.
                                    span%delta(coordinate, local) = component
                                end if
                            end do
                            local = local + 1
                        end do
                    end do
                end do
                if (largest == -huge(1)) largest = 0
            end do
            span%power = largest
        end subroutine prepare_span

        pure subroutine evaluate(parameter, order, original, offset, ok, offset_power, basis, gradient, hessian, &
            ders1, ders2, ders3, jacobian, curvature, span)
            real(rk), intent(in) :: parameter(:)
            integer, intent(in) :: order
            logical, intent(in) :: original
            real(rk), intent(out) :: offset(:)
            logical, intent(out) :: ok
            integer, intent(out) :: offset_power
            real(rk), intent(out), contiguous :: basis(0:), gradient(0:, :), hessian(0:, :, :), ders1(0:, 0:), &
                ders2(0:, 0:), ders3(0:, 0:), jacobian(:, :), curvature(:, :, :)
            type(projection_span), intent(inout) :: span
            real(rk) :: component, delta, value
            real(rk) :: values1(0:0, 0:p(1)), values2(0:0, 0:p(2)), values3(0:0, 0:p(3))
            integer :: first(3), a, b, local, global, anchor, l1, l2, l3, coordinate, exponent_

            ders1 = 0.0_rk
            ders2 = 0.0_rk
            ders3 = 0.0_rk
            ders2(0, 0) = 1.0_rk
            ders3(0, 0) = 1.0_rk
            first = 1
            call axis_jet(1, parameter(1), order, original, first(1), ders1)
            if (ndim >= 2) call axis_jet(2, parameter(2), order, original, first(2), ders2)
            if (ndim == 3) call axis_jet(3, parameter(3), order, original, first(3), ders3)
            if (order == 0) then
                values1(0, :) = ders1(0, :)
                values2(0, :) = ders2(0, :)
                values3(0, :) = ders3(0, :)
                if (rational) then
                    call tensor_basis_derivative_local(first(1), n(1), values1, first(2), n(2), values2, first(3), &
                        n(3), values3, basis, wc)
                else
                    call tensor_basis_derivative_local(first(1), n(1), values1, first(2), n(2), values2, first(3), &
                        n(3), values3, basis)
                end if
            else if (rational) then
                call tensor_basis_derivatives2_local(first(1), n(1), ders1, first(2), n(2), ders2, first(3), n(3), &
                    ders3, basis, gradient, hessian, wc)
            else
                call tensor_basis_derivatives2_local(first(1), n(1), ders1, first(2), n(2), ders2, first(3), n(3), &
                    ders3, basis, gradient, hessian)
            end if
            ok = all(ieee_is_finite(basis)) .and. abs(sum(basis) - 1.0_rk) <= 256.0_rk * epsilon(1.0_rk) * size(basis)
            if (any(first /= span%first)) call prepare_span(first, span)
            offset_power = span%power
            ok = ok .and. span%valid
            anchor = first(1) + n(1) * (first(2) - 1 + n(2) * (first(3) - 1))
            offset = 0.0_rk
            jacobian = 0.0_rk
            curvature = 0.0_rk
            do l3 = 0, p(3)
                do l2 = 0, p(2)
                    do l1 = 0, p(1)
                        local = l1 + (p(1) + 1) * (l2 + (p(2) + 1) * l3)
                        global = first(1) + l1 + n(1) * (first(2) + l2 - 1 + n(2) * (first(3) + l3 - 1))
                        do coordinate = 1, ncoord
                            offset(coordinate) = offset(coordinate) + basis(local) * span%delta(coordinate, local)
                            if (order == 0) cycle
                            call scaled_difference(xc(anchor, coordinate), xc(global, coordinate), delta, exponent_)
                            component = scale(delta, exponent_ - offset_power)
                            if (delta /= 0 .and. component == 0) ok = .false.
                            do a = 1, ndim
                                jacobian(coordinate, a) = jacobian(coordinate, a) + gradient(local, a) * component
                                do b = 1, ndim
                                    value = hessian(local, a, b) * component
                                    curvature(coordinate, a, b) = curvature(coordinate, a, b) + value
                                end do
                            end do
                        end do
                    end do
                end do
            end do
            if (original) then
                offset = 0.0_rk
                do coordinate = 1, ncoord
                    exponent_ = -huge(1)
                    do l3 = 0, p(3)
                        do l2 = 0, p(2)
                            do l1 = 0, p(1)
                                global = first(1) + l1 + n(1) * (first(2) + l2 - 1 + n(2) * (first(3) + l3 - 1))
                                local = l1 + (p(1) + 1) * (l2 + (p(2) + 1) * l3)
                                if (basis(local) == 0 .or. xc(global, coordinate) == 0) cycle
                                value = fraction(basis(local)) * fraction(xc(global, coordinate))
                                exponent_ = max(exponent_, exponent(basis(local)) + exponent(xc(global, &
                                    coordinate)) + exponent(value))
                            end do
                        end do
                    end do
                    if (exponent_ == -huge(1)) cycle
                    do l3 = 0, p(3)
                        do l2 = 0, p(2)
                            do l1 = 0, p(1)
                                local = l1 + (p(1) + 1) * (l2 + (p(2) + 1) * l3)
                                global = first(1) + l1 + n(1) * (first(2) + l2 - 1 + n(2) * (first(3) + l3 - 1))
                                if (basis(local) == 0 .or. xc(global, coordinate) == 0) cycle
                                value = fraction(basis(local)) * fraction(xc(global, coordinate))
                                component = scale(value, exponent(basis(local)) + exponent(xc(global, &
                                    coordinate)) - exponent_)
                                if (component == 0) ok = .false.
                                offset(coordinate) = offset(coordinate) + component
                            end do
                        end do
                    end do
                    offset(coordinate) = scale(offset(coordinate), exponent_)
                end do
            end if
            ok = ok .and. all(ieee_is_finite(offset)) .and. all(ieee_is_finite(jacobian)) .and. &
                all(ieee_is_finite(curvature))
        end subroutine evaluate

        pure subroutine axis_jet(direction, parameter, order, original, first, ders)
            integer, intent(in) :: direction, order
            real(rk), intent(in) :: parameter
            logical, intent(in) :: original
            integer, intent(out) :: first
            real(rk), intent(out), contiguous :: ders(0:, 0:)
            real(rk) :: value
            if (original) then
                value = map_parameter(parameter, axis(direction)%source, n(direction), p(direction), wrapped(direction))
                call basis_bspline_der_all_active(value, axis(direction)%source, n(direction), p(direction), order, &
                    first, ders)
            else
                value = map_parameter(parameter, axis(direction)%knots, n(direction), p(direction), wrapped(direction))
                call basis_bspline_der_all_active(value, axis(direction)%knots, n(direction), p(direction), order, &
                    first, ders)
            end if
        end subroutine axis_jet
    end subroutine nearest_spline_point

    !> Seeds on each nonzero span, including right traces and adjacent left parameters.
    pure function projection_seeds(knot, nc, degree) result(seeds)
        real(rk), intent(in) :: knot(:)
        integer, intent(in) :: nc, degree
        real(rk), allocatable :: seeds(:)
        real(rk), allocatable :: work(:)
        real(rk) :: candidates(3)
        integer :: i, j, count_

        allocate(work(3 * size(knot) + 1))
        count_ = 0
        do i = degree + 1, nc
            if (knot(i + 1) <= knot(i)) cycle
            candidates = [knot(i), 0.5_rk * knot(i) + 0.5_rk * knot(i + 1), nearest(knot(i + 1), -1.0_rk)]
            do j = 1, 3
                if (count_ > 0) then
                    if (candidates(j) <= work(count_)) cycle
                end if
                count_ = count_ + 1
                work(count_) = candidates(j)
            end do
        end do
        count_ = count_ + 1
        work(count_) = knot(nc + 1)
        seeds = work(:count_)
    end function projection_seeds

    pure subroutine projection_error(err, code, message, suggestion)
        type(debug), intent(inout) :: err
        integer, intent(in) :: code
        character(*), intent(in) :: message, suggestion

        call err%set(code = code, category = "analysis", location = "closest_point", message = message, &
            suggestion = suggestion, severity = debug_error)
    end subroutine projection_error
end module forcad_core_projection
