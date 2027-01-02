! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Validate, edit, copy and contract control nets and rational weights.
module forcad_core_controls

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error

    use forcad_core_diagnostics, only: invalid_coordinate, invalid_weight, missing_controls
    use forcad_core_kinds, only: rk

    implicit none(type, external)
    private

    public :: check_coordinates, check_weight, check_weight_count, edit_coordinate, edit_coordinates, edit_weight, edit_weights, &
        get_array, initialize_weights, nonuniform_weights, project_control_layers, valid_weight, valid_weights

    interface get_array
        module procedure get_real_vector, get_real_matrix
    end interface get_array

contains

    !> Copy owned real-vector data or return an allocated empty result.
    pure subroutine get_real_vector(input, output, ok)
        real(rk), allocatable, intent(in) :: input(:)
        real(rk), allocatable, intent(out) :: output(:)
        logical, intent(in) :: ok
        if (ok .and. allocated(input)) then
            output = input
        else
            allocate(output(0))
        end if
    end subroutine get_real_vector

    !> Copy owned real-matrix data without an intermediate return-value array.
    pure subroutine get_real_matrix(input, output, ok)
        real(rk), allocatable, intent(in) :: input(:, :)
        real(rk), allocatable, intent(out) :: output(:, :)
        logical, intent(in) :: ok
        if (ok .and. allocated(input)) then
            output = input
        else
            allocate(output(0, 0))
        end if
    end subroutine get_real_matrix

    !> Positive control-layer contraction with independent coordinate/weight gauges.
    !! Only the supplied layer window is read; output direction one remains fastest.
    pure subroutine project_control_layers(xc, wc, nc, dir, first, a, weighted, xout, wout, err)
        real(rk), intent(in) :: xc(:, :), a(:, :)
        real(rk), allocatable, intent(in) :: wc(:)
        integer, intent(in) :: nc(:), dir, first
        logical, intent(in) :: weighted
        real(rk), allocatable, intent(out) :: xout(:, :), wout(:)
        type(debug), intent(inout) :: err
        real(rk) :: weights(size(a, 2)), factors(3), total, denominator, value
        integer :: indices(size(a, 2)), stride, nline, line, row, point, a_, c, pass, power, largest, weight_power
        integer :: lower, upper, gauge
        integer, allocatable :: weight_powers(:)

        stride = product(nc(:dir - 1))
        nline = product(nc) / nc(dir)
        allocate(xout(nline * size(a, 1), size(xc, 2)))
        if (weighted) allocate(wout(size(xout, 1)), weight_powers(size(xout, 1)))
        do point = 0, size(xout, 1) - 1
            row = mod(point / stride, size(a, 1)) + 1
            line = mod(point, stride) + stride * (point / (stride * size(a, 1)))
            indices = mod(line, stride) + nc(dir) * stride * (line / stride) + 1 + stride * [(first + a_ - 2, a_ = 1, &
                size(a, 2))]
            weights = 1.0_rk
            if (weighted) weights = wc(indices)
            denominator = 1.0_rk
            weight_power = 0
            do c = merge(0, 1, weighted), size(xc, 2)
                largest = -huge(0)
                total = 0.0_rk
                do pass = 1, 2
                    do a_ = 1, size(a, 2)
                        factors = [a(row, a_), weights(a_), 1.0_rk]
                        if (c > 0) factors(3) = xc(indices(a_), c)
                        if (any(factors == 0.0_rk)) cycle
                        power = sum(exponent(factors))
                        if (pass == 1) then
                            largest = max(largest, power)
                        else
                            total = total + scale(product(fraction(factors)), power - largest)
                        end if
                    end do
                end do
                if (c == 0) then
                    denominator = total
                    weight_power = largest
                    wout(point + 1) = fraction(total)
                    weight_powers(point + 1) = largest + exponent(total)
                else
                    value = 0.0_rk
                    if (total /= 0.0_rk) value = scale(fraction(total) / fraction(denominator), &
                        exponent(total) - exponent(denominator) + largest - weight_power)
                    xout(point + 1, c) = value
                end if
            end do
        end do
        decoding: block
            if (.not. all(ieee_is_finite(xout))) exit decoding
            if (allocated(wout)) then
                lower = maxval(weight_powers) - maxexponent(1.0_rk)
                upper = minval(weight_powers) - minexponent(1.0_rk)
                if (lower > upper) upper = upper + digits(1.0_rk) - 1
                if (lower > upper) exit decoding
                gauge = max(lower, min(maxval(weight_powers), upper))
                do line = 1, size(xout, 1)
                    power = weight_powers(line) - gauge
                    value = scale(wout(line), power)
                    if (.not. ieee_is_finite(value) .or. value <= 0.0_rk) exit decoding
                    if (scale(value, -power) /= wout(line)) exit decoding
                    wout(line) = value
                end do
            end if
            return
        end block decoding
        deallocate(xout)
        if (allocated(wout)) deallocate(wout)
        call err%set(code = 1035, category = "geometry", location = "project_control_layers", &
            message = "The contracted controls or weights are outside the floating-point range.", &
            suggestion = "Rescale the source coordinates or weights.", severity = debug_error)
    end subroutine project_control_layers

    !> Apply an exact coordinate change. Rejections and no-ops retain all sampled data.
    pure subroutine edit_coordinate(points, value, num, dir, changed, err)
        real(rk), allocatable, intent(inout) :: points(:, :)
        real(rk), intent(in) :: value
        integer, intent(in) :: num, dir
        logical, intent(out) :: changed
        type(debug), intent(inout) :: err

        changed = .false.
        if (.not. err%ok) return
        if (.not. allocated(points)) then
            call missing_controls(err, "set_control_points")
        else if (num < 1 .or. num > size(points, 1)) then
            call err%set(code = 1004, category = "geometry", location = "set_control_points", &
                message = "The control point index is outside the control net.", &
                suggestion = "Choose an existing control point, starting at index 1.", severity = debug_error)
        else if (dir < 1 .or. dir > size(points, 2)) then
            call err%set(code = 1005, category = "geometry", location = "set_control_points", &
                message = "The coordinate direction is outside the embedding dimension.", &
                suggestion = "Choose an existing coordinate direction, starting at index 1.", severity = debug_error)
        else if (.not. ieee_is_finite(value)) then
            call invalid_coordinate(err, "set_control_points")
        else if (points(num, dir) /= value) then
            points(num, dir) = value
            changed = .true.
        end if
    end subroutine edit_coordinate

    pure subroutine check_coordinates(values, location, err)
        real(rk), intent(in) :: values(:, :)
        character(*), intent(in) :: location
        type(debug), intent(inout) :: err

        if (size(values, 1) < 1 .or. size(values, 2) < 1) then
            call missing_controls(err, location)
        else if (.not. all(ieee_is_finite(values))) then
            call invalid_coordinate(err, location)
        end if
    end subroutine check_coordinates

    pure subroutine edit_coordinates(points, values, spatial, changed, err)
        real(rk), allocatable, intent(inout) :: points(:, :)
        real(rk), intent(in) :: values(:, :)
        logical, optional, intent(in) :: spatial
        logical, intent(out) :: changed
        type(debug), intent(inout) :: err

        changed = .false.
        if (.not. err%ok) return
        if (.not. allocated(points)) then
            call missing_controls(err, "set_control_points")
            return
        end if
        call check_control_update(values, shape(points), spatial, err)
        if (.not. err%ok) return
        if (size(values, 2) == size(points, 2)) then
            if (all(values == points)) return
        end if
        points = values
        changed = .true.
    end subroutine edit_coordinates

    pure subroutine check_control_update(values, old_shape, spatial, err)
        real(rk), intent(in) :: values(:, :)
        integer, intent(in) :: old_shape(2)
        logical, optional, intent(in) :: spatial
        type(debug), intent(inout) :: err
        logical :: promote

        promote = .false.
        if (present(spatial)) promote = spatial .and. old_shape(2) < 3 .and. size(values, 2) == 3
        if (size(values, 1) /= old_shape(1) .or. (size(values, 2) /= old_shape(2) .and. .not. promote)) then
            call err%set(code = 1008, category = "geometry", location = "set_control_points", &
                message = "The replacement coordinates do not match the control net.", &
                suggestion = "Keep the current shape or use spatial=.true. to promote controls to XYZ.", &
                severity = debug_error)
        else
            call check_coordinates(values, "set_control_points", err)
        end if
    end subroutine check_control_update

    pure elemental logical function valid_weight(value) result(valid)
        real(rk), intent(in) :: value

        valid = ieee_is_finite(value)
        if (valid) valid = value > 0.0_rk
    end function valid_weight

    !> Report an invalid scalar before editing a rational control point.
    pure subroutine check_weight(value, diagnostic)
        real(rk), intent(in) :: value
        type(debug), intent(out) :: diagnostic

        if (.not. valid_weight(value)) call invalid_weight(diagnostic, "set_weights")
    end subroutine check_weight

    !> NURBS weights are nonempty, finite, and strictly positive.
    pure logical function valid_weights(wc) result(valid)
        real(rk), intent(in) :: wc(:)

        valid = size(wc) > 0 .and. all(valid_weight(wc))
    end function valid_weights

    pure subroutine check_weight_count(count, n, location, err)
        integer, intent(in) :: count, n
        character(*), intent(in) :: location
        type(debug), intent(inout) :: err

        if (count /= n .or. n < 1) then
            call err%set(code = 1002, category = "geometry", location = location, &
                message = "The weight count does not match the control net.", &
                suggestion = "Supply one weight for each control point.", severity = debug_error)
        end if
    end subroutine check_weight_count

    !> Initialize an explicit vector or restore implicit unit weights after all other set checks.
    pure subroutine initialize_weights(weights, values, n, rational, err)
        real(rk), allocatable, intent(inout) :: weights(:)
        real(rk), optional, intent(in) :: values(:)
        integer, intent(in) :: n
        logical, intent(inout) :: rational
        type(debug), intent(inout) :: err

        if (present(values)) then
            call check_weight_count(size(values), n, "define", err)
            if (.not. err%ok) return
            if (.not. valid_weights(values)) then
                call invalid_weight(err, "define")
                return
            end if
            weights = values
            rational = nonuniform_weights(values)
        else
            if (allocated(weights)) deallocate(weights)
            rational = .false.
        end if
    end subroutine initialize_weights

    pure subroutine edit_weight(weights, n, value, num, rational, changed, err)
        real(rk), allocatable, intent(inout) :: weights(:)
        integer, intent(in) :: n, num
        real(rk), intent(in) :: value
        logical, intent(inout) :: rational
        logical, intent(out) :: changed
        type(debug), intent(inout) :: err

        changed = .false.
        if (.not. err%ok) return
        if (num < 1 .or. num > n) then
            call err%set(code = 1001, category = "geometry", location = "set_weights", &
                message = "The weight index is outside the control net.", &
                suggestion = "Choose an existing control point, starting at index 1.", severity = debug_error)
            return
        end if
        call check_weight(value, err)
        if (.not. err%ok) return
        if (allocated(weights)) then
            if (weights(num) == value) return
        else
            if (value == 1.0_rk) return
            allocate(weights(n), source = 1.0_rk)
        end if
        weights(num) = value
        rational = nonuniform_weights(weights, num)
        changed = .true.
    end subroutine edit_weight

    pure subroutine edit_weights(weights, n, values, rational, changed, err)
        real(rk), allocatable, intent(inout) :: weights(:)
        integer, intent(in) :: n
        real(rk), intent(in) :: values(:)
        logical, intent(inout) :: rational
        logical, intent(out) :: changed
        type(debug), intent(inout) :: err
        integer :: first, last, i

        changed = .false.
        if (.not. err%ok) return
        call check_weight_count(size(values), n, "set_weights", err)
        if (.not. err%ok) return

        ! Equal entries are already valid. Touch only the range that can differ.
        if (allocated(weights)) then
            do first = 1, n
                if (values(first) /= weights(first)) exit
            end do
            if (first > n) return
            do last = n, first + 1, -1
                if (values(last) /= weights(last)) exit
            end do
        else
            if (all(values == 1.0_rk)) return
            first = 1
            last = n
        end if
        do i = first, last
            if (.not. valid_weight(values(i))) exit
        end do
        if (i <= last) then
            call invalid_weight(err, "set_weights")
            return
        end if
        if (.not. allocated(weights)) allocate(weights(n))
        weights(first:last) = values(first:last)
        rational = nonuniform_weights(weights, first)
        changed = .true.
    end subroutine edit_weights

    !> Only exactly equal weights cancel from the rational basis.
    pure logical function nonuniform_weights(wc, changed) result(nonuniform)
        real(rk), intent(in) :: wc(:)
        integer, optional, intent(in) :: changed !! Check the edited control first, if known.

        nonuniform = .false.
        if (size(wc) < 2) return
        if (present(changed)) then
            if (changed > 1 .and. changed <= size(wc)) then
                nonuniform = wc(changed) /= wc(1)
                if (nonuniform) return
            end if
        end if
        nonuniform = any(wc(2:) /= wc(1))
    end function nonuniform_weights
end module forcad_core_controls
