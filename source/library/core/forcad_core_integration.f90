! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Integrate spline elements and map derivatives to physical coordinates.
module forcad_core_integration

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value

    use fordebug, only: debug, debug_error

    use forcad_core_algebra, only: jacobian_frame, scaled_norm, scaled_product
    use forcad_core_controls, only: valid_weights
    use forcad_core_diagnostics, only: check_quadrature, invalid_element, invalid_embedding, invalid_spline, &
        quadrature_failure, return_issue
    use forcad_core_kinds, only: rk, pi
    use forcad_core_knots, only: active_span, valid_knot_vector
    use forcad_core_splines, only: spline_element, spline_span_plan, tensor_basis_jet

    implicit none(type, external)
    private

    public :: accumulate_measure, curve_frame, gauss_legendre, measure_counts, tensor_ansatz, tensor_ansatz_element, tensor_measure

    type :: element_rule
        integer :: nlocal = 0, ncoord = 0, ndim = 0, nq = 0
        integer, allocatable :: nodes(:)
        real(rk) :: bounds(2, 3)
        real(rk), allocatable :: parameters(:, :), weights(:)
    end type element_rule

    type :: integration_operations
    contains

        procedure, nopass :: accumulate_measure
        procedure, private, nopass :: gauss_legendre_1d
        procedure, private, nopass :: gauss_legendre_2d
        procedure, private, nopass :: gauss_legendre_3d
        procedure, private, nopass :: gauss_legendre_tensor
        generic :: gauss_legendre => gauss_legendre_1d, gauss_legendre_2d, gauss_legendre_3d, gauss_legendre_tensor
        procedure, nopass :: jacobian_frame
        procedure, nopass :: map_basis_derivatives
    end type integration_operations

    type(integration_operations), parameter, public :: integration = integration_operations()

    interface resize_buffer
        module procedure resize_rank_1, resize_rank_2, resize_rank_3, resize_rank_4, resize_rank_5
    end interface resize_buffer

    !> Generate tensor-product Gauss-Legendre points and weights.
    !!
    !! Despite its name, `degree` is the number of quadrature points minus one.
    !! Thus \(n_q=degree+1\) points integrate every univariate polynomial of
    !! degree at most \(2n_q-1=2\,degree+1\) exactly in exact arithmetic.
    !! Tensor products have this directional exactness separately in each
    !! coordinate.
    !!
    !! **Original reference:** C. F. Gauss, *Methodus nova integralium valores
    !! per approximationem inveniendi*, H. Dieterich, Gottingae, 1815.
    !! [Digitized original](https://gallica.bnf.fr/ark:/12148/bpt6k2412190).
    interface gauss_legendre
        module procedure gauss_legendre_1d
        module procedure gauss_legendre_2d
        module procedure gauss_legendre_3d, gauss_legendre_tensor
    end interface gauss_legendre

contains

    !> Retain an analysis work buffer when its shape is unchanged.
    pure subroutine resize_rank_1(buffer, counts)
        real(rk), allocatable, intent(inout) :: buffer(:)
        integer, intent(in) :: counts(1)
        if (allocated(buffer)) then
            if (any(shape(buffer) /= counts)) deallocate(buffer)
        end if
        if (.not. allocated(buffer)) allocate(buffer(counts(1)))
    end subroutine resize_rank_1

    !> Retain an analysis work buffer when its shape is unchanged.
    pure subroutine resize_rank_2(buffer, counts)
        real(rk), allocatable, intent(inout) :: buffer(:, :)
        integer, intent(in) :: counts(2)
        if (allocated(buffer)) then
            if (any(shape(buffer) /= counts)) deallocate(buffer)
        end if
        if (.not. allocated(buffer)) allocate(buffer(counts(1), counts(2)))
    end subroutine resize_rank_2

    !> Retain an analysis work buffer when its shape is unchanged.
    pure subroutine resize_rank_3(buffer, counts)
        real(rk), allocatable, intent(inout) :: buffer(:, :, :)
        integer, intent(in) :: counts(3)
        if (allocated(buffer)) then
            if (any(shape(buffer) /= counts)) deallocate(buffer)
        end if
        if (.not. allocated(buffer)) allocate(buffer(counts(1), counts(2), counts(3)))
    end subroutine resize_rank_3

    !> Retain an analysis work buffer when its shape is unchanged.
    pure subroutine resize_rank_4(buffer, counts)
        real(rk), allocatable, intent(inout) :: buffer(:, :, :, :)
        integer, intent(in) :: counts(4)
        if (allocated(buffer)) then
            if (any(shape(buffer) /= counts)) deallocate(buffer)
        end if
        if (.not. allocated(buffer)) allocate(buffer(counts(1), counts(2), counts(3), counts(4)))
    end subroutine resize_rank_4

    !> Retain an analysis work buffer when its shape is unchanged.
    pure subroutine resize_rank_5(buffer, counts)
        real(rk), allocatable, intent(inout) :: buffer(:, :, :, :, :)
        integer, intent(in) :: counts(5)
        if (allocated(buffer)) then
            if (any(shape(buffer) /= counts)) deallocate(buffer)
        end if
        if (.not. allocated(buffer)) allocate(buffer(counts(1), counts(2), counts(3), counts(4), counts(5)))
    end subroutine resize_rank_5

    !> Contract the local spline jet with the control net in native knot coordinates.
    pure subroutine geometry_jet(xc, param_gradient, jacobian, ids, basis, point, param_hessian, curvature)
        real(rk), intent(in) :: xc(:, :)
        real(rk), contiguous, intent(in) :: param_gradient(:, :)
        real(rk), intent(out) :: jacobian(:, :)
        integer, optional, intent(in) :: ids(:)
        real(rk), optional, intent(in) :: basis(:), param_hessian(:, :, :)
        real(rk), optional, intent(out) :: point(:), curvature(:, :, :)
        real(rk) :: control(size(param_gradient, 1)), origin
        integer :: d, i, j

        do d = 1, size(xc, 2)
            if (present(ids)) then
                control = xc(ids, d)
            else
                control = xc(:, d)
            end if
            if (present(point)) point(d) = dot_product(basis, control)
            ! Derivatives annihilate constants. Center same-sign controls before
            ! contraction; an interval crossing zero already has a safe origin.
            origin = max(0.0_rk, minval(control)) + min(0.0_rk, maxval(control))
            control = control - origin
            do j = 1, size(jacobian, 2)
                ! Use each contiguous basis column, as for the geometric Hessian.
                jacobian(d, j) = dot_product(control, param_gradient(:, j))
                if (.not. present(param_hessian) .or. .not. present(curvature)) cycle
                do i = 1, j
                    curvature(d, i, j) = dot_product(control, param_hessian(:, i, j))
                    curvature(d, j, i) = curvature(d, i, j)
                end do
            end do
        end do
    end subroutine geometry_jet

    !> Map one tensor-product analysis point using its active controls.
    !! Widths and the Gauss weight belong to the parent-to-knot map.
    !! Parametric and physical Hessians are supplied together when requested.
    pure subroutine map_analysis_point(xc, ids, basis, param_gradient, widths, gauss_weight, strict, gradient, &
        measure, valid, point, jacobian, param_hessian, physical_hessian, dmeasure_dxc, dmeasure_dlogwc, &
        dgradient_dxc, dgradient_dlogwc, djacobian_dlogwc)
        real(rk), intent(in) :: xc(:, :), basis(:), widths(:), gauss_weight
        real(rk), contiguous, intent(in) :: param_gradient(:, :)
        integer, intent(in) :: ids(:)
        logical, intent(in) :: strict
        real(rk), intent(out) :: gradient(:, :), measure
        logical, intent(out) :: valid
        real(rk), intent(out), optional :: point(:), jacobian(:, :), physical_hessian(:, :, :)
        real(rk), intent(in), optional :: param_hessian(:, :, :)
        real(rk), intent(out), optional :: dmeasure_dxc(:, :), dmeasure_dlogwc(:)
        real(rk), intent(out), optional :: dgradient_dxc(:, :, :, :), dgradient_dlogwc(:, :, :)
        real(rk), intent(out), optional :: djacobian_dlogwc(:, :, :)
        real(rk) :: q(size(xc, 2), size(widths))
        real(rk) :: tangent(size(xc, 2), size(widths)), frame(size(xc, 2), size(widths))
        real(rk) :: curvature(size(xc, 2), size(widths), size(widths)), density
        logical :: inverted, design_gradient

        call geometry_jet(xc, param_gradient, tangent, ids, basis, point, param_hessian, curvature)
        design_gradient = present(dgradient_dxc) .or. present(dgradient_dlogwc)
        if (design_gradient) then
            call jacobian_frame(tangent, frame, density, inverted, valid, q)
        else
            call jacobian_frame(tangent, frame, density, inverted, valid)
        end if
        valid = valid .and. (.not. strict .or. .not. inverted)
        if (.not. valid) return
        if (present(jacobian)) jacobian = tangent
        call map_basis_derivatives(param_gradient, frame, gradient, param_hessian, curvature, physical_hessian)
        measure = scaled_product([density, widths, gauss_weight])
        valid = ieee_is_finite(measure) .and. measure > 0.0_rk .and. all(ieee_is_finite(gradient)) .and. &
            all(ieee_is_finite(basis))
        if (present(point)) valid = valid .and. all(ieee_is_finite(point))
        if (present(physical_hessian)) valid = valid .and. all(ieee_is_finite(physical_hessian))
        if (valid .and. (present(dmeasure_dxc) .or. present(dmeasure_dlogwc))) then
            call measure_sensitivity(measure, size(widths), basis, gradient, xc, ids, valid, dmeasure_dxc, &
                dmeasure_dlogwc)
        end if
        if (valid .and. design_gradient) then
            call gradient_sensitivity(basis, gradient, q, xc, ids, valid, dgradient_dxc, dgradient_dlogwc, &
                param_gradient)
        end if
        if (valid .and. present(djacobian_dlogwc)) then
            call jacobian_log_sensitivity(basis, param_gradient, tangent, xc, djacobian_dlogwc, valid, ids)
        end if
    end subroutine map_analysis_point

    !> Map local parametric gradients and symmetric Hessians to physical coordinates.
    !! frame=J*(J^T*J)^(-1) is supplied by jacobian_frame. The Hessian inputs
    !! are required together with physical_hessian. Shapes must match, with
    !! one through three parametric directions; arbitrary embeddings are allowed.
    pure subroutine map_basis_derivatives(param_gradient, frame, physical_gradient, param_hessian, geometry_hessian, &
        physical_hessian)
        real(rk), intent(in) :: param_gradient(:, :), frame(:, :)
        real(rk), intent(out) :: physical_gradient(:, :)
        real(rk), intent(in), optional :: param_hessian(:, :, :), geometry_hessian(:, :, :)
        real(rk), intent(out), optional :: physical_hessian(:, :, :)
        real(rk), parameter :: safe = sqrt(sqrt(sqrt(tiny(1.0_rk))))
        real(rk) :: corrected(3, 3), value, fixed_frame(3, 3), mapped(3, 3)
        integer :: a, d, e, i, j, ndim, ncoord
        logical :: bounded

        physical_gradient = matmul(param_gradient, transpose(frame))
        if (.not. present(physical_hessian)) return
        ndim = size(param_gradient, 2)
        ncoord = size(frame, 1)
        fixed_frame = 0.0_rk
        if (ncoord <= 3) fixed_frame(:ncoord, :ndim) = frame
        corrected = 0.0_rk
        bounded = ncoord <= 3 .and. all(frame == 0.0_rk .or. (abs(frame) >= safe .and. &
            abs(frame) <= 1.0_rk / safe)) .and. all(param_hessian == 0.0_rk .or. (abs(param_hessian) >= safe .and. &
            abs(param_hessian) <= 1.0_rk / safe)) .and. all(geometry_hessian == 0.0_rk .or. &
            (abs(geometry_hessian) >= safe .and. abs(geometry_hessian) <= 1.0_rk / safe)) .and. &
            all(physical_gradient == 0.0_rk .or. (abs(physical_gradient) >= safe .and. &
            abs(physical_gradient) <= 1.0_rk / safe))
        ! Reuse the output prefix for the parameter-space curvature correction.
        do j = 1, ndim
            do i = 1, ndim
                physical_hessian(:, i, j) = param_hessian(:, i, j) - matmul(physical_gradient, geometry_hessian(:, i, &
                    j))
            end do
        end do
        do a = 1, size(param_gradient, 1)
            corrected(:ndim, :ndim) = physical_hessian(a, :ndim, :ndim)
            if (bounded) then
                mapped = matmul(fixed_frame, matmul(corrected, transpose(fixed_frame)))
                physical_hessian(a, :, :) = mapped(:ncoord, :ncoord)
                cycle
            end if
            do e = 1, size(frame, 1)
                do d = 1, e
                    value = 0.0_rk
                    do j = 1, ndim
                        do i = 1, ndim
                            value = value + scaled_product([frame(d, i), corrected(i, j), frame(e, j)])
                        end do
                    end do
                    physical_hessian(a, d, e) = value
                    if (d /= e) physical_hessian(a, e, d) = value
                end do
            end do
        end do
    end subroutine map_basis_derivatives

    !> Relative controls P_a-X expressed as offset(a,d)*radix**power(d).
    !! Center at the largest basis coefficient to preserve translations and tiny weights.
    pure subroutine relative_controls(basis, xc, ids, offset, power, residual, residual_power, param_gradient)
        real(rk), intent(in) :: basis(:), xc(:, :)
        integer, intent(in), optional :: ids(:)
        real(rk), intent(out) :: offset(:, :)
        integer, intent(out) :: power(:)
        real(rk), intent(out), optional :: residual(:, :)
        integer, intent(out), optional :: residual_power(:)
        real(rk), intent(in), optional :: param_gradient(:, :)
        integer :: d, anchor, largest

        anchor = maxloc(basis, dim = 1)
        do d = 1, size(xc, 2)
            if (present(ids)) then
                offset(:, d) = xc(ids, d)
            else
                offset(:, d) = xc(:, d)
            end if
            largest = exponent(maxval(abs(offset(:, d))))
            power(d) = min(largest, 0) + max(0, largest - maxexponent(1.0_rk) + 2)
            offset(:, d) = scale(offset(:, d), -power(d))
            offset(:, d) = offset(:, d) - offset(anchor, d)
        end do
        if (present(residual)) then
            residual = offset
            residual_power = power
            if (present(param_gradient)) call remove_tangent_offsets(residual, residual_power, param_gradient)
            do d = 1, size(xc, 2)
                residual(:, d) = residual(:, d) - dot_product(basis, residual(:, d))
            end do
        end if
        do d = 1, size(xc, 2)
            offset(:, d) = offset(:, d) - dot_product(basis, offset(:, d))
        end do
    end subroutine relative_controls

    !> Subtract a tangent vector from every local control displacement without
    !! changing its normal projection. A pivot control removes the affine part
    !! before differentiating, so a long flat direction cancels before scaling.
    pure subroutine remove_tangent_offsets(offset, power, param_gradient)
        real(rk), intent(inout) :: offset(:, :)
        integer, intent(inout) :: power(:)
        real(rk), intent(in) :: param_gradient(:, :)
        real(rk) :: derivative(size(offset, 1)), ratio(size(offset, 1)), tangent(size(offset, 2)), correction
        integer :: axis, d, pivot, row, exponent_

        do axis = 1, size(param_gradient, 2)
            do d = 1, size(offset, 2)
                exponent_ = exponent(maxval(abs(offset(:, d))))
                offset(:, d) = scale(offset(:, d), -exponent_)
                power(d) = power(d) + exponent_
            end do
            derivative = scale(param_gradient(:, axis), -exponent(maxval(abs(param_gradient(:, axis)))))
            tangent = matmul(derivative, offset)
            pivot = maxloc(abs(tangent), dim = 1)
            if (tangent(pivot) == 0.0_rk) cycle
            row = maxloc(abs(offset(:, pivot)), dim = 1)
            ratio = offset(:, pivot) / offset(row, pivot)
            do d = 1, size(offset, 2)
                if (d == pivot) cycle
                offset(:, d) = offset(:, d) - ratio * offset(row, d)
                correction = dot_product(derivative, offset(:, d)) / tangent(pivot)
                offset(:, d) = offset(:, d) - correction * offset(:, pivot)
            end do
            offset(:, pivot) = 0.0_rk
        end do
    end subroutine remove_tangent_offsets

    !> Return bias + sum(x*y*radix**shifts) as value*radix**power.
    pure subroutine design_dot(x, y, shifts, bias, wide, value, power)
        real(rk), intent(in) :: x(:), y(:), bias
        integer, intent(in) :: shifts(:)
        logical, intent(in) :: wide
        real(rk), intent(out) :: value
        integer, intent(out) :: power
        real(rk) :: terms(0:size(x))
        integer :: powers(0:size(x))

        power = 0
        if (.not. wide) then
            value = bias + dot_product(x, y)
        else
            terms(0) = fraction(bias)
            powers(0) = exponent(bias)
            terms(1:) = fraction(x) * fraction(y)
            powers(1:) = exponent(x) + exponent(y) + shifts
            if (any(terms /= 0.0_rk)) power = maxval(powers, mask = terms /= 0.0_rk)
            value = sum(scale(terms, powers - power))
        end if
    end subroutine design_dot

    !> Combine two products with independent exponents before rounding to rk.
    pure elemental real(rk) function design_sum(a, b, p, c, d, q, wide) result(v)
        real(rk), intent(in) :: a, b, c, d
        integer, intent(in) :: p, q
        logical, intent(in) :: wide
        integer :: power
        if (wide) then
            call design_dot([a, c], [b, d], [p, q], 0.0_rk, .true., v, power)
            v = scale(v, power)
        else
            v = a * b + c * d
        end if
    end function design_sum

    !> Differentiate the geometry Jacobian at fixed knot parameters.
    !! Differentiating R_b*(P_b-X) in direction alpha gives the b-th log-weight column.
    pure subroutine jacobian_log_sensitivity(basis, param_gradient, jacobian, xc, djacobian_dlogwc, valid, ids)
        real(rk), intent(in) :: basis(:), param_gradient(:, :), jacobian(:, :), xc(:, :)
        real(rk), intent(out) :: djacobian_dlogwc(:, :, :)
        logical, intent(out) :: valid
        integer, optional, intent(in) :: ids(:)
        real(rk) :: offset(size(basis), size(xc, 2))
        integer :: b, alpha, power(size(xc, 2))
        integer, parameter :: safe_power = maxexponent(1.0_rk) / 4
        logical :: wide

        call relative_controls(basis, xc, ids, offset, power)
        wide = any(power /= 0) .or. any(abs(exponent(offset)) > safe_power) .or. &
            any(abs(exponent(basis)) > safe_power) .or. any(abs(exponent(param_gradient)) > safe_power) .or. &
            any(abs(exponent(jacobian)) > safe_power)
        do b = 1, size(basis)
            do alpha = 1, size(jacobian, 2)
                djacobian_dlogwc(:, alpha, b) = design_sum(offset(b, :), param_gradient(b, alpha), power, -basis(b), &
                    jacobian(:, alpha), 0, wide)
            end do
        end do
        valid = all(ieee_is_finite(djacobian_dlogwc))
    end subroutine jacobian_log_sensitivity

    !> Derivatives of one weighted physical measure at fixed knot parameters.
    !! For local rational basis R and physical gradient g, they are m*g_a and
    !! m*((P_a-X) dot g_a - ndim*R_a) for a regular patch of any codimension.
    pure subroutine measure_sensitivity(measure, ndim, basis, gradient, xc, ids, valid, dmeasure_dxc, dmeasure_dlogwc)
        real(rk), intent(in) :: measure, basis(:), gradient(:, :), xc(:, :)
        integer, intent(in) :: ndim
        integer, optional, intent(in) :: ids(:)
        logical, intent(out) :: valid
        real(rk), optional, intent(out) :: dmeasure_dxc(:, :), dmeasure_dlogwc(:)
        real(rk) :: value
        real(rk), allocatable :: offset(:, :)
        integer :: a, power, axis_power(size(xc, 2))

        valid = ieee_is_finite(measure) .and. measure > 0.0_rk
        if (.not. valid) return
        if (present(dmeasure_dxc)) then
            dmeasure_dxc = measure * gradient
            valid = all(ieee_is_finite(dmeasure_dxc))
        end if
        if (.not. valid .or. .not. present(dmeasure_dlogwc)) return
        allocate(offset(size(basis), size(xc, 2)))
        call relative_controls(basis, xc, ids, offset, axis_power)
        do a = 1, size(basis)
            call design_dot(gradient(a, :), offset(a, :), axis_power, -ndim * basis(a), .true., value, power)
            dmeasure_dlogwc(a) = scale(fraction(measure) * fraction(value), exponent(measure) + exponent(value) + power)
        end do
        valid = all(ieee_is_finite(dmeasure_dlogwc))
    end subroutine measure_sensitivity

    !> Design derivatives of the ambient physical basis gradients at fixed parameters.
    !! Write N=I-QQ^T, h_ab=g_a dot g_b, and v_b=P_b-X. Then
    !! d g_a/d P_bj = h_ab N(:,j) - g_b g_aj, including changes of the tangent plane.
    !! The log-weight derivative contracts this tensor against v_b and adds
    !! (delta_ab-R_a)g_b from differentiating the rational basis.
    pure subroutine gradient_sensitivity(basis, gradient, q, xc, ids, valid, dgradient_dxc, dgradient_dlogwc, &
        param_gradient)
        real(rk), intent(in) :: basis(:), gradient(:, :), q(:, :), xc(:, :)
        integer, intent(in), optional :: ids(:)
        logical, intent(out) :: valid
        real(rk), intent(out), optional :: dgradient_dxc(:, :, :, :), dgradient_dlogwc(:, :, :)
        real(rk), intent(in), optional :: param_gradient(:, :)
        integer, parameter :: safe_power = maxexponent(1.0_rk) / 8
        real(rk) :: normal(size(q, 1), size(q, 1)), h(size(basis)), alpha(size(basis)), normal_offset(size(q, 1))
        real(rk), allocatable :: offset(:, :), residual(:, :)
        integer :: hp(size(basis)), ap(size(basis)), np(size(q, 1)), axis_power(size(q, 1)), zeros(size(q, 1))
        integer :: a, b, i, j, normal_power(size(q, 1))
        logical :: embedded, wide, log_weights

        valid = .true.
        log_weights = present(dgradient_dlogwc)
        if (log_weights .and. size(basis) == size(q, 2) + 1) then
            ! On an affine simplex the physical basis is barycentric for every weight set.
            dgradient_dlogwc = 0.0_rk
            log_weights = .false.
        end if
        if (.not. (present(dgradient_dxc) .or. log_weights)) return
        embedded = size(q, 1) > size(q, 2)
        normal = 0.0_rk
        if (embedded) then
            normal = -matmul(q, transpose(q))
            do i = 1, size(q, 1)
                normal(i, i) = 1.0_rk + normal(i, i)
            end do
            ! N is an orthogonal projector. Reproject nearly tangent coordinate axes to
            ! recover small normal components lost to cancellation in I-Q*Q^T.
            do i = 1, size(q, 1)
                if (normal(i, i) >= 0.5_rk) cycle
                normal(:, i) = matmul(normal, normal(:, i))
                normal(i, :) = normal(:, i)
            end do
        end if
        wide = any(abs(exponent(gradient)) > safe_power)
        if (log_weights) then
            allocate(offset(size(basis), size(q, 1)))
            if (embedded) then
                allocate(residual(size(basis), size(q, 1)))
                call relative_controls(basis, xc, ids, offset, axis_power, residual, normal_power, param_gradient)
                wide = wide .or. any(abs(normal_power) > safe_power)
            else
                call relative_controls(basis, xc, ids, offset, axis_power)
            end if
            wide = wide .or. any(abs(axis_power) > safe_power) .or. any(abs(exponent(offset)) > safe_power)
            if (.not. wide) then
                do i = 1, size(q, 1)
                    offset(:, i) = scale(offset(:, i), axis_power(i))
                    if (embedded) residual(:, i) = scale(residual(:, i), normal_power(i))
                end do
            end if
        end if
        zeros = 0
        h = 0.0_rk
        hp = 0
        normal_offset = 0.0_rk
        np = 0
        do b = 1, size(basis)
            if (embedded) then
                do a = 1, size(basis)
                    call design_dot(gradient(a, :), gradient(b, :), zeros, 0.0_rk, wide, h(a), hp(a))
                end do
            end if
            if (present(dgradient_dxc)) then
                do j = 1, size(q, 1)
                    do i = 1, size(q, 1)
                        dgradient_dxc(:, i, b, j) = design_sum(h, normal(i, j), hp, -gradient(:, j), gradient(b, i), &
                            0, wide)
                    end do
                end do
            end if
            if (log_weights) then
                do a = 1, size(basis)
                    call design_dot(gradient(a, :), offset(b, :), axis_power, basis(a) - merge(1.0_rk, 0.0_rk, &
                        a == b), wide, alpha(a), ap(a))
                end do
                do i = 1, size(q, 1)
                    if (embedded) call design_dot(normal(i, :), residual(b, :), normal_power, 0.0_rk, wide, &
                        normal_offset(i), np(i))
                    dgradient_dlogwc(:, i, b) = design_sum(h, normal_offset(i), hp + np(i), -alpha, gradient(b, i), &
                        ap, wide)
                end do
            end if
        end do
        if (present(dgradient_dxc)) valid = all(ieee_is_finite(dgradient_dxc))
        if (log_weights) valid = valid .and. all(ieee_is_finite(dgradient_dlogwc))
    end subroutine gradient_sensitivity

    !> Resolve the caller's diagnostic and map the selected Gauss points into their knot spans.
    pure subroutine prepare_rule(xc, degree, nc, knot1, knot2, knot3, object_err, err, ie, ngauss, rule, location, ig)
        real(rk), allocatable, intent(in) :: xc(:, :), knot1(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer, intent(in) :: degree(:), nc(:), ie
        integer, optional, intent(in) :: ngauss(:), ig
        type(debug), intent(inout) :: object_err
        type(debug), optional, intent(out) :: err
        type(element_rule), intent(out) :: rule
        character(*), intent(in) :: location
        real(rk), parameter :: unit(2) = [0.0_rk, 1.0_rk]
        type(debug) :: span_status
        integer :: counts(size(nc)), ndim, first, last, q
        integer :: span
        logical :: initialized

        if (present(err)) then
            call err%reset()
        else if (.not. object_err%ok) then
            return
        end if
        ndim = size(nc)
        counts = degree + 1
        if (present(ngauss)) counts = ngauss
        first = 1
        if (present(ig)) first = ig
        initialized = allocated(xc) .and. allocated(knot1)
        if (initialized .and. ndim == 1) initialized = size(xc, 2) > 0
        if (ndim >= 2) initialized = initialized .and. present(knot2)
        if (ndim == 3) initialized = initialized .and. present(knot3)
        if (.not. initialized) then
            call invalid_spline(span_status, location)
        else if (ndim == 3 .and. size(xc, 2) /= 3) then
            call invalid_embedding(span_status, location)
        else
            call check_quadrature(counts, location, last, span_status)
        end if
        if (span_status%ok) then
            if (first < 1 .or. first > last) then
                call span_status%set(code = 1333, category = "analysis", location = location, &
                    message = "The Gauss point index is outside the quadrature rule.", &
                    suggestion = "Choose a one-based index within the number of Gauss points.", severity = debug_error)
            else if (ndim == 1) then
                span = active_span(knot1, nc(1), degree(1), ie)
                if (span > 0) rule%bounds(:, 1) = knot1(span:span + 1)
                if (span == 0) call invalid_element(span_status, location)
            else
                call spline_element(nc, degree, knot1, ie, rule%nodes, rule%bounds(:, :ndim), span_status, knot2, &
                    knot3, operation = location)
            end if
        end if
        if (.not. span_status%ok) then
            call return_issue(object_err, span_status, err)
            return
        end if
        call gauss_legendre(spread(unit, 2, ndim), counts - 1, rule%parameters, rule%weights, ig)
        do q = 1, size(rule%weights)
            rule%parameters(q, :) = rule%bounds(1, :ndim) + rule%parameters(q, :) * (rule%bounds(2, &
                :ndim) - rule%bounds(1, :ndim))
        end do
        ! A single surface query returns empty basis/gradient arrays when the
        ! selected Gauss point rounds onto a neighbouring span. Check before allocation.
        if (present(ig) .and. ndim == 2) then
            if (.not. in_open_span(rule, 1, ndim)) then
                call quadrature_failure(object_err, location, .true., err)
                return
            end if
        end if
        rule%nlocal = product(degree + 1)
        rule%ncoord = size(xc, 2)
        rule%ndim = ndim
        rule%nq = size(rule%weights)
    end subroutine prepare_rule

    pure logical function in_open_span(rule, q, ndim)
        type(element_rule), intent(in) :: rule
        integer, intent(in) :: q, ndim
        in_open_span = all(rule%parameters(q, :) > rule%bounds(1, :ndim) .and. rule%parameters(q, :) < rule%bounds(2, &
            :ndim))
    end function in_open_span

    pure subroutine tensor_ansatz(xc, wc, rational, degree, nc, knot1, knot2, object_err, err, ie, ig, basis, &
        gradient, measure, ngauss, strict, xg, dxg_dxt, d2tgc_dxg2, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, &
        dgradient_dlogwc, knot3, curve_second, djacobian_dxc, djacobian_dlogwc)
        real(rk), allocatable, intent(in) :: xc(:, :), knot1(:)
        real(rk), allocatable, intent(in) :: wc(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer, intent(in) :: degree(:), nc(:), ie, ig
        logical, intent(in) :: rational
        integer, optional, intent(in) :: ngauss(:)
        logical, optional, intent(in) :: strict
        type(debug), intent(inout) :: object_err
        type(debug), optional, intent(out) :: err
        real(rk), allocatable, intent(out) :: basis(:), gradient(:, :)
        real(rk), intent(out) :: measure
        real(rk), allocatable, optional, intent(out) :: xg(:), dxg_dxt(:, :), d2tgc_dxg2(:, :, :)
        real(rk), allocatable, optional, intent(out) :: dmeasure_dxc(:, :), dmeasure_dlogwc(:)
        real(rk), allocatable, optional, intent(out) :: dgradient_dxc(:, :, :, :), dgradient_dlogwc(:, :, :)
        real(rk), allocatable, optional, intent(out) :: djacobian_dxc(:, :), djacobian_dlogwc(:, :, :)
        real(rk), allocatable, optional, intent(out) :: curve_second(:)
        real(rk), allocatable, target :: point(:), jac(:, :)
        real(rk), allocatable, target :: hess(:, :, :), dm_p(:, :), dm_eta(:), dg_p(:, :, :, :)
        real(rk), allocatable, target :: dg_eta(:, :, :), dj_p(:, :), dj_eta(:, :, :), second(:)
        type(element_rule) :: rule
        real(rk) :: measure_q(1)
        integer :: n, d, p, failure

        call prepare_rule(xc, degree, nc, knot1, knot2, knot3, object_err, err, ie, ngauss, rule, "ansatz", ig)
        n = rule%nlocal
        d = rule%ncoord
        p = rule%ndim
        allocate(basis(n), gradient(n, d))
        if (present(curve_second)) allocate(second(n))
        if (present(xg)) allocate(point(d))
        if (present(dxg_dxt)) allocate(jac(d, p))
        if (present(d2tgc_dxg2)) allocate(hess(n, d, d))
        if (present(dmeasure_dxc)) allocate(dm_p(n, d))
        if (present(dmeasure_dlogwc)) allocate(dm_eta(n))
        if (present(dgradient_dxc)) allocate(dg_p(n, d, n, d))
        if (present(dgradient_dlogwc)) allocate(dg_eta(n, d, n))
        if (present(djacobian_dxc)) allocate(dj_p(n, p))
        if (present(djacobian_dlogwc)) allocate(dj_eta(d, p, n))
        measure = 0.0_rk
        if (rule%nq > 0) then
            call evaluate_rule(xc, wc, rational, degree, nc, knot1, knot2, knot3, rule, strict, basis, gradient, &
                measure_q, failure, point, jac, hess, dm_p, dm_eta, dg_p, dg_eta, dj_p, dj_eta, second)
            measure = measure_q(1)
            if (failure /= 0) call quadrature_failure(object_err, "ansatz", failure == 1, err)
        end if
        if (present(xg)) call move_alloc(point, xg)
        if (present(dxg_dxt)) call move_alloc(jac, dxg_dxt)
        if (present(d2tgc_dxg2)) call move_alloc(hess, d2tgc_dxg2)
        if (present(dmeasure_dxc)) call move_alloc(dm_p, dmeasure_dxc)
        if (present(dmeasure_dlogwc)) call move_alloc(dm_eta, dmeasure_dlogwc)
        if (present(dgradient_dxc)) call move_alloc(dg_p, dgradient_dxc)
        if (present(dgradient_dlogwc)) call move_alloc(dg_eta, dgradient_dlogwc)
        if (present(djacobian_dxc)) call move_alloc(dj_p, djacobian_dxc)
        if (present(djacobian_dlogwc)) call move_alloc(dj_eta, djacobian_dlogwc)
        if (present(curve_second)) call move_alloc(second, curve_second)
    end subroutine tensor_ansatz

    pure subroutine tensor_ansatz_element(xc, wc, rational, degree, nc, knot1, knot2, object_err, err, ie, basis, &
        gradient, measure, ngauss, strict, xg, dxg_dxt, d2tgc_dxg2, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, &
        dgradient_dlogwc, knot3, curve_second, djacobian_dxc, djacobian_dlogwc)
        real(rk), allocatable, intent(in) :: xc(:, :), knot1(:)
        real(rk), allocatable, intent(in) :: wc(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer, intent(in) :: degree(:), nc(:), ie
        logical, intent(in) :: rational
        integer, optional, intent(in) :: ngauss(:)
        logical, optional, intent(in) :: strict
        type(debug), intent(inout) :: object_err
        type(debug), optional, intent(out) :: err
        real(rk), allocatable, intent(inout) :: basis(:, :), gradient(:, :, :), measure(:)
        real(rk), allocatable, optional, intent(inout) :: xg(:, :), dxg_dxt(:, :, :), d2tgc_dxg2(:, :, :, :)
        real(rk), allocatable, optional, intent(inout) :: dmeasure_dxc(:, :, :), dmeasure_dlogwc(:, :)
        real(rk), allocatable, optional, intent(inout) :: dgradient_dxc(:, :, :, :, :), dgradient_dlogwc(:, :, :, :)
        real(rk), allocatable, optional, intent(inout) :: djacobian_dxc(:, :, :), djacobian_dlogwc(:, :, :, :)
        real(rk), allocatable, optional, intent(inout) :: curve_second(:, :)
        real(rk), allocatable, target :: point(:, :), jac(:, :, :), hess(:, :, :, :), dm_p(:, :, :)
        real(rk), allocatable, target :: dm_eta(:, :), dg_p(:, :, :, :, :), dg_eta(:, :, :, :), dj_p(:, :, :)
        real(rk), allocatable, target :: dj_eta(:, :, :, :), second(:, :)
        type(element_rule) :: rule
        integer :: n, d, p, q, failure

        call prepare_rule(xc, degree, nc, knot1, knot2, knot3, object_err, err, ie, ngauss, rule, "ansatz_element")
        n = rule%nlocal
        d = rule%ncoord
        p = rule%ndim
        q = rule%nq
        call resize_buffer(basis, [n, q])
        call resize_buffer(gradient, [n, d, q])
        call resize_buffer(measure, [q])
        if (present(curve_second)) call resize_buffer(curve_second, [n, q])
        if (present(xg)) call resize_buffer(xg, [d, q])
        if (present(dxg_dxt)) call resize_buffer(dxg_dxt, [d, p, q])
        if (present(d2tgc_dxg2)) call resize_buffer(d2tgc_dxg2, [n, d, d, q])
        if (present(dmeasure_dxc)) call resize_buffer(dmeasure_dxc, [n, d, q])
        if (present(dmeasure_dlogwc)) call resize_buffer(dmeasure_dlogwc, [n, q])
        if (present(dgradient_dxc)) call resize_buffer(dgradient_dxc, [n, d, n, d, q])
        if (present(dgradient_dlogwc)) call resize_buffer(dgradient_dlogwc, [n, d, n, q])
        if (present(djacobian_dxc)) call resize_buffer(djacobian_dxc, [n, p, q])
        if (present(djacobian_dlogwc)) call resize_buffer(djacobian_dlogwc, [d, p, n, q])
        if (q == 0) return
        if (present(xg)) call move_alloc(xg, point)
        if (present(dxg_dxt)) call move_alloc(dxg_dxt, jac)
        if (present(d2tgc_dxg2)) call move_alloc(d2tgc_dxg2, hess)
        if (present(dmeasure_dxc)) call move_alloc(dmeasure_dxc, dm_p)
        if (present(dmeasure_dlogwc)) call move_alloc(dmeasure_dlogwc, dm_eta)
        if (present(dgradient_dxc)) call move_alloc(dgradient_dxc, dg_p)
        if (present(dgradient_dlogwc)) call move_alloc(dgradient_dlogwc, dg_eta)
        if (present(djacobian_dxc)) call move_alloc(djacobian_dxc, dj_p)
        if (present(djacobian_dlogwc)) call move_alloc(djacobian_dlogwc, dj_eta)
        if (present(curve_second)) call move_alloc(curve_second, second)
        call evaluate_rule(xc, wc, rational, degree, nc, knot1, knot2, knot3, rule, strict, basis, gradient, measure, &
            failure, point, jac, hess, dm_p, dm_eta, dg_p, dg_eta, dj_p, dj_eta, second)
        if (present(xg)) call move_alloc(point, xg)
        if (present(dxg_dxt)) call move_alloc(jac, dxg_dxt)
        if (present(d2tgc_dxg2)) call move_alloc(hess, d2tgc_dxg2)
        if (present(dmeasure_dxc)) call move_alloc(dm_p, dmeasure_dxc)
        if (present(dmeasure_dlogwc)) call move_alloc(dm_eta, dmeasure_dlogwc)
        if (present(dgradient_dxc)) call move_alloc(dg_p, dgradient_dxc)
        if (present(dgradient_dlogwc)) call move_alloc(dg_eta, dgradient_dlogwc)
        if (present(djacobian_dxc)) call move_alloc(dj_p, djacobian_dxc)
        if (present(djacobian_dlogwc)) call move_alloc(dj_eta, djacobian_dlogwc)
        if (present(curve_second)) call move_alloc(second, curve_second)
        if (failure /= 0) call quadrature_failure(object_err, "ansatz_element", failure == 1, err)
    end subroutine tensor_ansatz_element

    !> Reuse the same local tensor-jet storage at every requested Gauss point.
    pure subroutine evaluate_rule(xc, wc, rational, degree, nc, knot1, knot2, knot3, rule, strict, basis, gradient, &
        measure, failure, xg, dxg_dxt, d2tgc_dxg2, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, &
        djacobian_dxc, djacobian_dlogwc, curve_second)
        real(rk), intent(in) :: xc(:, :)
        real(rk), allocatable, intent(in) :: wc(:)
        real(rk), contiguous, intent(in) :: knot1(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer, intent(in) :: degree(:), nc(:)
        logical, intent(in) :: rational
        type(element_rule), intent(in) :: rule
        logical, optional, intent(in) :: strict
        real(rk), intent(out) :: basis(rule%nlocal, rule%nq), gradient(rule%nlocal, rule%ncoord, rule%nq), &
            measure(rule%nq)
        integer, intent(out) :: failure
        real(rk), target, optional, intent(out) :: xg(rule%ncoord, rule%nq)
        real(rk), target, optional, intent(out) :: dxg_dxt(rule%ncoord, rule%ndim, rule%nq)
        real(rk), target, optional, intent(out) :: d2tgc_dxg2(rule%nlocal, rule%ncoord, rule%ncoord, rule%nq)
        real(rk), target, optional, intent(out) :: dmeasure_dxc(rule%nlocal, rule%ncoord, rule%nq)
        real(rk), target, optional, intent(out) :: dmeasure_dlogwc(rule%nlocal, rule%nq)
        real(rk), target, optional, intent(out) :: dgradient_dxc(rule%nlocal, rule%ncoord, rule%nlocal, rule%ncoord, &
            rule%nq)
        real(rk), target, optional, intent(out) :: dgradient_dlogwc(rule%nlocal, rule%ncoord, rule%nlocal, rule%nq)
        real(rk), target, optional, intent(out) :: djacobian_dxc(rule%nlocal, rule%ndim, rule%nq)
        real(rk), target, optional, intent(out) :: djacobian_dlogwc(rule%ncoord, rule%ndim, rule%nlocal, rule%nq)
        real(rk), target, optional, intent(out) :: curve_second(rule%nlocal, rule%nq)
        real(rk), pointer, contiguous :: param_gradient(:, :), dj_eta(:, :, :)
        real(rk), pointer, contiguous :: point(:), jac(:, :), hess(:, :, :), dm_p(:, :), dm_eta(:), dg_p(:, :, :, :), &
            dg_eta(:, :, :)
        real(rk), allocatable :: param_hessian(:, :, :)
        real(rk), allocatable, target :: work_gradient(:, :)
        real(rk) :: widths(rule%ndim)
        real(rk) :: ders1(0:2, 0:degree(1)), ders2(0:2, 0:merge(degree(min(2, size(nc))), 0, size(nc) >= 2))
        real(rk) :: ders3(0:2, 0:merge(degree(size(nc)), 0, size(nc) == 3))
        integer :: first(size(nc)), q, order
        logical :: strict_, valid

        failure = 0
        strict_ = .false.
        if (present(strict)) strict_ = strict
        widths = rule%bounds(2, :rule%ndim) - rule%bounds(1, :rule%ndim)
        order = merge(2, 1, present(d2tgc_dxg2) .or. present(curve_second))
        if (order == 2) allocate(param_hessian(rule%nlocal, rule%ndim, rule%ndim))
        nullify(point, jac, hess, dm_p, dm_eta, dg_p, dg_eta, dj_eta)
        if (.not. present(djacobian_dxc)) then
            allocate(work_gradient(rule%nlocal, rule%ndim))
            param_gradient => work_gradient
        end if
        do q = 1, size(measure)
            if (.not. in_open_span(rule, q, rule%ndim)) then
                failure = 1
                exit
            end if
            if (present(xg)) point => xg(:, q)
            if (present(dxg_dxt)) jac => dxg_dxt(:, :, q)
            if (present(curve_second)) hess(1:rule%nlocal, 1:1, 1:1) => curve_second(:, q)
            if (present(d2tgc_dxg2)) hess => d2tgc_dxg2(:, :, :, q)
            if (present(dmeasure_dxc)) dm_p => dmeasure_dxc(:, :, q)
            if (present(dmeasure_dlogwc)) dm_eta => dmeasure_dlogwc(:, q)
            if (present(dgradient_dxc)) dg_p => dgradient_dxc(:, :, :, :, q)
            if (present(dgradient_dlogwc)) dg_eta => dgradient_dlogwc(:, :, :, q)
            if (present(djacobian_dxc)) param_gradient => djacobian_dxc(:, :, q)
            if (present(djacobian_dlogwc)) dj_eta => djacobian_dlogwc(:, :, :, q)
            if (rational) then
                call tensor_basis_jet(rule%parameters(q, :), knot1, knot2, knot3, degree, nc, order, first = first, &
                    basis = basis(:, q), gradient = param_gradient, hessian = param_hessian, ders1 = ders1, &
                    ders2 = ders2, ders3 = ders3, wc = wc)
            else
                call tensor_basis_jet(rule%parameters(q, :), knot1, knot2, knot3, degree, nc, order, first = first, &
                    basis = basis(:, q), gradient = param_gradient, hessian = param_hessian, ders1 = ders1, &
                    ders2 = ders2, ders3 = ders3)
            end if
            if (rule%ndim == 1) then
                call curve_analysis_point(xc(first(1):first(1) + degree(1), :), basis(:, q), param_gradient, &
                    widths(1), rule%weights(q), strict_, gradient(:, :, q), measure(q), valid, point, jac, &
                    param_hessian, hess, dm_p, dm_eta, dg_p, dg_eta, dj_eta)
            else
                call map_analysis_point(xc, rule%nodes, basis(:, q), param_gradient, widths, rule%weights(q), strict_, &
                    gradient(:, :, q), measure(q), valid, point, jac, param_hessian, hess, dm_p, dm_eta, dg_p, dg_eta, &
                    dj_eta)
            end if
            if (.not. valid) then
                failure = 2
                exit
            end if
        end do
        if (failure == 0) return
        basis = 0.0_rk
        gradient = 0.0_rk
        measure = 0.0_rk
        if (present(xg)) xg = 0.0_rk
        if (present(dxg_dxt)) dxg_dxt = 0.0_rk
        if (present(d2tgc_dxg2)) d2tgc_dxg2 = 0.0_rk
        if (present(curve_second)) curve_second = 0.0_rk
        if (present(dmeasure_dxc)) dmeasure_dxc = 0.0_rk
        if (present(dmeasure_dlogwc)) dmeasure_dlogwc = 0.0_rk
        if (present(dgradient_dxc)) dgradient_dxc = 0.0_rk
        if (present(dgradient_dlogwc)) dgradient_dlogwc = 0.0_rk
        if (present(djacobian_dxc)) djacobian_dxc = 0.0_rk
        if (present(djacobian_dlogwc)) djacobian_dlogwc = 0.0_rk
    end subroutine evaluate_rule

    !> Sum nonnegative patch measures while preserving any nonfatal diagnostic.
    pure subroutine accumulate_measure(total, part, err)
        real(rk), intent(inout) :: total
        real(rk), intent(in) :: part
        type(debug), intent(inout) :: err

        if (err%has_error()) return
        if (part > huge(total) - total) then
            call err%set(code = 1302, category = "analysis", location = "measure_geometry", &
                message = "The combined measure exceeds the numeric range.", &
                suggestion = "Reduce the model scale or measure fewer members.", severity = debug_error)
            return
        end if
        total = total + part
    end subroutine accumulate_measure

    ! Degree + 1 integrates polynomial basis products but can visibly bias conics.
    ! Twelve points on a 120-degree quadratic arc give < 1e-12 relative length error.
    ! Only directions in which the rational denominator varies need this extra work.
    pure function measure_counts(degree, nc, weights) result(counts)
        integer, intent(in) :: degree(:), nc(:)
        real(rk), intent(in) :: weights(:)
        integer :: counts(size(nc)), d, stride, block, first, last

        counts = degree + 1
        stride = 1
        do d = 1, size(nc)
            block = stride * nc(d)
            do first = 1, size(weights), block
                last = first + block - 1
                if (any(abs(weights(first:last-stride) - weights(first+stride:last)) > 0.0_rk)) then
                    counts(d) = max(counts(d), 12)
                    exit
                end if
            end do
            stride = block
        end do
    end function measure_counts

    !> Integrate the metric density using the same native-knot Jacobian as ansatz.
    !! Keep valid quadrature contributions if another point in the element fails.
    pure subroutine tensor_measure(xc, degree, nc, knot1, knot2, wc, rational, measure, object_err, err, ngauss, &
        strict, knot3, reversed)
        real(rk), allocatable, intent(in) :: xc(:, :), knot1(:), knot2(:)
        real(rk), contiguous, optional, intent(in) :: knot3(:)
        real(rk), allocatable, intent(in) :: wc(:)
        type(debug) :: issue
        integer :: total_points
        integer, intent(in) :: degree(:), nc(:)
        logical, intent(in) :: rational
        type(debug), intent(inout) :: object_err
        type(debug), optional, intent(out) :: err
        integer, optional, intent(in) :: ngauss(:)
        logical, optional, intent(in) :: strict
        real(rk), intent(out) :: measure
        integer, allocatable :: plan(:, :)
        real(rk), allocatable :: points(:, :), weights(:)
        real(rk) :: subtotal, largest
        integer :: counts(size(nc)), ne(size(nc)), e, code, failure, ndim
        logical, optional, intent(out) :: reversed
        logical :: oriented, ready, inverted_element
        character(10) :: location

        if (present(reversed)) reversed = .false.
        measure = 0.0_rk
        if (present(err)) then
            call err%reset()
        else if (.not. object_err%ok) then
            return
        end if
        ndim = size(nc)
        location = merge("area  ", "volume", ndim == 2)
        ready = allocated(xc) .and. allocated(knot1) .and. allocated(knot2) .and. (ndim == 2 .or. present(knot3))
        if (ready) ready = valid_knot_vector(knot1, nc(1), degree(1)) .and. valid_knot_vector(knot2, nc(2), &
            degree(2)) .and. size(xc, 1) == product(nc) .and. size(xc, 2) > 0
        if (ready .and. present(knot3)) ready = valid_knot_vector(knot3, nc(3), degree(3))
        if (allocated(wc)) ready = ready .and. size(wc) == product(nc) .and. valid_weights(wc)
        counts = degree + 1
        if (present(ngauss)) then
            counts = ngauss
        else if (ready .and. rational .and. allocated(wc)) then
            counts = measure_counts(degree, nc, wc)
        end if
        if (.not. ready .or. (rational .and. .not. allocated(wc))) then
            call invalid_spline(issue, trim(location))
        else if (ndim == 3 .and. size(xc, 2) /= 3) then
            call invalid_embedding(issue, trim(location))
        else
            call check_quadrature(counts, trim(location), total_points, issue)
        end if
        if (.not. issue%ok) then
            call return_issue(object_err, issue, err)
            return
        end if

        plan = spline_span_plan(nc, degree, knot1, knot2, knot3)
        ne = count(plan > 0, dim = 1)
        call gauss_legendre(spread([0.0_rk, 1.0_rk], 2, size(nc)), counts - 1, points, weights)
        oriented = .false.
        if (present(strict)) oriented = strict
        largest = 0.0_rk
        failure = 0
        do e = 1, product(ne)
            call integrate_element(e, subtotal, code, inverted_element)
            if (present(reversed)) reversed = reversed .or. inverted_element
            measure = measure + subtotal
            largest = max(largest, subtotal)
            failure = max(failure, code)
        end do
        if (.not. ieee_is_finite(measure)) then
            measure = largest
            failure = 2
        end if
        if (failure /= 0) call quadrature_failure(object_err, trim(location), failure == 1, err)

    contains

        pure subroutine integrate_element(element, total, errcode, inverted_element)
            logical, intent(out) :: inverted_element
            integer, intent(in) :: element
            real(rk), intent(out) :: total
            integer, intent(out) :: errcode
            type(debug) :: status
            integer, allocatable :: ids(:)
            integer :: spans(size(nc)), first(size(nc)), index, d, q
            real(rk) :: bounds(2, size(nc)), widths(size(nc)), parameter(size(nc))
            real(rk) :: basis(product(degree + 1)), gradient(product(degree + 1), size(nc))
            real(rk) :: ders1(0:1, 0:degree(1)), ders2(0:1, 0:degree(2)), ders3(0:1, 0:merge(degree(size(nc)), 0, &
                size(nc) == 3))
            real(rk) :: jac(size(xc, 2), size(nc)), frame(size(xc, 2), size(nc)), density, contribution
            logical :: inverted, valid

            index = element - 1
            do d = 1, size(nc)
                spans(d) = plan(mod(index, ne(d)) + 1, d)
                index = index / ne(d)
            end do
            call spline_element(nc, degree, knot1, element, ids, bounds, status, knot2, knot3, spans)
            widths = bounds(2, :) - bounds(1, :)
            total = 0.0_rk
            errcode = 0
            inverted_element = .false.
            do q = 1, size(weights)
                parameter = bounds(1, :) + points(q, :) * widths
                if (.not. all(parameter > bounds(1, :) .and. parameter < bounds(2, :))) then
                    errcode = max(errcode, 1)
                    cycle
                end if
                if (rational) then
                    call tensor_basis_jet(parameter, knot1, knot2, knot3, degree, nc, 1, first = first, basis = basis, &
                        gradient = gradient, ders1 = ders1, ders2 = ders2, ders3 = ders3, wc = wc)
                else
                    call tensor_basis_jet(parameter, knot1, knot2, knot3, degree, nc, 1, first = first, basis = basis, &
                        gradient = gradient, ders1 = ders1, ders2 = ders2, ders3 = ders3)
                end if
                call geometry_jet(xc, gradient, jac, ids)
                call jacobian_frame(jac, frame, density, inverted, valid)
                inverted_element = inverted_element .or. inverted
                contribution = scaled_product([density, widths, weights(q)])
                if (.not. valid .or. (oriented .and. inverted) .or. .not. ieee_is_finite(contribution) .or. &
                    contribution <= 0.0_rk .or. total > huge(total) - contribution) then
                    errcode = 2
                    cycle
                end if
                total = total + contribution
            end do
        end subroutine integrate_element
    end subroutine tensor_measure

    !> Unnormalized curve tangent and weighted length, shared by integration and IGA.
    pure subroutine curve_frame(controls, gradient, width, weight, strict, tangent, speed, measure, valid, hessian, &
        curvature_vector)
        real(rk), intent(in) :: controls(:, :), width, weight
        real(rk), contiguous, intent(in) :: gradient(:, :)
        logical, intent(in) :: strict
        real(rk), target, intent(out) :: tangent(:)
        real(rk), intent(out) :: speed, measure
        logical, intent(out) :: valid
        real(rk), optional, intent(in) :: hessian(:, :, :)
        real(rk), optional, target, intent(out) :: curvature_vector(:)
        real(rk), pointer :: jacobian(:, :), curvature(:, :, :)
        real(rk) :: control_scale
        integer :: a

        jacobian(1:size(tangent), 1:1) => tangent
        nullify(curvature)
        if (present(curvature_vector)) curvature(1:size(tangent), 1:1, 1:1) => curvature_vector
        call geometry_jet(controls, gradient, jacobian, param_hessian = hessian, curvature = curvature)
        speed = scaled_norm(tangent)
        valid = all(ieee_is_finite(tangent)) .and. ieee_is_finite(speed)
        measure = scaled_product([speed, width, weight])
        valid = valid .and. ieee_is_finite(measure) .and. .not. (speed > 0.0_rk .and. measure <= 0.0_rk)
        if (strict .and. valid) then
            control_scale = 0.0_rk
            do a = 2, size(controls, 1)
                control_scale = max(control_scale, maxval(abs(controls(a, :) - controls(1, :))))
            end do
            valid = speed > 64.0_rk * epsilon(1.0_rk) * control_scale / abs(width) .and. &
                .not. (size(tangent) == 1 .and. tangent(1) < 0.0_rk)
        end if
    end subroutine curve_frame

    !> Tangential physical gradient and optional arc-length Hessian for a curve.
    pure subroutine curve_analysis_point(controls, basis, gradient, width, weight, strict, physical, measure, valid, &
        point, jacobian, hessian, second, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, &
        djacobian_dlogwc)
        real(rk), intent(in) :: controls(:, :), basis(:), width, weight
        real(rk), contiguous, intent(in) :: gradient(:, :)
        logical, intent(in) :: strict
        real(rk), intent(out) :: physical(:, :), measure
        logical, intent(out) :: valid
        real(rk), optional, intent(in) :: hessian(:, :, :)
        real(rk), optional, intent(out) :: point(:), jacobian(:, :), second(:, :, :), dmeasure_dxc(:, :), &
            dmeasure_dlogwc(:)
        real(rk), optional, intent(out) :: dgradient_dxc(:, :, :, :), dgradient_dlogwc(:, :, :), djacobian_dlogwc(:, &
            :, :)
        real(rk), target :: tangent(size(physical, 2), 1), curvature_vector(size(physical, 2))
        real(rk) :: speed, curvature
        integer :: d

        call curve_frame(controls, gradient, width, weight, strict, tangent(:, 1), speed, measure, valid, hessian, &
            curvature_vector)
        if (valid .and. present(djacobian_dlogwc)) then
            call jacobian_log_sensitivity(basis, gradient, tangent, controls, djacobian_dlogwc, valid)
        end if
        if (present(jacobian)) jacobian = tangent
        if (present(point)) then
            point = matmul(basis, controls)
            valid = valid .and. all(ieee_is_finite(point))
        end if
        physical = 0.0_rk
        if (present(second)) second = 0.0_rk
        if (valid .and. speed > 0.0_rk) then
            tangent = tangent / speed
            do d = 1, size(tangent, 1)
                physical(:, d) = (gradient(:, 1) * tangent(d, 1)) / speed
            end do
            if (present(second)) then
                curvature = dot_product(tangent(:, 1), curvature_vector) / speed
                second(:, 1, 1) = ((hessian(:, 1, 1) - gradient(:, 1) * curvature) / speed) / speed
            end if
        end if
        valid = valid .and. all(ieee_is_finite(physical))
        if (present(second)) valid = valid .and. all(ieee_is_finite(second))
        if (valid .and. (present(dmeasure_dxc) .or. present(dmeasure_dlogwc))) then
            valid = speed > 0.0_rk
            if (valid) call measure_sensitivity(measure, 1, basis, physical, controls, valid = valid, &
                dmeasure_dxc = dmeasure_dxc, dmeasure_dlogwc = dmeasure_dlogwc)
        end if
        if (valid .and. (present(dgradient_dxc) .or. present(dgradient_dlogwc))) then
            valid = speed > 0.0_rk
            if (valid) call gradient_sensitivity(basis, physical, tangent, controls, valid = valid, &
                dgradient_dxc = dgradient_dxc, dgradient_dlogwc = dgradient_dlogwc, param_gradient = gradient)
        end if
    end subroutine curve_analysis_point

    !> Generate a one-dimensional Gauss-Legendre rule on an interval.
    !!
    !! `degree+1` nodes integrate polynomials through degree `2*degree+1` in
    !! exact arithmetic. `degree>=0` and `size(interval)>=2` are unchecked shape
    !! preconditions. The first two interval entries must also be finite. When
    !! they are finite but not strictly increasing, allocated nodes and weights
    !! are filled with NaNs.
    pure subroutine gauss_legendre_1d(interval, degree, xksi, wksi)
        real(rk), intent(in), contiguous :: interval(:)
            !! Integration interval; the first two entries are used.
        integer, intent(in) :: degree
            !! Quadrature order minus one; must be nonnegative.
        real(rk), allocatable, intent(out) :: xksi(:), wksi(:)
            !! Allocated nodes and weights, each of length `degree+1`.

        allocate(xksi(degree + 1), wksi(degree + 1))

        call gauss_rule(xksi, wksi, interval)
    end subroutine gauss_legendre_1d

    !> Generate a tensor-product Gauss-Legendre rule on a rectangle.
    !!
    !! Direction 1 varies fastest. `Xksi` has shape
    !! `[(degree(1)+1)*(degree(2)+1),2]`; `Wksi` contains the corresponding
    !! products of one-dimensional weights. `degree` must contain at least two
    !! nonnegative entries, and both interval arrays must contain at least two
    !! finite entries with increasing first pair; these preconditions are not
    !! shape-validated by this wrapper.
    pure subroutine gauss_legendre_2d(interval1, interval2, degree, xksi, wksi)
        real(rk), intent(in), contiguous :: interval1(:)
            !! Strictly increasing direction-1 interval.
        real(rk), intent(in), contiguous :: interval2(:)
            !! Strictly increasing direction-2 interval.
        integer, intent(in), contiguous :: degree(:)
            !! Quadrature orders minus one `[q1-1,q2-1]`.
        real(rk), allocatable, intent(out) :: xksi(:, :), wksi(:)
            !! Flattened parameter pairs and tensor-product weights.
        call gauss_legendre_tensor(reshape([interval1(:2), interval2(:2)], [2, 2]), degree(:2), xksi, wksi)
    end subroutine gauss_legendre_2d

    !> Generate a tensor-product Gauss-Legendre rule on a cuboid.
    !!
    !! Direction 1 varies fastest, then direction 2. `Xksi` has three columns
    !! and one row per tensor-product point; `Wksi` uses the same ordering.
    !! `degree` must contain at least three nonnegative entries, and every
    !! interval must contain at least two finite entries with increasing first
    !! pair; these preconditions are not shape-validated by this wrapper.
    pure subroutine gauss_legendre_3d(interval1, interval2, interval3, degree, xksi, wksi)
        real(rk), intent(in), contiguous :: interval1(:)
            !! Strictly increasing direction-1 interval.
        real(rk), intent(in), contiguous :: interval2(:)
            !! Strictly increasing direction-2 interval.
        real(rk), intent(in), contiguous :: interval3(:)
            !! Strictly increasing direction-3 interval.
        integer, intent(in), contiguous :: degree(:)
            !! Quadrature orders minus one `[q1-1,q2-1,q3-1]`.
        real(rk), allocatable, intent(out) :: xksi(:, :), wksi(:)
            !! Flattened parameter triples and tensor-product weights.
        call gauss_legendre_tensor(reshape([interval1(:2), interval2(:2), interval3(:2)], [2, 3]), degree(:3), xksi, &
            wksi)
    end subroutine gauss_legendre_3d

    !> Tensor Gauss rule in direction-1-fastest order, or just its one-based point ig.
    !! Column d holds the interval for axis d. An invalid selection returns an empty rule.
    pure subroutine gauss_legendre_tensor(intervals, degree, xksi, wksi, ig)
        real(rk), contiguous, intent(in) :: intervals(:, :)
        integer, intent(in) :: degree(:)
        integer, optional, intent(in) :: ig
        real(rk), allocatable, intent(out) :: xksi(:, :), wksi(:)
        real(rk), allocatable :: nodes(:), weights(:)
        integer :: nq, stride, d, i, block, first, last

        nq = product(degree + 1)
        if (any(degree < 0) .or. size(intervals, 1) < 2 .or. size(intervals, 2) < size(degree)) nq = 0
        if (present(ig)) nq = merge(1, 0, ig >= 1 .and. ig <= nq)
        allocate(xksi(nq, size(degree)), wksi(nq))
        if (nq == 0) return
        wksi = 1.0_rk
        stride = 1
        do d = 1, size(degree)
            call gauss_legendre_1d(intervals(:, d), degree(d), nodes, weights)
            if (present(ig)) then
                i = 1 + mod((ig - 1) / stride, size(nodes))
                xksi(1, d) = nodes(i)
                wksi(1) = wksi(1) * weights(i)
            else
                do block = 0, nq - 1, stride * size(nodes)
                    do i = 1, size(nodes)
                        first = 1 + block + (i - 1) * stride
                        last = first + stride - 1
                        xksi(first:last, d) = nodes(i)
                        wksi(first:last) = wksi(first:last) * weights(i)
                    end do
                end do
            end if
            stride = stride * size(nodes)
        end do
    end subroutine gauss_legendre_tensor

    !> Compute an \(n\)-point Gauss-Legendre rule and map it to an interval.
    !!
    !! Roots of \(P_n\) are initialized by a cosine approximation and refined
    !! with Newton iteration; symmetry halves the number of roots evaluated.
    !! `x` and `w` must have the same positive length, and `interval` must have
    !! at least two finite entries; these are caller preconditions. A finite
    !! non-increasing interval fills both arrays with quiet NaNs. On compilers other than
    !! NVFORTRAN, failure of a root iteration after 100 updates also returns
    !! NaNs.
    pure subroutine gauss_rule(x, w, interval)
        real(rk), intent(out) :: x(:), w(:)
            !! Nodes and weights; their common length is the quadrature order.
        real(rk), intent(in), contiguous :: interval(:)
            !! Strictly increasing interval in entries 1 and 2.
        real(rk) :: xi, delta, p_next, dp_next, p_prev, p_curr, dp_prev, dp_curr, midpoint, half_length
        integer :: i, j, k, n

        real(rk), parameter :: tol = 4.0_rk * epsilon(1.0_rk)
        integer, parameter :: maxit = 100
        logical :: converged

        if (size(interval) < 2 .or. interval(1) >= interval(2)) then
            x = ieee_value(1.0_rk, ieee_quiet_nan)
            w = ieee_value(1.0_rk, ieee_quiet_nan)
            return
        end if
        n = size(x)
        ! Gauss-Legendre points are symmetric, only compute half
        do i = 1, (n + 1) / 2
            ! Initial guess (Chebyshev approximation)
            xi = -cos(pi * (i - 0.25_rk) / (n + 0.5_rk))
            ! Newton iteration
            j = 0
            converged = .false.
            do while (.not. converged .and. j < maxit)
                j = j + 1
                ! Compute Legendre polynomial and derivative via recurrence
                p_prev = 1.0_rk ! P_0(xi)
                p_curr = xi ! P_1(xi)
                dp_prev = 0.0_rk ! P_0d(xi)
                dp_curr = 1.0_rk ! P_1d(xi)
                do k = 2, n
                    p_next = ((2 * k - 1) * xi * p_curr - (k - 1) * p_prev) / k
                    dp_next = ((2 * k - 1) * (xi * dp_curr + p_curr) - (k - 1) * dp_prev) / k
                    p_prev = p_curr
                    p_curr = p_next
                    dp_prev = dp_curr
                    dp_curr = dp_next
                end do
                ! Newton correction
                delta = -p_curr / dp_curr
                xi = xi + delta
                ! Check for convergence
                converged = (abs(delta) <= tol * abs(xi))
            end do
            if (.not. converged) then
                x = ieee_value(1.0_rk, ieee_quiet_nan)
                w = ieee_value(1.0_rk, ieee_quiet_nan)
                return
            end if
            ! Store symmetric nodes and weights
            x(i) = xi
            x(n + 1 - i) = -xi
            w(i) = 2.0_rk / ((1.0_rk - xi**2) * dp_curr**2)
            w(n + 1 - i) = w(i)
        end do
        ! Transform from [-1,1] to [interval(1), interval(2)]
        midpoint = 0.5_rk * (interval(1) + interval(2))
        half_length = 0.5_rk * (interval(2) - interval(1))
        x = midpoint + half_length * x
        w = half_length * w
    end subroutine gauss_rule
end module forcad_core_integration
