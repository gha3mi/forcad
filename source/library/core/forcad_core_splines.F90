! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Evaluate B-spline and rational bases, derivatives and element support.
!!
!! This module implements numerical operations used by the single- and
!! multipatch APIs. Real arguments use `rk`, and tensor-product indices are
!! flattened with direction 1 varying fastest. Mathematical subscripts in this
!! module are zero-based unless stated otherwise; Fortran array indices and
!! returned connectivity are one-based. A documented mathematical precondition
!! is not necessarily checked at run time: each procedure states whether an
!! invalid input is represented by a sentinel result or must be excluded by the
!! caller.
!!
!! **B-spline convention**
!!
!! Let \(n=n_c-1\). For degree \(p\), control count \(n_c\), and knot vector
!! \(U=\{u_0,\ldots,u_m\}\), a spline space requires
!! \(m=n+p+1\), equivalently \(m+1=n_c+p+1\). The active interval is
!! \([u_p,u_{n+1}]=[u_p,u_{n_c}]\). In Fortran indexing these bounds are
!! `knot(degree+1)` and `knot(nc+1)`. Basis values use the
!! Cox-de Boor recurrence and are right-continuous on interior spans; the final
!! active endpoint is included explicitly. Rational tensor bases are
!!
!! \[
!! N_{i,0}(u)=
!! \begin{cases}
!! 1,&u_i\le u<u_{i+1},\\
!! 0,&\text{otherwise},
!! \end{cases}
!! \qquad
!! N_{i,p}(u)=
!! \frac{u-u_i}{u_{i+p}-u_i}N_{i,p-1}(u)
!! +\frac{u_{i+p+1}-u}{u_{i+p+1}-u_{i+1}}N_{i+1,p-1}(u),
!! \]
!!
!! where a term with zero denominator is defined as zero. For a flattened
!! tensor index \(A\), rational normalization is
!!
!! \[
!! R_A(\boldsymbol\xi)=
!! \frac{N_A(\boldsymbol\xi)w_A}
!!      {\sum_B N_B(\boldsymbol\xi)w_B}.
!! \]
!!
!! For a derivative multi-index \(\boldsymbol\alpha\), the implementation uses
!! the quotient recurrence
!!
!! \[
!! D^{\boldsymbol\alpha}R_A
!! =\frac{1}{W}\left[
!! D^{\boldsymbol\alpha}(N_Aw_A)
!! -\sum_{\mathbf0<\boldsymbol\beta\le\boldsymbol\alpha}
!! {\boldsymbol\alpha\choose\boldsymbol\beta}
!! D^{\boldsymbol\beta}W\,
!! D^{\boldsymbol\alpha-\boldsymbol\beta}R_A
!! \right],
!! \qquad W=\sum_BN_Bw_B .
!! \]
!!
!! A polynomial B-spline derivative is zero when its order exceeds the degree
!! in that direction. Rational derivatives need not be zero above that degree:
!! the quotient recurrence combines denominator derivatives with lower-order
!! rational derivatives. Local-support variants return the first active
!! one-based control index together with only \(p+1\) values; use these variants
!! in assembly and evaluation hot paths.
!! Knot insertion and degree elevation produce a scalar operator
!! \(\mathbf S\) satisfying
!! \(\mathbf H_{\mathrm{new}}=\mathbf S\mathbf H_{\mathrm{old}}\) for
!! homogeneous controls \(\mathbf H=(w\mathbf P,w)\). Tensor-product callers
!! apply this one-dimensional operator by directional sweeps.
!! Rational sums first replace every active weight by
!! \(\widehat w_i=\operatorname{scale}(w_i,-e)\), where
!! \(e=\max_i\operatorname{exponent}(w_i)\). This exact radix-power change of
!! projective gauge leaves every rational quotient unchanged while preventing a
!! common very small or very large weight scale from exhausting the floating-
!! point exponent range.
!!
!! **Failure conventions**
!!
!! These kernels do not own a diagnostic object. Where documented, a rejected
!! shape or numerical breakdown returns an empty array, zero-sized map, NaN, or
!! false success flag. Other low-level routines deliberately assume valid
!! dimensions and metadata; violating such a precondition can cause a bounds or
!! shape error. Higher-level NURBS methods validate their public inputs and
!! translate kernel failures into their structured `err` state where supported.
!!
!! **Primary references**
!!
!! - M. G. Cox, "The Numerical Evaluation of B-Splines," *IMA Journal of
!!   Applied Mathematics* 10 (1972), 134-149.
!!   [doi:10.1093/imamat/10.2.134](https://doi.org/10.1093/imamat/10.2.134).
!! - C. de Boor, "On Calculating with B-Splines," *Journal of Approximation
!!   Theory* 6 (1972), 50-62.
!!   [doi:10.1016/0021-9045(72)90080-9](https://doi.org/10.1016/0021-9045(72)90080-9).
!! - W. Boehm, "Inserting New Knots into B-Spline Curves," *Computer-Aided
!!   Design* 12 (1980), 199-201.
!!   [doi:10.1016/0010-4485(80)90154-2](https://doi.org/10.1016/0010-4485(80)90154-2).
!! - H. Prautzsch, "Degree Elevation of B-Spline Curves," *Computer Aided
!!   Geometric Design* 1 (1984), 193-198.
!!   [doi:10.1016/0167-8396(84)90031-1](https://doi.org/10.1016/0167-8396(84)90031-1).
!! - W. Tiller, "Knot-Removal Algorithms for NURBS Curves and Surfaces,"
!!   *Computer-Aided Design* 24 (1992), 445-453.
!!   [doi:10.1016/0010-4485(92)90012-Y](https://doi.org/10.1016/0010-4485(92)90012-Y).
!! - L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., Springer, 1997.
!!   [doi:10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).
!! - IEEE, *IEEE Standard for Floating-Point Arithmetic*, IEEE Std 754-2019,
!!   2019. [IEEE 754-2019](https://standards.ieee.org/ieee/754/6210/).
!! - T. J. R. Hughes, J. A. Cottrell, and Y. Bazilevs, "Isogeometric
!!   Analysis: CAD, Finite Elements, NURBS, Exact Geometry and Mesh
!!   Refinement," *CMAME* 194 (2005), 4135-4195.
!!   [doi:10.1016/j.cma.2004.10.008](https://doi.org/10.1016/j.cma.2004.10.008).
module forcad_core_splines

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value

    use fordebug, only: debug, debug_error

    use forcad_core_algebra, only: eye, kron, repelem, scaled_difference, scaled_product
    use forcad_core_controls, only: nonuniform_weights, project_control_layers, valid_weights
    use forcad_core_diagnostics, only: invalid_element
    use forcad_core_grid, only: connectivity_product
    use forcad_core_kinds, only: rk
    use forcad_core_knots, only: active_span, active_span_at, active_span_count, affine_knot_residual, find_span, &
        reparameterize_knots

    implicit none(type, external)
    private

    public :: bezier_axis
    public :: basis_bernstein, basis_bspline, basis_through_second, basis_first_and_second, basis_second, &
        active_basis_table, basis_bspline_der, basis_first_with_values, basis_bspline_der_all_active, basis_first, &
        basis_bspline_der_order, basis_bspline_der_order_active, bernstein_pair, bernstein_span, bezier_element_data, &
        eval_bernstein_endpoint, eval_bernstein_pair, geometry_derivative, interval_ratio, normalize_rational_basis, &
        oriented_strides, prepare_bernstein_pair, reorient_patch, spline_connectivity, spline_element, &
        spline_span_plan, tensor_basis_derivative_at, tensor_basis_derivative_local, tensor_basis_derivatives2_local, &
        tensor_basis_jet

    type :: bernstein_coefficients
        real(rk), allocatable :: value(:, :)
    end type bernstein_coefficients

    !> One active B-spline span expressed in its own Bernstein coordinate.
    type :: bernstein_span
        integer :: first
        real(rk) :: domain(2), bounds_knot(2)
        real(rk), private :: domain_width, span_width, correction(2)
        integer, private :: domain_power, span_power
        type(bernstein_coefficients), private, allocatable :: derivative(:)
    end type bernstein_span

    !> Normalize polynomial values and optional gradients over a supplied weight list.
    !! Used for element-local weights by the existing low-level basis interfaces.
    interface normalize_rational_basis
        module procedure normalize_rational_basis_tensor, normalize_rational_basis_curve
    end interface normalize_rational_basis

    !> Evaluate first derivatives or a requested low-order local derivative table.
    !!
    !! The local overload also returns the first active control index and avoids
    !! allocating a dense `nc`-entry basis vector.
    interface basis_bspline_der
        module procedure active_basis_table
        module procedure basis_first_with_values
        module procedure basis_first
    end interface basis_bspline_der

contains

    !> Local support in literal full knots, including repeated active endpoints.
    !! Valid knots/counts/degrees and optional planned spans are caller preconditions; no source net is copied.
    pure subroutine spline_element(nc, degree, knot1, ie, ids, bounds, err, knot2, knot3, spans, operation)
        character(*), optional, intent(in) :: operation
        integer, intent(in) :: nc(:), degree(:), ie
        real(rk), contiguous, intent(in) :: knot1(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer, optional, intent(in) :: spans(:)
        integer, allocatable, intent(out) :: ids(:)
        real(rk), intent(out) :: bounds(2, size(nc))
        type(debug), intent(inout) :: err
        integer :: ne(size(nc)), first(size(nc)), selected(size(nc)), d, e

        bounds = 0.0_rk
        if (.not. err%ok) then
            allocate(ids(0))
            return
        end if
        ne = 1
        selected = 0
        if (present(spans)) then
            selected = spans
        else
            ne(1) = active_span_count(knot1, nc(1), degree(1))
            if (present(knot2)) ne(2) = active_span_count(knot2, nc(2), degree(2))
            if (present(knot3)) ne(3) = active_span_count(knot3, nc(3), degree(3))
        end if
        if (.not. present(spans) .and. (ie < 1 .or. ie > product(ne) .or. any(ne < 1))) then
            allocate(ids(0))
            if (present(operation)) then
                call invalid_element(err, operation)
            else
                call invalid_element(err, "bezier")
            end if
            return
        end if
        e = ie - 1
        do d = 1, size(nc)
            select case (d)
            case (1)
                call element_axis(knot1, nc(d), degree(d), mod(e, ne(d)) + 1, first(d), bounds(:, d), selected(d))
            case (2)
                call element_axis(knot2, nc(d), degree(d), mod(e, ne(d)) + 1, first(d), bounds(:, d), selected(d))
            case default
                call element_axis(knot3, nc(d), degree(d), mod(e, ne(d)) + 1, first(d), bounds(:, d), selected(d))
            end select
            e = e / ne(d)
        end do
        ids = tensor_control_ids(nc, degree + 1, first)
    end subroutine spline_element

    pure subroutine element_axis(knot, nc, p, element, first, bounds, stored_span)
        real(rk), contiguous, intent(in) :: knot(:)
        integer, intent(in) :: nc, p, element, stored_span
        integer, intent(out) :: first
        real(rk), intent(out) :: bounds(2)
        integer :: span

        span = stored_span
        if (span == 0) span = active_span(knot, nc, p, element)
        first = span - p
        bounds = knot(span:span + 1)
    end subroutine element_axis

    !> Flatten a rectangular tensor support with direction one varying fastest.
    pure function tensor_control_ids(nc, counts, first) result(ids)
        integer, intent(in) :: nc(:), counts(:), first(:)
        integer, allocatable :: ids(:)
        integer :: i, d, local, stride

        allocate(ids(product(counts)), source = 1)
        do i = 1, size(ids)
            local = i - 1
            stride = 1
            do d = 1, size(nc)
                ids(i) = ids(i) + (first(d) - 1 + mod(local, counts(d))) * stride
                local = local / counts(d)
                stride = stride * nc(d)
            end do
        end do
    end function tensor_control_ids

    !> Plan active full-knot spans once for whole-patch decomposition.
    pure function spline_span_plan(nc, degree, knot1, knot2, knot3) result(plan)
        integer, intent(in) :: nc(:), degree(:)
        real(rk), contiguous, intent(in) :: knot1(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer, allocatable :: plan(:, :)
        integer :: ne(size(nc))

        ne(1) = active_span_count(knot1, nc(1), degree(1))
        if (present(knot2)) ne(2) = active_span_count(knot2, nc(2), degree(2))
        if (present(knot3)) ne(3) = active_span_count(knot3, nc(3), degree(3))
        allocate(plan(maxval(ne), size(nc)), source = 0)
        plan(:ne(1), 1) = positive_spans(knot1, nc(1), degree(1))
        if (present(knot2)) plan(:ne(2), 2) = positive_spans(knot2, nc(2), degree(2))
        if (present(knot3)) plan(:ne(3), 3) = positive_spans(knot3, nc(3), degree(3))
    end function spline_span_plan

    pure function positive_spans(knot, nc, p) result(spans)
        real(rk), intent(in) :: knot(:)
        integer, intent(in) :: nc, p
        integer, allocatable :: spans(:)
        integer :: i

        spans = pack([(i, i = p + 1, nc)], knot(p + 2:nc + 1) > knot(p + 1:nc))
    end function positive_spans

    !> Full-knot connectivity; exterior and active endpoint multiplicities stay literal.
    pure function spline_connectivity(nc, degree, knot1, knot2, knot3) result(elem)
        integer, intent(in) :: nc(:), degree(:)
        real(rk), contiguous, intent(in) :: knot1(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer, allocatable :: elem(:, :)

        elem = span_connectivity(knot1, nc(1), degree(1))
        if (present(knot2)) elem = connectivity_product(elem, span_connectivity(knot2, nc(2), degree(2)), nc(1))
        if (present(knot3)) elem = connectivity_product(elem, span_connectivity(knot3, nc(3), degree(3)), nc(1) * nc(2))
    end function spline_connectivity

    pure function span_connectivity(knot, nc, p) result(elem)
        real(rk), contiguous, intent(in) :: knot(:)
        integer, intent(in) :: nc, p
        integer, allocatable :: elem(:, :)
        integer :: s, row, j

        allocate(elem(active_span_count(knot, nc, p), p + 1))
        row = 0
        do s = p + 1, nc
            if (knot(s + 1) <= knot(s)) cycle
            row = row + 1
            elem(row, :) = [(s - p + j, j = 0, p)]
        end do
    end function span_connectivity

    !> Exact local Bernstein extraction by insertion of the two element endpoints.
    !! C is weight-independent: N=C*B, H_bezier=transpose(C)*H_active.
    !! Geometry uses successive positive directional contractions; the tensor
    !! matrix is allocated only when requested. Parameter bounds remain literal.
    pure subroutine bezier_element_data(knot1, nc, degree, ie, xc, wc, make_piece, xout, wout, ids, bounds, err, c, &
        knot2, knot3, rational, spans)
        real(rk), contiguous, intent(in) :: knot1(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer, intent(in) :: nc(:), degree(:), ie
        integer, optional, intent(in) :: spans(:)
        real(rk), intent(in) :: xc(:, :)
        real(rk), allocatable, intent(in) :: wc(:)
        logical, intent(in) :: make_piece
        logical, optional, intent(in) :: rational
        real(rk), allocatable, intent(out) :: xout(:, :), wout(:)
        integer, allocatable, intent(out) :: ids(:)
        real(rk), intent(out) :: bounds(2, size(nc))
        type(debug), intent(inout) :: err
        real(rk), allocatable, optional, intent(out) :: c(:, :)
        real(rk), allocatable :: a(:, :), controls(:, :), weights(:), tensor(:, :)
        integer :: d, p, span, offset, first, counts(size(nc))
        logical :: weighted

        if (present(c)) allocate(c(0, 0))
        call spline_element(nc, degree, knot1, ie, ids, bounds, err, knot2, knot3, spans)
        if (.not. err%ok) return
        if (.not. make_piece .and. .not. present(c)) return
        weighted = .false.
        if (present(rational)) then
            weighted = rational
        else if (allocated(wc)) then
            weighted = nonuniform_weights(wc)
        end if
        if (make_piece) then
            xout = xc(ids, :)
            if (weighted) wout = wc(ids)
        end if
        counts = degree + 1
        if (present(c)) c = reshape([1.0_rk], [1, 1])
        do d = 1, size(nc)
            p = degree(d)
            offset = product(nc(:d - 1))
            first = mod((ids(1) - 1) / offset, nc(d)) + 1
            span = first + p
            select case (d)
            case (1)
                call bezier_axis(knot1, p, span, a, err)
            case (2)
                call bezier_axis(knot2, p, span, a, err)
            case default
                call bezier_axis(knot3, p, span, a, err)
            end select
            if (.not. err%ok) exit
            if (present(c)) then
                tensor = kron(transpose(a), c)
                call move_alloc(tensor, c)
            end if
            if (make_piece) then
                call project_control_layers(xout, wout, counts, d, 1, a, weighted, controls, weights, err)
                if (.not. err%ok) exit
                call move_alloc(controls, xout)
                if (allocated(wout)) deallocate(wout)
                if (allocated(weights)) call move_alloc(weights, wout)
            end if
        end do
        if (.not. err%ok) then
            if (present(c)) then
                deallocate(c)
                allocate(c(0, 0))
            end if
        end if
    end subroutine bezier_element_data

    !> Compute (b-a)/(hi-lo) without overflowing a difference or its reciprocal.
    pure elemental real(rk) function interval_ratio(a, b, lo, hi) result(value)
        real(rk), intent(in) :: a, b, lo, hi
        real(rk) :: part, whole
        integer :: ep, ew

        call scaled_difference(a, b, part, ep)
        call scaled_difference(lo, hi, whole, ew)
        value = scale(fraction(part) / fraction(whole), ep + exponent(part) - ew - exponent(whole))
    end function interval_ratio

    !> Blossom the active basis at p-k left and k right knots to obtain Bernstein row k.
    pure subroutine bezier_axis(knot, p, span, a, err)
        real(rk), contiguous, intent(in) :: knot(:)
        integer, intent(in) :: p, span
        real(rk), allocatable, intent(out) :: a(:, :)
        type(debug), intent(inout) :: err
        real(rk) :: lo, hi, alpha(2), beta(2), mass
        integer :: r, j, k, endpoint
        if (all(knot(span - p + 1:span) == knot(span)) .and. all(knot(span + 1:span + p) == knot(span + 1))) then
            a = eye(p + 1)
            return
        end if
        allocate(a(p + 1, p + 1), source = 0.0_rk)
        a(:, p + 1) = 1.0_rk
        do r = p, 1, -1
            do j = r, p
                lo = knot(span - p + j)
                hi = knot(span + j - r + 1)
                alpha = interval_ratio(lo, knot(span:span + 1), lo, hi)
                beta = interval_ratio(knot(span:span + 1), hi, lo, hi)
                do k = 0, p
                    endpoint = merge(2, 1, r > p - k)
                    mass = a(k + 1, j + 1)
                    a(k + 1, j) = a(k + 1, j) + beta(endpoint) * mass
                    a(k + 1, j + 1) = alpha(endpoint) * mass
                end do
            end do
        end do
        if (any(maxval(a, dim = 1) == 0.0_rk)) call err%set(code = 1162, category = "parameterization", &
            location = "bezier", message = "The Bernstein extraction coefficients are not representable.", &
            suggestion = "Rescale the knot parameter domain before extraction.", severity = debug_error)
    end subroutine bezier_axis

    pure subroutine prepare_bernstein_span(knot, p, span, axis, resolved, order)
        real(rk), contiguous, intent(in) :: knot(:)
        integer, intent(in) :: p, span, order
        type(bernstein_span), intent(out) :: axis
        logical, intent(out) :: resolved
        real(rk) :: lo, hi, denom, factor, x
        real(rk), allocatable :: base(:, :), c(:, :)
        integer :: k, d, j, i, id, power, shift
        type(debug) :: status

        lo = knot(p + 1)
        hi = knot(size(knot) - p)
        axis%first = span - p
        axis%domain = [lo, hi]
        axis%bounds_knot = knot(span:span + 1)
        call scaled_difference(lo, hi, axis%domain_width, axis%domain_power)
        call scaled_difference(knot(span), knot(span + 1), axis%span_width, axis%span_power)
        allocate(axis%derivative(0:min(order, p)))
        resolved = .false.
        do k = 0, min(order, p)
            ! The kth derivative is a degree p-k polynomial on the same span.
            call bezier_axis(knot, p - k, span, base, status)
            if (.not. status%ok) return
            if (k == 0) then
                call move_alloc(base, axis%derivative(0)%value)
                cycle
            end if
            allocate(c(p - k + 1, 0:p), source = 0.0_rk)
            c(:, k:p) = base
            ! Differentiate the spline basis via its lower-degree basis, avoiding
            ! cancellation between nearly equal extracted control values on tiny spans.
            do d = p - k + 1, p
                do j = p - d + 1, p
                    id = span - p + j
                    call scaled_difference(knot(id), knot(id + d), denom, power)
                    factor = d * fraction(axis%domain_width) / fraction(denom)
                    shift = axis%domain_power + exponent(axis%domain_width) - power - exponent(denom)
                    do i = 1, p - k + 1
                        if (c(i, j) == 0.0_rk) cycle
                        x = fraction(c(i, j)) * factor
                        power = shift + exponent(c(i, j)) + exponent(x)
                        if (power > maxexponent(x)) return
                        x = scale(fraction(x), power)
                        c(i, j - 1) = c(i, j - 1) - x
                        c(i, j) = x
                    end do
                end do
            end do
            if (.not. all(ieee_is_finite(c))) return
            call move_alloc(c, axis%derivative(k)%value)
        end do
        resolved = .true.
    end subroutine prepare_bernstein_span

    !> Cache extraction and the affine displacement of the paired ends in B's span units.
    pure subroutine prepare_bernstein_pair(ka, kb, p, span, reverse, a, b, resolved, order)
        real(rk), contiguous, intent(in) :: ka(:), kb(:)
        integer, intent(in) :: p, span
        logical, intent(in) :: reverse
        type(bernstein_span), intent(out) :: a, b
        logical, intent(out) :: resolved
        integer, optional, intent(in) :: order
        integer :: s, j, k, n, power, highest
        real(rk) :: start(2), finish(2), d

        n = size(kb)
        s = merge(n - span, span, reverse)
        highest = p
        if (present(order)) highest = order
        call prepare_bernstein_span(ka, p, span, a, resolved, 0)
        if (.not. resolved) return
        call prepare_bernstein_span(kb, p, s, b, resolved, highest)
        if (.not. resolved) return
        start = [ka(p + 1), kb(merge(n - p, p + 1, reverse))]
        finish = [ka(n - p), kb(merge(p + 1, n - p, reverse))]
        do k = 0, 1
            j = s + merge(1 - k, k, reverse)
            call affine_knot_residual(start, finish, [ka(span + k), kb(j)], d, power, signed_result = .true.)
            b%correction(k + 1) = scale(-d / (fraction(a%domain_width) * fraction(b%span_width)), &
                power - a%domain_power - exponent(a%domain_width) - b%span_power - exponent(b%span_width))
        end do
    end subroutine prepare_bernstein_pair

    !> Evaluate each extracted derivative with its Bernstein basis on [0,1].
    pure subroutine eval_bernstein_span(axis, xi, ders, resolved)
        type(bernstein_span), intent(in) :: axis
        real(rk), intent(in) :: xi
        real(rk), intent(out) :: ders(0:, 0:)
        logical, intent(out) :: resolved
        integer :: p, n, d, k
        real(rk) :: b(0:ubound(ders, 1))

        p = ubound(ders, 1)
        n = min(p, ubound(ders, 2))
        resolved = n <= ubound(axis%derivative, 1)
        if (.not. resolved) return
        ders = 0.0_rk
        b = 0.0_rk
        b(0) = 1.0_rk
        do d = 0, p
            k = p - d
            if (k <= n) ders(:, k) = matmul(b(:d), axis%derivative(k)%value)
            if (d == p) exit
            b(1:d + 1) = (1.0_rk - xi) * b(1:d + 1) + xi * b(:d)
            b(0) = (1.0_rk - xi) * b(0)
        end do
        resolved = all(ieee_is_finite(ders))
    end subroutine eval_bernstein_span

    !> Single paired trace query. Assembly retains the prepared spans across quadrature points.
    pure subroutine bernstein_pair(knots_a, knots_b, degree, span, reverse, xi, values_a, values_b, ok)
        real(rk), contiguous, intent(in) :: knots_a(:), knots_b(:)
        integer, intent(in) :: degree, span
        logical, intent(in) :: reverse
        real(rk), intent(in) :: xi
        real(rk), intent(out) :: values_a(:, :), values_b(:, :)
        logical, intent(out) :: ok
        type(bernstein_span) :: a, b

        ok = .false.
        if (degree < 0 .or. degree >= min(size(knots_a), size(knots_b))) return
        if (span <= degree .or. span >= size(knots_a) - degree) return
        if (size(values_a, 1) /= degree + 1 .or. size(values_b, 1) /= degree + 1) return
        if (min(size(values_a, 2), size(values_b, 2)) < 1) return
        call prepare_bernstein_pair(knots_a, knots_b, degree, span, reverse, a, b, ok, order = max(size(values_a, 2), &
            size(values_b, 2)) - 1)
        if (ok) call eval_bernstein_pair(a, b, reverse, xi, values_a, values_b, ok)
    end subroutine bernstein_pair

    pure subroutine eval_bernstein_pair(a, b, reverse, xi, da, db, resolved)
        type(bernstein_span), intent(in) :: a, b
        logical, intent(in) :: reverse
        real(rk), intent(in) :: xi
        real(rk), intent(out) :: da(:, :), db(:, :)
        logical, intent(out) :: resolved
        real(rk) :: xb

        xb = merge(1.0_rk - xi, xi, reverse) + (1.0_rk - xi) * b%correction(1) + xi * b%correction(2)
        resolved = xb > 0.0_rk .and. xb < 1.0_rk
        if (.not. resolved) return
        call eval_bernstein_span(a, xi, da, resolved)
        if (resolved) call eval_bernstein_span(b, xb, db, resolved)
    end subroutine eval_bernstein_pair

    pure subroutine eval_bernstein_endpoint(knot, p, side, first, ders, resolved)
        real(rk), contiguous, intent(in) :: knot(:)
        integer, intent(in) :: p, side
        integer, intent(out) :: first
        real(rk), intent(out) :: ders(:, :)
        logical, intent(out) :: resolved
        type(bernstein_span) :: axis
        integer :: n, span
        logical :: at_min

        n = size(knot) - p - 1
        at_min = mod(side, 2) == 1
        span = 1 + find_span(n - 1, p, knot(merge(p + 1, n + 1, at_min)), knot)
        call prepare_bernstein_span(knot, p, span, axis, resolved, size(ders, 2) - 1)
        first = axis%first
        if (resolved) call eval_bernstein_span(axis, merge(0.0_rk, 1.0_rk, at_min), ders, resolved)
    end subroutine eval_bernstein_endpoint

    !> Source row for zero-based local indices t is origin + dot_product(stride,t).
    !! Each signed entry selects a distinct stored axis; omitted axes start at their first layer.
    pure subroutine oriented_strides(nc, axes, origin, stride)
        integer, intent(in) :: nc(:), axes(:)
        integer, intent(out) :: origin, stride(:)
        integer :: d, axis

        origin = 1
        do d = 1, size(axes)
            axis = abs(axes(d))
            stride(d) = product(nc(:axis - 1))
            if (axes(d) > 0) cycle
            origin = origin + (nc(axis) - 1) * stride(d)
            stride(d) = -stride(d)
        end do
    end subroutine oriented_strides

    !> Copy a tensor patch into signed axis order, including every exterior knot and stored weight.
    !! Source geometry and directional knot inputs/outputs must match the rank (1, 2 or 3).
    pure subroutine reorient_patch(nc, degree, axes, knot1, xc, wc, k1out, xout, wout, err, knot2, k2out, knot3, k3out)
        integer, intent(in) :: nc(:), degree(:), axes(:)
        real(rk), intent(in) :: knot1(:), xc(:, :)
        real(rk), allocatable, intent(in) :: wc(:)
        real(rk), optional, intent(in) :: knot2(:), knot3(:)
        real(rk), allocatable, intent(out) :: k1out(:), xout(:, :), wout(:)
        real(rk), allocatable, optional, intent(out) :: k2out(:), k3out(:)
        type(debug), intent(inout) :: err
        type :: knot_vector
            real(rk), allocatable :: values(:)
        end type knot_vector

        type(knot_vector) :: knots(size(nc))
        integer :: d, extent(3), stride(3), origin, j, k, first, last, row

        if (.not. err%ok) return
        ! Count signed matches directly so the most negative integer is safe to reject.
        if (size(axes) /= size(nc) .or. any([(count(axes == d .or. axes == -d) /= 1, d = 1, size(nc))])) then
            call err%set(code = 1147, severity = debug_error, category = "parameterization", &
                location = "reparameterize", message = "Axes must be a signed permutation of the patch directions.", &
                suggestion = "Use each direction exactly once.")
            return
        end if
        call orient_knots(1, knot1, knots(1)%values, err)
        if (present(knot2)) call orient_knots(2, knot2, knots(2)%values, err)
        if (present(knot3)) call orient_knots(3, knot3, knots(3)%values, err)
        if (.not. err%ok) return
        call move_alloc(knots(abs(axes(1)))%values, k1out)
        if (present(k2out)) call move_alloc(knots(abs(axes(2)))%values, k2out)
        if (present(k3out)) call move_alloc(knots(abs(axes(3)))%values, k3out)

        extent = 1
        stride = 0
        extent(:size(nc)) = nc(abs(axes))
        call oriented_strides(nc, axes, origin, stride(:size(nc)))
        allocate(xout(size(xc, 1), size(xc, 2)))
        if (allocated(wc)) allocate(wout(size(wc)))
        do k = 0, extent(3) - 1
            do j = 0, extent(2) - 1
                first = origin + j * stride(2) + k * stride(3)
                last = first + (extent(1) - 1) * stride(1)
                row = extent(1) * (j + extent(2) * k)
                xout(row + 1:row + extent(1), :) = xc(first:last:stride(1), :)
                if (allocated(wc)) wout(row + 1:row + extent(1)) = wc(first:last:stride(1))
            end do
        end do

    contains

        pure subroutine orient_knots(axis, knot, out, status)
            integer, intent(in) :: axis
            real(rk), intent(in) :: knot(:)
            real(rk), allocatable, intent(out) :: out(:)
            type(debug), intent(inout) :: status
            if (.not. status%ok) return
            if (any(axes == -axis)) then
                call reparameterize_knots(knot, nc(axis), degree(axis), knot(nc(axis) + 1), knot(degree(axis) + 1), &
                    out, status)
            else
                out = knot
            end if
        end subroutine orient_knots
    end subroutine reorient_patch

    !> Apply R=Q/W and R_,a=(Q_,a-R*W_,a)/W with exact radix-power scaling.
    !! Values scale the weighted contributions, so inactive large weights cannot
    !! erase endpoint interpolation. Derivatives retain their common weight gauge.
    !! Values and gradient rows must match the finite positive weight list.
    !! A zero denominator or invalid shape/weights produces zero outputs.
    pure subroutine normalize_rational_basis_tensor(basis, weights, gradient, hessian)
        real(rk), intent(inout) :: basis(:)
        real(rk), intent(in) :: weights(:)
        real(rk), intent(inout), optional :: gradient(:, :)
        real(rk), intent(inout), optional :: hessian(:, :)
        real(rk) :: denominator, derivative, weight, first(3)
        integer :: i, d, e, weight_exponent, anchor, lo, hi, n

        n = size(basis)

        if (size(basis) /= size(weights) .or. .not. valid_weights(weights) .or. .not. all(ieee_is_finite(basis))) then
            basis = 0.0_rk
            if (present(gradient)) gradient = 0.0_rk
            if (present(hessian)) hessian = 0.0_rk
            return
        end if
        if (present(gradient)) then
            if (size(gradient, 1) /= size(basis)) then
                basis = 0.0_rk
                gradient = 0.0_rk
                if (present(hessian)) hessian = 0.0_rk
                return
            end if
        end if
        if (present(hessian)) then
            if (.not. present(gradient)) then
                basis = 0.0_rk
                hessian = 0.0_rk
                return
            end if
            if (size(gradient, 2) > 3 .or. size(hessian, 1) /= n * size(gradient, 2) .or. &
                size(hessian, 2) /= size(gradient, 2)) then
                basis = 0.0_rk
                gradient = 0.0_rk
                hessian = 0.0_rk
                return
            end if
        end if
        weight_exponent = exponent(maxval(weights))
        if (.not. present(gradient)) then
            if (all(basis == 0.0_rk)) return
            weight_exponent = -huge(0)
            do i = 1, size(basis)
                if (basis(i) == 0.0_rk) cycle
                weight_exponent = max(weight_exponent, exponent(basis(i)) + exponent(weights(i)) + &
                    exponent(fraction(basis(i)) * fraction(weights(i))))
            end do
        end if
        do i = 1, size(basis)
            if (present(gradient)) then
                weight = scale(weights(i), -weight_exponent)
                basis(i) = basis(i) * weight
                gradient(i, :) = gradient(i, :) * weight
                if (present(hessian)) then
                    do d = 1, size(gradient, 2)
                        lo = (d - 1) * n + i
                        hessian(lo, :) = hessian(lo, :) * weight
                    end do
                end if
            else
                basis(i) = scale(fraction(basis(i)) * fraction(weights(i)), &
                    exponent(basis(i)) + exponent(weights(i)) - weight_exponent)
            end if
        end do
        denominator = sum(basis)
        if (denominator <= 0.0_rk .or. .not. ieee_is_finite(denominator)) then
            basis = 0.0_rk
            if (present(gradient)) gradient = 0.0_rk
            if (present(hessian)) hessian = 0.0_rk
            return
        end if
        basis = basis / denominator
        if (present(gradient)) then
            anchor = maxloc(basis, dim = 1)
            do d = 1, size(gradient, 2)
                derivative = sum(gradient(:, d))
                if (present(hessian)) first(d) = derivative
                gradient(:, d) = (gradient(:, d) - basis * derivative) / denominator
                if (basis(anchor) > 0.5_rk) call balance_basis_derivative(gradient(:, d), anchor)
            end do
            if (present(hessian)) then
                do e = 1, size(gradient, 2)
                    do d = 1, e
                        lo = (d - 1) * n + 1
                        hi = d * n
                        derivative = sum(hessian(lo:hi, e))
                        hessian(lo:hi, e) = (hessian(lo:hi, e) - basis * derivative - &
                            gradient(:, d) * first(e) - gradient(:, e) * first(d)) / denominator
                        if (basis(anchor) > 0.5_rk) call balance_basis_derivative(hessian(lo:hi, e), anchor)
                        if (d /= e) hessian((e - 1) * n + 1:e * n, d) = hessian(lo:hi, e)
                    end do
                end do
            end if
        end if
    end subroutine normalize_rational_basis_tensor

    !> Derivatives of a partition of unity sum to zero. Recover the dominant
    !! basis derivative from the remaining rows when its quotient cancels.
    pure subroutine balance_basis_derivative(values, anchor)
        real(rk), intent(inout) :: values(:)
        integer, intent(in) :: anchor
        values(anchor) = 0.0_rk
        values(anchor) = -sum(values)
    end subroutine balance_basis_derivative

    !> View a curve gradient as one column, sharing the tensor calculation without a copy.
    pure subroutine normalize_rational_basis_curve(basis, weights, gradient, hessian)
        real(rk), intent(inout) :: basis(:)
        real(rk), intent(in) :: weights(:)
        real(rk), target, intent(inout) :: gradient(:)
        real(rk), target, intent(inout), optional :: hessian(:)
        real(rk), pointer :: columns(:, :), second(:, :)

        columns(1:size(gradient), 1:1) => gradient
        if (present(hessian)) then
            second(1:size(hessian), 1:1) => hessian
            call normalize_rational_basis_tensor(basis, weights, columns, second)
        else
            call normalize_rational_basis_tensor(basis, weights, columns)
        end if
    end subroutine normalize_rational_basis_curve

    !> Evaluate one local tensor jet, computing only the requested derivative order.
    !! Global weights are normalized before any selected-control gathering.
    pure subroutine tensor_basis_jet(xt, knot1, knot2, knot3, degree, nc, order, wrap, first, basis, gradient, &
        hessian, ders1, ders2, ders3, wc, elem, side)
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:)
        real(rk), optional, intent(in), contiguous :: knot2(:), knot3(:)
        integer, intent(in) :: degree(:), nc(:), order
        logical, optional, intent(in) :: wrap(:)
        integer, intent(out) :: first(:)
        real(rk), intent(out), contiguous :: basis(0:)
        real(rk), optional, intent(out), contiguous :: gradient(0:, :)
        real(rk), intent(out), contiguous, optional :: hessian(0:, :, :)
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk), intent(out), contiguous :: ders1(0:, 0:), ders2(0:, 0:), ders3(0:, 0:)
        integer, intent(in), optional :: elem(:)
        integer :: trace(3), start(3), counts(3), d
        logical :: wrapping(3)
        real(rk), parameter :: identity(0:2, 0:0) = reshape([1.0_rk, 0.0_rk, 0.0_rk], [3, 1])

        counts = 1
        counts(:size(nc)) = nc
        trace = 0
        if (present(side)) trace(:size(nc)) = side
        wrapping = .false.
        if (present(wrap)) then
            d = min(size(wrap), size(nc))
            wrapping(:d) = wrap(:d)
        end if
        start = 1
        call basis_bspline_der_all_active(xt(1), knot1, nc(1), degree(1), order, start(1), ders1, trace(1), wrapping(1))
        if (present(knot2)) then
            call basis_bspline_der_all_active(xt(2), knot2, nc(2), degree(2), order, start(2), ders2, trace(2), &
                wrapping(2))
        else
            ders2 = 0.0_rk
            ders2(0, 0) = 1.0_rk
        end if
        if (present(knot3)) then
            call basis_bspline_der_all_active(xt(3), knot3, nc(3), degree(3), order, start(3), ders3, trace(3), &
                wrapping(3))
            call combine_basis_tables(start, counts, order, ders1, ders2, ders3, basis, gradient, hessian, wc, elem)
        else
            ders3 = 0.0_rk
            ders3(0, 0) = 1.0_rk
            if (present(knot2)) then
                call combine_basis_tables(start, counts, order, ders1, ders2, identity, basis, gradient, hessian, wc, &
                    elem)
            else
                call combine_basis_tables(start, counts, order, ders1, identity, identity, basis, gradient, hessian, &
                    wc, elem)
            end if
        end if
        first = start(:size(nc))
    end subroutine tensor_basis_jet

    pure subroutine combine_basis_tables(start, counts, order, ders1, ders2, ders3, basis, gradient, hessian, wc, elem)
        integer, intent(in) :: start(3), counts(3), order
        real(rk), contiguous, intent(in) :: ders1(0:, 0:), ders2(0:, 0:), ders3(0:, 0:)
        real(rk), contiguous, intent(out) :: basis(0:)
        real(rk), contiguous, optional, intent(out) :: gradient(0:, :), hessian(0:, :, :)
        real(rk), contiguous, optional, intent(in) :: wc(:)
        integer, optional, intent(in) :: elem(:)

        select case (order)
        case (0)
            call tensor_basis_derivative_local(start(1), counts(1), ders1, start(2), counts(2), ders2, start(3), &
                counts(3), ders3, basis, wc, elem, values_only = .true.)
        case (1)
            call tensor_basis_derivatives2_local(start(1), counts(1), ders1, start(2), counts(2), ders2, start(3), &
                counts(3), ders3, basis, gradient, wc = wc)
        case default
            call tensor_basis_derivatives2_local(start(1), counts(1), ders1, start(2), counts(2), ders2, start(3), &
                counts(3), ders3, basis, gradient, hessian, wc)
        end select
    end subroutine combine_basis_tables

    !> Compute a tensor-product basis, gradient, and Hessian on local support.
    !! The derivative tables contain rows zero through one, or through two when
    !! `hessian` is requested. Unused directions use a matching one-column
    !! identity table. Rational derivatives apply the quotient rule through the
    !! requested total order. This is a fused
    !! tensor-product specialization of the multivariate quotient recurrence,
    !! extending the rational-surface recurrence in Piegl and Tiller, *The
    !! NURBS Book*, Algorithm A4.4 to as many as three parametric directions.
    !! Direction 1 varies fastest in `basis`. `gradient(:,i)` stores
    !! \(\partial R_A/\partial\xi_i\), while `hessian(:,i,j)` stores the mixed
    !! derivative \(\partial^2R_A/(\partial\xi_i\partial\xi_j)\).
    !! When `Wc` is present, its active entries are first multiplied by one
    !! common exact radix power selected from their largest model exponent.
    !! This preserves the projective quotient and its derivatives.
    !!
    pure subroutine tensor_basis_derivatives2_local(first1, nc1, ders1, first2, nc2, ders2, first3, nc3, ders3, basis, &
        gradient, hessian, wc)
        integer, intent(in) :: first1, first2, first3
            !! First active control index in each parameter direction.
        integer, intent(in) :: nc1, nc2, nc3
            !! Control counts in the same direction order.
        real(rk), contiguous, intent(in) :: ders1(0:, 0:), ders2(0:, 0:), ders3(0:, 0:)
            !! Univariate basis jets indexed by derivative order and local basis index.
        real(rk), intent(out), contiguous :: basis(0:)
            !! Local tensor-product values.
        real(rk), intent(out), contiguous :: gradient(0:, :)
            !! Local parametric gradients, shape `[nlocal,rank]`.
        real(rk), intent(out), contiguous, optional :: hessian(0:, :, :)
            !! Optional local parametric Hessians, shape `[nlocal,rank,rank]`.
        real(rk), intent(in), contiguous, optional :: wc(:)
            !! Optional flattened global weight array.
        real(rk) :: denominator, denominator1(3), denominator2, wi
        integer :: p1, p2, p3, l1, l2, l3, local, global, i, j, ndim, nlocal, weight_exponent, anchor

        basis = 0.0_rk
        gradient = 0.0_rk
        if (present(hessian)) hessian = 0.0_rk
        p1 = ubound(ders1, 2)
        p2 = ubound(ders2, 2)
        p3 = ubound(ders3, 2)
        ndim = size(gradient, 2)
        if (ubound(ders1, 1) < 1 .or. ubound(ders2, 1) < 1 .or. ubound(ders3, 1) < 1) return
        if (present(hessian)) then
            if (ubound(ders1, 1) < 2 .or. ubound(ders2, 1) < 2 .or. ubound(ders3, 1) < 2) return
        end if
        if (nc1 < 1 .or. nc2 < 1 .or. nc3 < 1) return
        if (first1 < 1 .or. first2 < 1 .or. first3 < 1) return
        if (first1 + p1 > nc1 .or. first2 + p2 > nc2 .or. first3 + p3 > nc3) return
        nlocal = (p1 + 1) * (p2 + 1) * (p3 + 1)
        if (size(basis) < nlocal) return
        if (ndim < 1 .or. ndim > 3 .or. size(gradient, 1) < size(basis)) return
        if (present(hessian)) then
            if (size(hessian, 1) < size(basis) .or. size(hessian, 2) < ndim .or. size(hessian, 3) < ndim) return
        end if

        if (present(wc)) then
            if (size(wc) < nc1 * nc2 * nc3) return
            global = first1 + nc1 * ((first2 - 1) + nc2 * (first3 - 1))
            weight_exponent = exponent(wc(global))
            do l3 = 0, p3
                do l2 = 0, p2
                    do l1 = 0, p1
                        global = first1 + l1 + nc1 * ((first2 + l2 - 1) + nc2 * (first3 + l3 - 1))
                        weight_exponent = max(weight_exponent, exponent(wc(global)))
                    end do
                end do
            end do
        end if

        ! Form the weighted polynomial jets once, then apply the quotient rule in place.
        do l3 = 0, p3
            do l2 = 0, p2
                do l1 = 0, p1
                    local = l1 + (p1 + 1) * (l2 + (p2 + 1) * l3)
                    wi = 1.0_rk
                    if (present(wc)) then
                        global = first1 + l1 + nc1 * ((first2 + l2 - 1) + nc2 * (first3 + l3 - 1))
                        wi = scale(wc(global), -weight_exponent)
                    end if
                    basis(local) = wi * ders1(0, l1) * ders2(0, l2) * ders3(0, l3)
                    gradient(local, 1) = wi * ders1(1, l1) * ders2(0, l2) * ders3(0, l3)
                    if (ndim >= 2) gradient(local, 2) = wi * ders1(0, l1) * ders2(1, l2) * ders3(0, l3)
                    if (ndim == 3) gradient(local, 3) = wi * ders1(0, l1) * ders2(0, l2) * ders3(1, l3)
                    if (present(hessian)) then
                        hessian(local, 1, 1) = wi * ders1(2, l1) * ders2(0, l2) * ders3(0, l3)
                        if (ndim >= 2) then
                            hessian(local, 1, 2) = wi * ders1(1, l1) * ders2(1, l2) * ders3(0, l3)
                            hessian(local, 2, 2) = wi * ders1(0, l1) * ders2(2, l2) * ders3(0, l3)
                        end if
                        if (ndim == 3) then
                            hessian(local, 1, 3) = wi * ders1(1, l1) * ders2(0, l2) * ders3(1, l3)
                            hessian(local, 2, 3) = wi * ders1(0, l1) * ders2(1, l2) * ders3(1, l3)
                            hessian(local, 3, 3) = wi * ders1(0, l1) * ders2(0, l2) * ders3(2, l3)
                        end if
                        do j = 2, ndim
                            do i = 1, j - 1
                                hessian(local, j, i) = hessian(local, i, j)
                            end do
                        end do
                    end if
                end do
            end do
        end do
        if (.not. present(wc)) return

        denominator = sum(basis(:nlocal - 1))
        if (denominator <= 0.0_rk .or. .not. ieee_is_finite(denominator)) then
            basis = 0.0_rk
            gradient = 0.0_rk
            if (present(hessian)) hessian = 0.0_rk
            return
        end if
        basis(:nlocal - 1) = basis(:nlocal - 1) / denominator
        anchor = maxloc(basis(:nlocal - 1), dim = 1) - 1
        do i = 1, ndim
            denominator1(i) = sum(gradient(:nlocal - 1, i))
            gradient(:nlocal - 1, i) = (gradient(:nlocal - 1, i) - basis(:nlocal - 1) * denominator1(i)) / denominator
            if (basis(anchor) > 0.5_rk) call balance_basis_derivative(gradient(:nlocal - 1, i), anchor + 1)
        end do
        if (present(hessian)) then
            do j = 1, ndim
                do i = 1, j
                    denominator2 = sum(hessian(:nlocal - 1, i, j))
                    hessian(:nlocal - 1, i, j) = (hessian(:nlocal - 1, i, j) - basis(:nlocal - 1) * denominator2 - &
                        gradient(:nlocal - 1, i) * denominator1(j) - gradient(:nlocal - 1, j) * denominator1(i)) / &
                        denominator
                    if (basis(anchor) > 0.5_rk) call balance_basis_derivative(hessian(:nlocal - 1, i, j), anchor + 1)
                    if (i /= j) hessian(:nlocal - 1, j, i) = hessian(:nlocal - 1, i, j)
                end do
            end do
        end if
    end subroutine tensor_basis_derivatives2_local

    !> Evaluate the complete degree-`degree` B-spline basis at one parameter.
    !!
    !! The result has `nc` entries but at most `degree+1` are nonzero.
    !! Parameters outside the active interval return zeros, except values within
    !! `knot_tolerance` of an endpoint, which are snapped to that endpoint.
    !!
    pure function basis_bspline(xt, knot, nc, degree) result(b)
        integer, intent(in) :: degree
            !! Polynomial degree.
        real(rk), intent(in), contiguous :: knot(:)
            !! Valid knot vector.
        integer, intent(in) :: nc
            !! Number of basis functions/control points.
        real(rk), intent(in) :: xt
            !! Parameter value.
        real(rk) :: b(nc)

        call basis_bspline_der_order(xt, knot, nc, degree, 0, b)
    end function basis_bspline

    !> Evaluate all nonzero B-spline basis derivatives through `nder`.
    !! Implements Algorithm A2.3 of Piegl and Tiller, The NURBS Book,
    !! 2nd edition. Rows above `degree` are identically zero.
    !! The caller supplies `ders(0:nder,0:degree)`; on return `first` is the
    !! one-based index associated with column zero.
    !! For \(k\le p\), row \(k\) contains
    !! \(\mathrm d^kN_{i,p}/\mathrm du^k\); rows \(k>p\) are zero.
    !!
    pure subroutine basis_bspline_der_all_active(xt, knot, nc, degree, nder, first, ders, side, wrap)
        integer, intent(in) :: degree
            !! Polynomial degree.
        integer, intent(in) :: nc
            !! Number of basis functions.
        integer, intent(in) :: nder
            !! Highest derivative order requested; must be nonnegative.
        real(rk), intent(in), contiguous :: knot(:)
            !! Valid knot vector.
        real(rk), intent(in) :: xt
            !! Parameter value on, or within tolerance of, the active interval.
        integer, intent(out) :: first
            !! First globally active one-based basis index.
        real(rk), intent(out), contiguous :: ders(0:, 0:)
            !! Derivative table; row `k` contains \(N^{(k)}\).
        integer, intent(in), optional :: side
            !! At an interior knot use the left trace (-1) or right trace (0, +1).
        logical, intent(in), optional :: wrap
            !! Enable wrapping before selecting the span.
        integer :: span, j, r, k, nder_eff, previous_column, current_column
        integer :: s1, s2, rkidx, pk, j1, j2, tmp_s
        real(rk) :: left(0:degree), right(0:degree)
        real(rk) :: ndu(0:degree, 0:merge(degree, 0, nder > 0)), a(0:1, 0:merge(degree, -1, nder > 0))
        real(rk) :: saved, temp, denom, d, factor, u
        logical :: inside

        first = 1
        ders = 0.0_rk
        if (degree < 0 .or. nder < 0 .or. nc < 1 .or. degree >= nc) return
        if (size(knot) < nc + degree + 1 .or. ubound(ders, 1) < nder .or. ubound(ders, 2) < degree) return
        call active_span_at(xt, knot, nc, degree, span, u, inside, side, wrap)
        if (.not. inside) return
        ndu(0, 0) = 1.0_rk
        current_column = 0
        do j = 1, degree
            previous_column = current_column
            if (nder > 0) current_column = j
            left(j) = u - knot(span + 1 - j)
            right(j) = knot(span + j) - u
            saved = 0.0_rk
            do r = 0, j - 1
                denom = right(r + 1) + left(j - r)
                if (nder > 0) ndu(j, r) = denom
                if (denom /= 0.0_rk) then
                    temp = ndu(r, previous_column) / denom
                else
                    temp = 0.0_rk
                end if
                ndu(r, current_column) = saved + right(r + 1) * temp
                saved = left(j - r) * temp
            end do
            ndu(j, current_column) = saved
        end do

        do j = 0, degree
            ders(0, j) = ndu(j, current_column)
        end do

        nder_eff = min(nder, degree)
        if (nder_eff > 0) then
            do r = 0, degree
                a = 0.0_rk
                a(0, 0) = 1.0_rk
                s1 = 0
                s2 = 1
                do k = 1, nder_eff
                    d = 0.0_rk
                    rkidx = r - k
                    pk = degree - k

                    if (r >= k) then
                        denom = ndu(pk + 1, rkidx)
                        if (denom /= 0.0_rk) then
                            a(s2, 0) = a(s1, 0) / denom
                            d = a(s2, 0) * ndu(rkidx, pk)
                        else
                            a(s2, 0) = 0.0_rk
                        end if
                    end if

                    if (rkidx >= -1) then
                        j1 = 1
                    else
                        j1 = -rkidx
                    end if

                    if (r - 1 <= pk) then
                        j2 = k - 1
                    else
                        j2 = degree - r
                    end if

                    do j = j1, j2
                        denom = ndu(pk + 1, rkidx + j)
                        if (denom /= 0.0_rk) then
                            a(s2, j) = (a(s1, j) - a(s1, j - 1)) / denom
                            d = d + a(s2, j) * ndu(rkidx + j, pk)
                        else
                            a(s2, j) = 0.0_rk
                        end if
                    end do

                    if (r <= pk) then
                        denom = ndu(pk + 1, r)
                        if (denom /= 0.0_rk) then
                            a(s2, k) = -a(s1, k - 1) / denom
                            d = d + a(s2, k) * ndu(r, pk)
                        else
                            a(s2, k) = 0.0_rk
                        end if
                    end if

                    ders(k, r) = d
                    tmp_s = s1
                    s1 = s2
                    s2 = tmp_s
                end do
            end do

            factor = real(degree, rk)
            do k = 1, nder_eff
                do j = 0, degree
                    ders(k, j) = ders(k, j) * factor
                end do
                factor = factor * real(degree - k, rk)
            end do
        end if

        first = span - degree
    end subroutine basis_bspline_der_all_active

    !> Return local basis values and optional first or second derivatives.
    !! This convenience overload requests at most order two from
    !! `basis_bspline_der_all_active` and never forms a dense `nc`-vector.
    pure subroutine active_basis_table(xt, knot, nc, degree, nder, first, n, dn, d2n)
        integer, intent(in) :: degree, nc, nder
        real(rk), intent(in), contiguous :: knot(:)
        real(rk), intent(in) :: xt
        integer, intent(out) :: first
        real(rk), intent(out), optional :: n(0:degree), dn(0:degree), d2n(0:degree)
        real(rk) :: ders(0:2, 0:degree)

        first = 1
        if (present(n)) n = 0.0_rk
        if (present(dn)) dn = 0.0_rk
        if (present(d2n)) d2n = 0.0_rk
        if (nder < 0) return

        call basis_bspline_der_all_active(xt = xt, knot = knot, nc = nc, degree = degree, nder = min(2, nder), &
            first = first, ders = ders)
        if (present(n)) n = ders(0, :)
        if (present(dn) .and. nder >= 1) dn = ders(1, :)
        if (present(d2n) .and. nder >= 2) d2n = ders(2, :)
    end subroutine active_basis_table

    !> Scatter local values and derivatives into optional dense vectors.
    !! Every present output has length `nc`; entries outside local support are
    !! set to zero.
    pure subroutine dense_basis_table(xt, knot, nc, degree, nder, b, db, d2b)
        integer, intent(in) :: degree, nc, nder
        real(rk), intent(in), contiguous :: knot(:)
        real(rk), intent(in) :: xt
        real(rk), intent(out), optional :: b(nc), db(nc), d2b(nc)
        real(rk) :: n(0:degree), dn(0:degree), d2n(0:degree)
        integer :: first, j, idx

        if (present(b)) b = 0.0_rk
        if (present(db)) db = 0.0_rk
        if (present(d2b)) d2b = 0.0_rk
        if (nc == 0) return

        call active_basis_table(xt, knot, nc, degree, nder, first, n, dn, d2n)
        do j = 0, degree
            idx = first + j
            if (idx >= 1 .and. idx <= nc) then
                if (present(b)) b(idx) = n(j)
                if (present(db)) db(idx) = dn(j)
                if (present(d2b)) d2b(idx) = d2n(j)
            end if
        end do
    end subroutine dense_basis_table

    !> Evaluate one arbitrary derivative order as a dense basis vector.
    !!
    !! `B` is zero when `nder>degree`, when metadata are invalid, or when `Xt`
    !! lies outside the active interval.
    !!
    pure subroutine basis_bspline_der_order(xt, knot, nc, degree, nder, b)
        integer, intent(in) :: degree
        integer, intent(in) :: nc
        integer, intent(in) :: nder
            !! Nonnegative derivative order.
        real(rk), intent(in), contiguous :: knot(:)
        real(rk), intent(in) :: xt
        real(rk), intent(out), contiguous :: b(:)
        real(rk) :: b_active(0:degree)
        integer :: j, first, idx

        b = 0.0_rk
        if (nc == 0 .or. degree < 0 .or. degree >= nc .or. nder < 0) return
        if (size(b) < nc .or. size(knot) < nc + degree + 1) return

        call basis_bspline_der_order_active(xt, knot, nc, degree, nder, first, b_active)
        do j = 0, degree
            idx = first + j
            if (idx >= 1 .and. idx <= nc) b(idx) = b_active(j)
        end do
    end subroutine basis_bspline_der_order

    !> Evaluate one arbitrary derivative order on local support only.
    !!
    !! The fixed-size result `B(0:degree)` avoids a dense temporary. `first`
    !! maps `B(j)` to global basis index `first+j`.
    !!
    pure subroutine basis_bspline_der_order_active(xt, knot, nc, degree, nder, first, b)
        integer, intent(in) :: degree
        integer, intent(in) :: nc
        integer, intent(in) :: nder
            !! Nonnegative derivative order.
        real(rk), intent(in), contiguous :: knot(:)
        real(rk), intent(in) :: xt
        integer, intent(out) :: first
        real(rk), intent(out) :: b(0:degree)
        real(rk) :: ders(0:max(0, min(nder, degree)), 0:degree)

        first = 1
        b = 0.0_rk
        if (nc == 0 .or. degree < 0 .or. degree >= nc .or. nder < 0) return
        if (size(knot) < nc + degree + 1) return
        if (nder > degree) return

        call basis_bspline_der_all_active(xt = xt, knot = knot, nc = nc, degree = degree, nder = nder, first = first, &
            ders = ders)
        b = ders(nder, :)
    end subroutine basis_bspline_der_order_active

    !> Compute one tensor-product B-spline or rational basis derivative on its local support.
    !! The three directional derivative tables include rows zero through the
    !! requested derivative order. Unused directions are represented by a
    !! \(1\times1\) table containing one. Rational derivatives use a
    !! multivariate quotient recurrence that extends the rational-surface
    !! recurrence in Piegl and Tiller, *The NURBS Book*, 2nd edition, Algorithm
    !! A4.4 to three tensor-product directions.
    !! The derivative multi-index is given by the last row present in each
    !! directional table. For example, upper row bounds `(1,0,2)` request
    !! \(\partial^3/(\partial\xi_1\partial\xi_3^2)\).
    !! `values` uses direction-1-fastest local ordering. Optional `elem` selects
    !! zero-order values in list order, retaining repeats and zeroing invalid or inactive IDs.
    !! The rational path evaluates numerator and denominator derivatives in a
    !! common exact radix-power gauge, so a uniform finite weight rescaling does
    !! not alter the recurrence.
    !!
    pure subroutine tensor_basis_derivative_local(first1, nc1, ders1, first2, nc2, ders2, first3, nc3, ders3, values, &
        wc, elem, checked, values_only)
        integer, intent(in) :: first1, nc1, first2, nc2, first3, nc3
        real(rk), intent(in), contiguous :: ders1(0:, 0:), ders2(0:, 0:), ders3(0:, 0:)
        real(rk), intent(out), contiguous :: values(0:)
            !! Supported derivative values, or selected values when `elem` is supplied.
        real(rk), intent(in), contiguous, optional :: wc(:)
            !! Global rational weights, or one local weight per `elem` entry; absent for polynomial values.
        integer, intent(in), optional :: elem(:) !! Zero-order selection with matching local weights.
        logical, intent(in), optional :: checked !! Signal lost rational derivative workspace with nonfinite values.
        logical, intent(in), optional :: values_only
            !! Evaluate row zero of each table, including higher-order workspaces.
        integer :: p1, p2, p3, o1, o2, o3, weight_exponent, nlocal
        integer :: a1, a2, a3, b1, b2, b3, l1, l2, l3, local, global
        real(rk) :: coefficient1, coefficient2, coefficient3, numerator, term
        logical :: strict

        values = 0.0_rk
        strict = .false.
        if (present(checked)) strict = checked
        p1 = ubound(ders1, 2)
        p2 = ubound(ders2, 2)
        p3 = ubound(ders3, 2)
        o1 = ubound(ders1, 1)
        o2 = ubound(ders2, 1)
        o3 = ubound(ders3, 1)
        if (present(values_only)) then
            if (values_only) then
                o1 = 0
                o2 = 0
                o3 = 0
            end if
        end if
        if (nc1 < 1 .or. nc2 < 1 .or. nc3 < 1) return
        if (first1 < 1 .or. first2 < 1 .or. first3 < 1) return
        if (first1 + p1 > nc1 .or. first2 + p2 > nc2 .or. first3 + p3 > nc3) return
        nlocal = (p1 + 1) * (p2 + 1) * (p3 + 1)
        if (present(elem)) nlocal = size(elem)
        if (size(values) < nlocal) return

        if (.not. present(wc)) then
            if (present(elem)) return
            do l3 = 0, p3
                do l2 = 0, p2
                    local = (p1 + 1) * (l2 + (p2 + 1) * l3)
                    values(local:local + p1) = ders1(o1, :) * ders2(o2, l2) * ders3(o3, l3)
                end do
            end do
            return
        end if
        if (present(elem)) then
            if (o1 + o2 + o3 /= 0 .or. size(wc) /= nlocal) return
            if (.not. valid_weights(wc)) return
        else
            if (size(wc) < nc1 * nc2 * nc3) return
        end if

        if (o1 + o2 + o3 == 0) then
            call rational_basis_values(values, nlocal, [first1, first2, first3], [nc1, nc2, nc3], ders1(0, :), &
                ders2(0, :), ders3(0, :), wc, elem)
            return
        end if

        weight_exponent = -huge(0)
        do l3 = 0, p3
            do l2 = 0, p2
                global = first1 + nc1 * ((first2 + l2 - 1) + nc2 * (first3 + l3 - 1))
                weight_exponent = max(weight_exponent, maxval(exponent(wc(global:global + p1))))
            end do
        end do
        if (strict) values = ieee_value(1.0_rk, ieee_quiet_nan)
        block
            real(rk) :: denominator(0:o1, 0:o2, 0:o3), quotient(0:o1, 0:o2, 0:o3)
            denominator = 0.0_rk
            do a3 = 0, o3
                do a2 = 0, o2
                    do a1 = 0, o1
                        do l3 = 0, p3
                            do l2 = 0, p2
                                do l1 = 0, p1
                                    global = first1 + l1 + nc1 * ((first2 + l2 - 1) + nc2 * (first3 + l3 - 1))
                                    denominator(a1, a2, a3) = denominator(a1, a2, a3) + scale(wc(global), &
                                        -weight_exponent) * ders1(a1, l1) * ders2(a2, l2) * ders3(a3, l3)
                                end do
                            end do
                        end do
                    end do
                end do
            end do
            if (denominator(0, 0, 0) <= 0.0_rk .or. .not. ieee_is_finite(denominator(0, 0, 0))) return

            do l3 = 0, p3
                do l2 = 0, p2
                    do l1 = 0, p1
                        global = first1 + l1 + nc1 * ((first2 + l2 - 1) + nc2 * (first3 + l3 - 1))
                        quotient = 0.0_rk
                        do a3 = 0, o3
                            do a2 = 0, o2
                                do a1 = 0, o1
                                    numerator = scale(wc(global), -weight_exponent) * ders1(a1, l1) * ders2(a2, &
                                        l2) * ders3(a3, l3)
                                    coefficient3 = 1.0_rk
                                    do b3 = 0, a3
                                        coefficient2 = 1.0_rk
                                        do b2 = 0, a2
                                            coefficient1 = 1.0_rk
                                            do b1 = 0, a1
                                                term = coefficient1 * coefficient2 * coefficient3 * denominator(b1, &
                                                    b2, b3) * quotient(a1 - b1, a2 - b2, a3 - b3)
                                                if (strict .and. (.not. ieee_is_finite(term) .or. (denominator(b1, b2, &
                                                    b3) /= 0.0_rk .and. quotient(a1 - b1, a2 - b2, &
                                                    a3 - b3) /= 0.0_rk .and. abs(term) < tiny(term)))) then
                                                    return
                                                end if
                                                numerator = numerator - term
                                                coefficient1 = coefficient1 * real(a1 - b1, rk) / real(b1 + 1, rk)
                                            end do
                                            coefficient2 = coefficient2 * real(a2 - b2, rk) / real(b2 + 1, rk)
                                        end do
                                        coefficient3 = coefficient3 * real(a3 - b3, rk) / real(b3 + 1, rk)
                                    end do
                                    quotient(a1, a2, a3) = numerator / denominator(0, 0, 0)
                                    if (strict .and. (.not. ieee_is_finite(quotient(a1, a2, a3)) .or. &
                                        (numerator /= 0.0_rk .and. abs(quotient(a1, a2, a3)) < tiny(numerator)))) then
                                        return
                                    end if
                                end do
                            end do
                        end do
                        local = l1 + (p1 + 1) * (l2 + (p2 + 1) * l3)
                        values(local) = quotient(o1, o2, o3)
                    end do
                end do
            end do
        end block
    end subroutine tensor_basis_derivative_local

    pure subroutine rational_basis_values(values, nlocal, first, nc, basis1, basis2, basis3, weights, elem)
        real(rk), intent(inout), contiguous :: values(0:)
        integer, intent(in) :: nlocal, first(3), nc(3)
        real(rk), intent(in) :: basis1(0:), basis2(0:), basis3(0:), weights(:)
        integer, intent(in), optional :: elem(:)
        integer :: powers(0:nlocal - 1), local, global, l1, l2, l3, common_power
        integer :: row, power23
        real(rk) :: factors(4), denominator, v, w, weight
        logical :: bounded

        ! For ordinary complete spans, the binary scale factors cancel
        ! exactly during normalization. Extreme factors use the scaled path.

        bounded = .false.
        if (.not. present(elem) .and. radix(1.0_rk) == 2) then
            bounded = bounded_product(basis1) .and. bounded_product(basis2) .and. bounded_product(basis3)
            if (bounded) then
                check_span: do l3 = 0, size(basis3) - 1
                    do l2 = 0, size(basis2) - 1
                        row = first(1) + nc(1) * (first(2) + l2 - 1 + nc(2) * (first(3) + l3 - 1))
                        bounded = bounded_product(weights(row:row + size(basis1) - 1))
                        if (.not. bounded) exit check_span
                    end do
                end do check_span
            end if
        end if
        common_power = -huge(0)
        if (bounded) then
            do l3 = 0, size(basis3) - 1
                do l2 = 0, size(basis2) - 1
                    row = first(1) + nc(1) * (first(2) + l2 - 1 + nc(2) * (first(3) + l3 - 1))
                    local = size(basis1) * (l2 + size(basis2) * l3)
                    values(local:local + size(basis1) - 1) = weights(row:row + size(basis1) - 1) * basis1 * &
                        basis2(l2) * basis3(l3)
                end do
            end do
        else if (present(elem)) then
            do local = 0, nlocal - 1
                global = elem(local + 1)
                if (global < 1 .or. global > product(nc)) cycle
                l1 = mod(global - 1, nc(1)) + 1 - first(1)
                l2 = mod((global - 1) / nc(1), nc(2)) + 1 - first(2)
                l3 = (global - 1) / (nc(1) * nc(2)) + 1 - first(3)
                if (l1 < 0 .or. l1 >= size(basis1) .or. l2 < 0 .or. l2 >= size(basis2) .or. l3 < 0 .or. &
                    l3 >= size(basis3)) cycle
                factors = [weights(local + 1), basis1(l1), basis2(l2), basis3(l3)]
                if (any(factors == 0.0_rk)) cycle
                values(local) = product(fraction(factors))
                powers(local) = sum(exponent(factors))
                common_power = max(common_power, powers(local) + exponent(values(local)))
            end do
        else
            ! Keep the same scaled product order, reusing the V and W factors across each U row.
            do l3 = 0, size(basis3) - 1
                if (basis3(l3) == 0.0_rk) cycle
                w = fraction(basis3(l3))
                do l2 = 0, size(basis2) - 1
                    if (basis2(l2) == 0.0_rk) cycle
                    v = fraction(basis2(l2))
                    power23 = exponent(basis2(l2)) + exponent(basis3(l3))
                    row = first(1) + nc(1) * (first(2) + l2 - 1 + nc(2) * (first(3) + l3 - 1))
                    local = size(basis1) * (l2 + size(basis2) * l3)
                    do l1 = 0, size(basis1) - 1
                        weight = weights(row + l1)
                        if (weight == 0.0_rk .or. basis1(l1) == 0.0_rk) cycle
                        values(local + l1) = fraction(weight) * fraction(basis1(l1)) * v * w
                        powers(local + l1) = exponent(weight) + exponent(basis1(l1)) + power23
                        common_power = max(common_power, powers(local + l1) + exponent(values(local + l1)))
                    end do
                end do
            end do
        end if
        if (.not. bounded) then
            if (common_power == -huge(0)) return
            do local = 0, nlocal - 1
                if (values(local) /= 0.0_rk) values(local) = scale(values(local), powers(local) - common_power)
            end do
        end if
        denominator = sum(values)
        if (denominator > 0.0_rk .and. ieee_is_finite(denominator)) then
            values = values / denominator
        else
            values = 0.0_rk
        end if
    end subroutine rational_basis_values

    ! Reserve at least three quarters of the binary exponent range for
    ! accumulation and division after multiplying at most four factors.
    pure logical function bounded_product(x) result(ok)
        real(rk), intent(in) :: x(:)
        real(rk), parameter :: lower = scale(1.0_rk, -maxexponent(1.0_rk) / 16), upper = 1 / lower
        integer :: i

        ok = .false.
        do i = 1, size(x)
            if (.not. ieee_is_finite(x(i))) return
            if (x(i) > upper .or. (x(i) < lower .and. x(i) /= 0)) return
        end do
        ok = .true.
    end function bounded_product

    !> Evaluate the dense B-spline basis and its first derivative at one parameter.
    !!
    !! Both outputs have length `nc`; entries outside the local support are
    !! zero. This is the value-and-derivative overload of `basis_bspline_der`.
    pure subroutine basis_first_with_values(xt, knot, nc, degree, db, b)
        integer, intent(in) :: degree
            !! Polynomial degree \(p\).
        real(rk), intent(in), contiguous :: knot(:)
            !! Complete knot vector of size `nc+degree+1`.
        integer, intent(in) :: nc
            !! Number of basis functions.
        real(rk), intent(in) :: xt
            !! Evaluation parameter.
        real(rk), intent(out) :: db(nc)
            !! First derivatives \(\mathrm dN_{i,p}/\mathrm du\).
        real(rk), intent(out) :: b(nc)
            !! Basis values \(N_{i,p}\).
        call dense_basis_table(xt, knot, nc, degree, 1, b = b, db = db)
    end subroutine basis_first_with_values

    !> Evaluate only the dense first derivative of a B-spline basis.
    !!
    !! The output has length `nc`; entries outside the local support are zero.
    pure subroutine basis_first(xt, knot, nc, degree, db)
        integer, intent(in) :: degree
            !! Polynomial degree \(p\).
        real(rk), intent(in), contiguous :: knot(:)
            !! Complete knot vector of size `nc+degree+1`.
        integer, intent(in) :: nc
            !! Number of basis functions.
        real(rk), intent(in) :: xt
            !! Evaluation parameter.
        real(rk), intent(out) :: db(nc)
            !! First derivatives \(\mathrm dN_{i,p}/\mathrm du\).
        call dense_basis_table(xt, knot, nc, degree, 1, db = db)
    end subroutine basis_first

    !> Evaluate dense B-spline values and derivatives through second order.
    !!
    !! Each output has length `nc`; unsupported derivatives, including all
    !! second derivatives when `degree<2`, are returned as zero.
    pure subroutine basis_through_second(xt, knot, nc, degree, d2b, db, b)
        integer, intent(in) :: degree
            !! Polynomial degree \(p\).
        real(rk), intent(in), contiguous :: knot(:)
            !! Complete knot vector of size `nc+degree+1`.
        integer, intent(in) :: nc
            !! Number of basis functions.
        real(rk), intent(in) :: xt
            !! Evaluation parameter.
        real(rk), intent(out) :: d2b(nc)
            !! Second derivatives \(\mathrm d^2N_{i,p}/\mathrm du^2\).
        real(rk), intent(out) :: db(nc)
            !! First derivatives \(\mathrm dN_{i,p}/\mathrm du\).
        real(rk), intent(out) :: b(nc)
            !! Basis values \(N_{i,p}\).
        call dense_basis_table(xt, knot, nc, degree, 2, b = b, db = db, d2b = d2b)
    end subroutine basis_through_second

    !> Evaluate dense first and second derivatives of a B-spline basis.
    !!
    !! Values are omitted; both derivative arrays have length `nc` and are
    !! zero outside the local support.
    pure subroutine basis_first_and_second(xt, knot, nc, degree, d2b, db)
        integer, intent(in) :: degree
            !! Polynomial degree \(p\).
        real(rk), intent(in), contiguous :: knot(:)
            !! Complete knot vector of size `nc+degree+1`.
        integer, intent(in) :: nc
            !! Number of basis functions.
        real(rk), intent(in) :: xt
            !! Evaluation parameter.
        real(rk), intent(out) :: d2b(nc)
            !! Second derivatives \(\mathrm d^2N_{i,p}/\mathrm du^2\).
        real(rk), intent(out) :: db(nc)
            !! First derivatives \(\mathrm dN_{i,p}/\mathrm du\).
        call dense_basis_table(xt, knot, nc, degree, 2, db = db, d2b = d2b)
    end subroutine basis_first_and_second

    !> Evaluate only the dense second derivative of a B-spline basis.
    !!
    !! The output has length `nc`; entries outside local support and all entries
    !! for `degree<2` are zero.
    pure subroutine basis_second(xt, knot, nc, degree, d2b)
        integer, intent(in) :: degree
            !! Polynomial degree \(p\).
        real(rk), intent(in), contiguous :: knot(:)
            !! Complete knot vector of size `nc+degree+1`.
        integer, intent(in) :: nc
            !! Number of basis functions.
        real(rk), intent(in) :: xt
            !! Evaluation parameter.
        real(rk), intent(out) :: d2b(nc)
            !! Second derivatives \(\mathrm d^2N_{i,p}/\mathrm du^2\).
        call dense_basis_table(xt, knot, nc, degree, 2, d2b = d2b)
    end subroutine basis_second

    !> Evaluate all Bernstein basis polynomials of degree `nc-1` on `[0,1]`.
    !!
    !! The implementation uses an adjacent-term recurrence with explicit
    !! endpoint values. `nc=1` returns the constant basis.
    !!
    !! \[
    !! B_i^p(t)={p\choose i}t^i(1-t)^{p-i},
    !! \qquad i=0,\ldots,p,\quad p=nc-1.
    !! \]
    !!
    !! `nc>=1` is an unchecked caller precondition. Values outside `[0,1]`
    !! evaluate the same polynomial formula but need not be nonnegative or form
    !! a numerically stable partition. Values within `2*epsilon(rk)` of zero or
    !! one are snapped to the corresponding exact endpoint basis vector.
    !!
    pure function basis_bernstein(xt, nc) result(b)
        real(rk), intent(in) :: xt
            !! Bernstein parameter, normally in `[0,1]`.
        integer, intent(in) :: nc
            !! Number of basis functions; the degree is `nc-1`.
        real(rk), allocatable :: b(:)
        integer :: p, degree
        real(rk) :: omt, ratio

        degree = nc - 1

        allocate(b(nc), source = 0.0_rk)

        if (nc == 1) then
            b(1) = 1.0_rk
            return
        end if

        if (abs(xt) < 2.0_rk * epsilon(0.0_rk)) then
            b(1) = 1.0_rk
            return
        end if

        omt = 1.0_rk - xt
        if (abs(omt) < 2.0_rk * epsilon(0.0_rk)) then
            b(nc) = 1.0_rk
            return
        end if

        ratio = xt / omt
        b(1) = omt**degree
        do p = 1, degree
            b(p + 1) = b(p) * real(degree - p + 1, rk) * ratio / real(p, rk)
        end do
    end function basis_bernstein

    !> Evaluate one mixed basis derivative, with local, dense or selected output.
    !! Source knots/counts/degrees and parameter/order/wrapping lengths must agree.
    !! Constructor padding avoids an ifx 2026.2 Release RESHAPE optimizer failure.
    !! Directional scratch occupies one local buffer; no global basis is allocated.
    pure subroutine tensor_basis_derivative_at(xt, nc, degree, knot1, order, wrap, values, first_active, elem, wc, &
        knot2, knot3, side, rational)
        real(rk), intent(in) :: xt(:)
        integer, intent(in) :: nc(:), degree(:), order(:)
        real(rk), intent(in), contiguous :: knot1(:)
        real(rk), intent(in), contiguous, optional :: knot2(:), knot3(:), wc(:)
        logical, intent(in) :: wrap(:)
        logical, intent(in), optional :: rational
        logical :: use_weights
        real(rk), intent(out) :: values(:)
        integer, intent(out), optional :: first_active(:)
        integer, intent(in), optional :: elem(:), side(:)
        type :: axis_derivatives
            real(rk), pointer, contiguous :: data(:, :)
        end type axis_derivatives

        type(axis_derivatives) :: axis(3)
        real(rk), target :: work(sum((max(0, order) + 1) * (degree + 1)) + 3 - size(nc))
        real(rk) :: local_values(product(degree + 1))
        integer :: counts(3), p(3), orders(3), first(3), offset(3), nd, d, start, n, i, index, global
        integer :: trace(size(nc))

        values = 0.0_rk
        nd = size(nc)
        trace = 0
        if (present(side)) trace = side
        counts = [nc, spread(1, 1, 3 - nd)]
        p = [degree, spread(0, 1, 3 - nd)]
        orders = [max(0, order), spread(0, 1, 3 - nd)]
        first = 1
        start = 1
        work = 1.0_rk
        do d = 1, 3
            n = (orders(d) + 1) * (p(d) + 1)
            axis(d)%data(0:orders(d), 0:p(d)) => work(start:start + n - 1)
            start = start + n
        end do
        call basis_bspline_der_all_active(xt(1), knot1, nc(1), p(1), order(1), first(1), axis(1)%data, trace(1), &
            wrap(1))
        if (nd > 1) call basis_bspline_der_all_active(xt(2), knot2, nc(2), p(2), order(2), first(2), axis(2)%data, &
            trace(2), wrap(2))
        if (nd > 2) call basis_bspline_der_all_active(xt(3), knot3, nc(3), p(3), order(3), first(3), axis(3)%data, &
            trace(3), wrap(3))
        use_weights = present(wc)
        if (present(rational)) use_weights = use_weights .and. rational
        if (use_weights) then
            call tensor_basis_derivative_local(first(1), counts(1), axis(1)%data, first(2), counts(2), axis(2)%data, &
                first(3), counts(3), axis(3)%data, local_values, wc)
        else
            call tensor_basis_derivative_local(first(1), counts(1), axis(1)%data, first(2), counts(2), axis(2)%data, &
                first(3), counts(3), axis(3)%data, local_values)
        end if
        if (present(first_active)) then
            if (size(first_active) >= nd) first_active(:nd) = first(:nd)
            n = min(size(values), size(local_values))
            values(:n) = local_values(:n)
            return
        end if
        if (present(elem)) then
            do i = 1, min(size(values), size(elem))
                global = elem(i)
                if (global < 1 .or. global > product(nc)) cycle
                offset = [mod(global - 1, counts(1)), mod((global - 1) / counts(1), counts(2)), &
                    (global - 1) / (counts(1) * counts(2))] + 1 - first
                if (any(offset < 0) .or. any(offset > p)) cycle
                index = 1 + offset(1) + (p(1) + 1) * (offset(2) + (p(2) + 1) * offset(3))
                values(i) = local_values(index)
            end do
        else
            do i = 1, size(local_values)
                offset = [mod(i - 1, p(1) + 1), mod((i - 1) / (p(1) + 1), p(2) + 1), (i - 1) / ((p(1) + 1) * (p(2) + &
                    1))] + first
                if (any(offset < 1) .or. any(offset > counts)) cycle
                global = offset(1) + counts(1) * (offset(2) - 1 + counts(2) * (offset(3) - 1))
                if (global <= size(values)) values(global) = local_values(i)
            end do
        end if
    end subroutine tensor_basis_derivative_at

    !> One positive-order geometry derivative, with local span coordinates.
    !! Bernstein extraction normalizes each axis before the rational recurrence.
    !! Anchored contractions remove translations; one combined width scale
    !! restores the original parameter units, including arbitrary mixed orders.
    !! With row_power, the derivative in native units is Xg(row,:)*2**row_power(row).
    !! Any unrepresentable required workspace returns an empty result.
    !! Callers validate owned geometry, matching finite parameter axes, rank
    !! 1:3, and a nonnegative derivative multi-index with positive total order.
    pure subroutine geometry_derivative(xt1, nc, degree, knot1, xc, wc, order, wrap, xg, knot2, knot3, xt2, xt3, side, &
        row_power)
        real(rk), intent(in) :: xt1(:)
        real(rk), intent(in), optional :: xt2(:), xt3(:)
        integer, intent(in) :: nc(:), degree(:), order(:)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), xc(:, :)
        real(rk), intent(in), contiguous, optional :: wc(:), knot2(:), knot3(:)
        logical, intent(in) :: wrap(:)
        real(rk), allocatable, intent(out) :: xg(:, :)
        integer, optional, allocatable, intent(out) :: row_power(:)
        type :: derivative_axis
            real(rk), allocatable :: knots(:), a(:, :), b(:, :), ders(:, :)
            integer :: span
        end type derivative_axis

        type(derivative_axis) :: axis(3)
        type(debug) :: status
        real(rk), allocatable :: result(:, :), basis(:), values(:), weights(:)
        integer, allocatable :: ids(:), powers(:)
        integer :: component_power(size(xc, 2))
        real(rk) :: width(3), multiplier, denominator, total, delta, term, value, factors(3)
        integer :: p(3), n(3), o(3), first(3), width_power(3), factor_power, trace(size(nc))
        integer :: ndim, nlocal, row, d, i, c, local, anchor, power, largest, pass, l1, l2, l3
        logical :: inside, weighted

        allocate(xg(0, 0))
        if (present(row_power)) then
            allocate(row_power(0), powers(size(xt1)), source = 0)
        end if
        ndim = size(nc)
        trace = 0
        if (present(side)) trace = side
        axis%span = 0
        p = [degree, spread(0, 1, 3 - ndim)]
        n = [nc, spread(1, 1, 3 - ndim)]
        o = [order, spread(0, 1, 3 - ndim)]
        nlocal = product(p + 1)
        allocate(result(size(xt1), size(xc, 2)), source = 0.0_rk)
        allocate(basis(0:nlocal - 1), values(0:nlocal - 1), weights(0:nlocal - 1), ids(nlocal))
        do d = 1, 3
            axis(d)%knots = repelem([0.0_rk, 1.0_rk], [p(d) + 1, p(d) + 1])
            allocate(axis(d)%b(0:o(d), 0:p(d)), axis(d)%ders(0:o(d), 0:p(d)))
            axis(d)%ders = 1.0_rk
        end do
        do row = 1, size(xt1)
            first = 1
            width = 1.0_rk
            width_power = 0
            do d = 1, ndim
                select case (d)
                case (1)
                    call axis_derivatives(knot1, n(d), p(d), o(d), xt1(row), wrap(d), trace(d), axis(d), first(d), &
                        width(d), width_power(d), inside, status)
                case (2)
                    call axis_derivatives(knot2, n(d), p(d), o(d), xt2(row), wrap(d), trace(d), axis(d), first(d), &
                        width(d), width_power(d), inside, status)
                case default
                    call axis_derivatives(knot3, n(d), p(d), o(d), xt3(row), wrap(d), trace(d), axis(d), first(d), &
                        width(d), width_power(d), inside, status)
                end select
                if (.not. status%ok) return
                if (.not. inside) exit
            end do
            if (.not. inside) cycle
            do local = 0, nlocal - 1
                l1 = mod(local, p(1) + 1)
                l2 = mod(local / (p(1) + 1), p(2) + 1)
                l3 = local / ((p(1) + 1) * (p(2) + 1))
                ids(local + 1) = first(1) + l1 + n(1) * (first(2) + l2 - 1 + n(2) * (first(3) + l3 - 1))
                basis(local) = axis(1)%ders(0, l1) * axis(2)%ders(0, l2) * axis(3)%ders(0, l3)
                factors = [minval(abs(axis(1)%ders(:, l1)), mask = axis(1)%ders(:, l1) /= 0.0_rk), &
                    minval(abs(axis(2)%ders(:, l2)), mask = axis(2)%ders(:, l2) /= 0.0_rk), minval(abs(axis(3)%ders(:, &
                    l3)), mask = axis(3)%ders(:, l3) /= 0.0_rk)]
                values(local) = huge(1.0_rk)
                if (all(factors < huge(1.0_rk))) then
                    values(local) = min(factors(1), scaled_product(factors(:2)), scaled_product(factors))
                end if
            end do
            if (all(xc(ids, :) == spread(xc(ids(1), :), 1, nlocal))) cycle
            weighted = .false.
            if (present(wc)) then
                weights = wc(ids)
                weighted = maxval(weights) /= minval(weights)
            end if
            if (.not. weighted .and. any(o > p)) cycle
            if (any(values == 0.0_rk) .or. .not. all(ieee_is_finite(values))) return
            if (weighted) then
                power = maxval(exponent(weights))
                weights = scale(weights, -power)
                if (any(weights <= 0.0_rk) .or. .not. all(ieee_is_finite(weights))) return
                if (any(scale(weights, power) /= wc(ids))) return
                if (any(values /= huge(1.0_rk) .and. weights * values == 0.0_rk)) return
                denominator = sum(weights * basis)
                if (denominator <= 0.0_rk .or. .not. ieee_is_finite(denominator)) return
                anchor = ids(maxloc(weights * basis, dim = 1))
                call tensor_basis_derivative_local(1, p(1) + 1, axis(1)%ders, 1, p(2) + 1, axis(2)%ders, 1, p(3) + 1, &
                    axis(3)%ders, values, weights, checked = .true.)
            else
                anchor = ids(maxloc(basis, dim = 1))
                call tensor_basis_derivative_local(1, p(1) + 1, axis(1)%ders, 1, p(2) + 1, axis(2)%ders, 1, p(3) + 1, &
                    axis(3)%ders, values)
            end if
            if (.not. all(ieee_is_finite(values))) return
            multiplier = 1.0_rk
            factor_power = 0
            do d = 1, ndim
                do i = 1, o(d)
                    multiplier = multiplier / fraction(width(d))
                    factor_power = factor_power - width_power(d) - exponent(width(d)) + exponent(multiplier)
                    multiplier = fraction(multiplier)
                end do
            end do
            component_power = 0
            do c = 1, size(xc, 2)
                largest = -huge(0)
                total = 0.0_rk
                do pass = 1, 2
                    do i = 0, nlocal - 1
                        if (values(i) == 0.0_rk) cycle
                        call scaled_difference(xc(anchor, c), xc(ids(i + 1), c), delta, power)
                        if (delta == 0.0_rk) cycle
                        power = power + exponent(delta) + exponent(values(i))
                        term = fraction(delta) * fraction(values(i))
                        if (pass == 1) then
                            largest = max(largest, power)
                        else
                            value = scale(term, power - largest)
                            if (abs(value) < tiny(value)) return
                            total = total + value
                        end if
                    end do
                end do
                if (total == 0.0_rk) cycle
                value = fraction(total) * multiplier
                component_power(c) = largest + exponent(total) + factor_power + exponent(value)
                result(row, c) = fraction(value)
            end do
            if (present(row_power)) then
                if (all(result(row, :) == 0.0_rk)) cycle
                powers(row) = maxval(component_power, mask = result(row, :) /= 0.0_rk)
                where (result(row, :) /= 0.0_rk) component_power = component_power - powers(row)
            end if
            do c = 1, size(xc, 2)
                if (result(row, c) == 0.0_rk) cycle
                if (component_power(c) > maxexponent(value)) return
                result(row, c) = scale(result(row, c), component_power(c))
                if (result(row, c) == 0.0_rk) return
            end do
        end do
        if (present(row_power)) call move_alloc(powers, row_power)
        call move_alloc(result, xg)

    contains

        pure subroutine axis_derivatives(knot, n, p, o, xt, wrapped, side, axis, first, width, power, inside, status)
            real(rk), intent(in), contiguous :: knot(:)
            integer, intent(in) :: n, p, o, side
            real(rk), intent(in) :: xt
            logical, intent(in) :: wrapped
            type(derivative_axis), intent(inout) :: axis
            integer, intent(out) :: first, power
            real(rk), intent(out) :: width
            logical, intent(out) :: inside
            type(debug), intent(inout) :: status
            integer :: span, unused, delta_power
            real(rk) :: u, xi, delta

            call active_span_at(xt, knot, n, p, span, u, inside, side, wrapped)
            if (.not. ieee_is_finite(u)) then
                call status%set(code = 1173, category = "parameterization", location = "evaluate", &
                    message = "Parameter wrapping is not representable.", &
                    suggestion = "Rescale the parameter domain.", severity = debug_error)
                return
            end if
            if (.not. inside) return
            first = span - p
            if (axis%span /= span) then
                call bezier_axis(knot, p, span, axis%a, status)
                if (.not. status%ok) return
                axis%span = span
            end if
            call scaled_difference(knot(span), knot(span + 1), width, power)
            call scaled_difference(knot(span), u, delta, delta_power)
            xi = scale(fraction(delta) / fraction(width), delta_power - power + exponent(delta) - exponent(width))
            if (u == knot(span)) xi = 0.0_rk
            if (u == knot(span + 1)) xi = 1.0_rk
            call basis_bspline_der_all_active(xi, axis%knots, p + 1, p, o, unused, axis%b)
            axis%ders = matmul(axis%b, axis%a)
            if (.not. all(ieee_is_finite(axis%ders)) .or. (u > knot(span) .and. u < knot(span + 1) .and. any(axis%b(0, &
                :) == 0.0_rk))) then
                call status%set(code = 1174, category = "parameterization", location = "evaluate", &
                    message = "The local derivative workspace is not representable.", &
                    suggestion = "Rescale the parameter domain.", severity = debug_error)
            end if
        end subroutine axis_derivatives
    end subroutine geometry_derivative
end module forcad_core_splines
