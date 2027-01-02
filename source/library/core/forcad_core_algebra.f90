! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Scale-safe vector and matrix operations, tensor products and dense solvers.
!! Real-valued operations use the working precision selected by the Core.
module forcad_core_algebra

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_quiet_nan, ieee_value

    use forcad_core_kinds, only: rk

    implicit none(type, external)
    private

    public :: add_scaled_term, det, equilibrate_field_row, eye, frame_cross, jacobian_frame, kron, &
        minimum_constraint_correction, repelem, scaled_difference, scaled_measure, scaled_norm, scaled_product, solve, &
        solve_least_squares_qr, solve_spd_banded, sparse_left_matmul, structural_nonzero, two_sum, unique, &
        weighted_tangent_measure

    type :: algebra_operations
    contains

        procedure, nopass :: cross => frame_cross
        procedure, nopass :: determinant => det
        procedure, nopass :: dyad
        procedure, nopass :: identity => eye
        procedure, nopass :: inverse => inv
        procedure, private, nopass :: kron_vectors
        procedure, private, nopass :: kron_vector_matrix
        procedure, private, nopass :: kron_matrices
        procedure, private, nopass :: kron_three_vectors
        generic :: kron => kron_vectors, kron_vector_matrix, kron_matrices, kron_three_vectors
        procedure, nopass :: kron_eye
        procedure, nopass :: repelem
        procedure, nopass :: scaled_norm
        procedure, nopass :: scaled_product
        procedure, nopass :: solve
        procedure, nopass :: solve_least_squares_qr
        procedure, nopass :: solve_spd_banded
        procedure, nopass :: sparse_left_matmul
        procedure, private, nopass :: unique_integer
        procedure, private, nopass :: unique_real
        generic :: unique => unique_integer, unique_real
    end type algebra_operations

    type(algebra_operations), parameter, public :: algebra = algebra_operations()

    !> Return stable unique integer or real values in first-occurrence order.
    interface unique
        module procedure unique_integer
        module procedure unique_real
    end interface unique

    !> Compute supported Kronecker products without calling `matmul`.
    !!
    !! Overloads cover vector-vector, vector-matrix, and a three-factor tensor
    !! product. Their flattening order is consistent with ForCAD control nets.
    interface kron
        module procedure kron_vectors
        module procedure kron_vector_matrix, kron_matrices
        module procedure kron_three_vectors
    end interface kron

contains

    pure function frame_cross(a, b) result(c)
        real(rk), intent(in) :: a(3), b(3)
        real(rk) :: c(3)

        c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
    end function frame_cross

    !> Euclidean norm without squaring the original scale.
    pure function scaled_norm(vector) result(value)
        real(rk), intent(in) :: vector(:)
        real(rk) :: value, largest

        value = 0.0_rk
        if (size(vector) == 0) return
        largest = maxval(abs(vector))
        if (largest > 0.0_rk) value = largest * sqrt(sum((vector / largest)**2))
    end function scaled_norm

    !> Multiply short scale factors without intermediate overflow or underflow.
    pure function scaled_product(values) result(value)
        real(rk), intent(in) :: values(:)
        real(rk), parameter :: lower = sqrt(sqrt(sqrt(tiny(1.0_rk))))
        real(rk), parameter :: upper = sqrt(sqrt(sqrt(0.5_rk * huge(1.0_rk))))
        real(rk) :: value
        ! Up to eight factors inside these bounds need no exponent scaling.
        if (size(values) <= 8 .and. all(abs(values) >= lower .and. abs(values) <= upper)) then
            value = product(values)
        else if (all(ieee_is_finite(values))) then
            value = scale(product(fraction(values)), sum(exponent(values)))
        else
            value = product(values)
        end if
    end function scaled_product

    !> FastTwoSum with its larger-magnitude operand first.
    pure subroutine two_sum(a, b, total, remainder)
        real(rk), intent(in) :: a, b
        real(rk), intent(out) :: total, remainder
        total = a + b
        if (abs(a) >= abs(b)) then
            remainder = b - (total - a)
        else
            remainder = a - (total - b)
        end if
    end subroutine two_sum

    !> Represent b-a as difference*radix**power without overflowing subtraction.
    pure elemental subroutine scaled_difference(a, b, difference, power)
        real(rk), intent(in) :: a, b
        real(rk), intent(out) :: difference
        integer, intent(out) :: power
        power = max(exponent(a), exponent(b))
        difference = scale(b, -power) - scale(a, -power)
    end subroutine scaled_difference

    !> Insert a signed term into a nonoverlapping expansion, smallest parts first.
    pure subroutine add_scaled_term(term, shift, parts, powers, n)
        real(rk), intent(in) :: term
        integer, intent(in) :: shift
        real(rk), intent(inout) :: parts(:)
        integer, intent(inout) :: powers(:), n
        real(rk) :: carry, hi, lo, total, tail
        integer :: carry_power, eh, el, i, nlow

        if (term == 0.0_rk) return
        carry = fraction(term)
        carry_power = shift + exponent(term)
        nlow = 0
        do i = 1, n
            hi = carry
            eh = carry_power
            lo = parts(i)
            el = powers(i)
            if (el > eh .or. hi == 0.0_rk) then
                hi = parts(i)
                eh = powers(i)
                lo = carry
                el = carry_power
            end if
            if (lo /= 0.0_rk .and. eh - el <= digits(lo) + 1) then
                call two_sum(hi, scale(lo, el - eh), total, tail)
                lo = fraction(tail)
                el = eh + exponent(tail)
                hi = fraction(total)
                eh = eh + exponent(total)
            end if
            if (lo /= 0.0_rk) then
                nlow = nlow + 1
                parts(nlow) = lo
                powers(nlow) = el
            end if
            carry = hi
            carry_power = eh
        end do
        n = nlow
        if (carry == 0.0_rk) return
        n = n + 1
        parts(n) = carry
        powers(n) = carry_power
    end subroutine add_scaled_term

    !> Orthonormal tangents and the factors J = Q R diag(scales).
    pure subroutine tangent_qr(jacobian, frame, r, scales, valid)
        real(rk), intent(in) :: jacobian(:, :)
        real(rk), intent(out) :: frame(:, :), r(3, 3), scales(3)
        logical, intent(out) :: valid
        integer :: ndim, ncoord, d, i, pass
        real(rk) :: coefficient, length_

        frame = 0.0_rk
        valid = .false.
        ndim = size(jacobian, 2)
        ncoord = size(jacobian, 1)
        if (ndim < 1 .or. ndim > 3 .or. ncoord < ndim) return
        if (any(shape(frame) /= shape(jacobian)) .or. any(.not. ieee_is_finite(jacobian))) return
        r = 0.0_rk
        do d = 1, ndim
            scales(d) = maxval(abs(jacobian(:, d)))
            if (.not. ieee_is_finite(scales(d)) .or. scales(d) <= 0.0_rk) return
            frame(:, d) = jacobian(:, d) / scales(d)
            do pass = 1, 2
                do i = 1, d - 1
                    coefficient = dot_product(frame(:, i), frame(:, d))
                    r(i, d) = r(i, d) + coefficient
                    frame(:, d) = frame(:, d) - coefficient * frame(:, i)
                end do
            end do
            length_ = scaled_norm(frame(:, d))
            if (length_ <= 64.0_rk * epsilon(1.0_rk)) return
            r(d, d) = length_
            frame(:, d) = frame(:, d) / length_
        end do
        valid = .true.
    end subroutine tangent_qr

    !> A positive quadrature measure, or zero when its magnitude cannot be represented.
    pure elemental real(rk) function scaled_measure(mantissa, power) result(measure)
        real(rk), intent(in) :: mantissa
        integer, intent(in) :: power
        measure = 0.0_rk
        if (power + exponent(mantissa) <= maxexponent(measure)) measure = scale(mantissa, power)
    end function scaled_measure

    !> Combine the factored native weight with sqrt(det(J^T J)) before rounding.
    pure real(rk) function weighted_tangent_measure(jacobian, weight, power) result(measure)
        real(rk), intent(in) :: jacobian(:, :), weight
        integer, intent(in) :: power
        real(rk) :: frame(size(jacobian, 1), size(jacobian, 2)), r(3, 3), scales(3), factors(7)
        integer :: n, d
        logical :: valid

        call tangent_qr(jacobian, frame, r, scales, valid)
        measure = 0.0_rk
        if (.not. valid) return
        n = size(jacobian, 2)
        factors(:2 * n + 1) = [weight, scales(:n), (r(d, d), d = 1, n)]
        measure = scaled_measure(product(fraction(factors(:2 * n + 1))), power + sum(exponent(factors(:2 * n + 1))))
    end function weighted_tangent_measure

    !> Contravariant frame J*(J^T*J)^(-1), without forming the Gram matrix.
    !! Column-scaled, reorthogonalized QR for up to three parametric directions.
    pure subroutine jacobian_frame(jacobian, contravariant, measure, inverted, valid, q)
        real(rk), intent(in) :: jacobian(:, :)
        real(rk), intent(out) :: contravariant(:, :), measure
        logical, intent(out) :: inverted, valid
        real(rk), intent(out), optional :: q(:, :) !! Orthonormal tangent frame from the same QR factorization.
        real(rk) :: r(3, 3), scales(3), z(3), factors(6), coefficient
        integer :: ndim, ncoord, d, i

        ndim = size(jacobian, 2)
        ncoord = size(jacobian, 1)
        measure = 0.0_rk
        inverted = .false.
        call tangent_qr(jacobian, contravariant, r, scales, valid)
        if (.not. valid) return
        if (present(q)) q = contravariant
        if (ncoord == ndim) then
            select case (ndim)
            case (1)
                inverted = contravariant(1, 1) < 0.0_rk
            case (2)
                inverted = contravariant(1, 1) * contravariant(2, 2) - contravariant(2, 1) * contravariant(1, &
                    2) < 0.0_rk
            case default
                inverted = det(contravariant) < 0.0_rk
            end select
        end if
        ! R^T z=e_d gives z(1:d-1)=0, so earlier Q columns may be overwritten.
        do d = 1, ndim
            z = 0.0_rk
            do i = 1, ndim
                coefficient = 0.0_rk
                if (i == d) coefficient = 1.0_rk
                if (i > 1) coefficient = coefficient - dot_product(r(1:i - 1, i), z(1:i - 1))
                z(i) = coefficient / r(i, i)
            end do
            do i = 1, ncoord
                contravariant(i, d) = dot_product(contravariant(i, d:ndim), z(d:ndim)) / scales(d)
            end do
        end do
        factors(:ndim) = scales(:ndim)
        do d = 1, ndim
            factors(ndim + d) = r(d, d)
        end do
        measure = scaled_product(factors(:2 * ndim))
        valid = all(ieee_is_finite(contravariant)) .and. ieee_is_finite(measure) .and. measure > 0.0_rk
    end subroutine jacobian_frame

    !> Form (A*w)/max(abs(A*w)) with a common radix exponent before checking partition of unity.
    pure subroutine equilibrate_field_row(val, weights, valid, shift)
        real(rk), intent(inout) :: val(:)
        real(rk), intent(in) :: weights(:)
        logical, intent(out) :: valid
        integer, optional, intent(in) :: shift(:)
        integer :: k, largest, power(size(val))
        real(rk) :: product_fraction, magnitude

        valid = all(ieee_is_finite(val))
        if (.not. valid .or. size(val) == 0) return
        power = -huge(1)
        do k = 1, size(val)
            if (val(k) == 0.0_rk) cycle
            product_fraction = fraction(val(k)) * fraction(weights(k))
            power(k) = exponent(val(k)) + exponent(weights(k)) + exponent(product_fraction)
            if (present(shift)) power(k) = power(k) + shift(k)
            val(k) = fraction(product_fraction)
        end do
        largest = maxval(power)
        if (largest == -huge(1)) return
        magnitude = maxval(abs(val), mask = power == largest)
        do k = 1, size(val)
            if (val(k) == 0.0_rk) cycle
            val(k) = scale(val(k) / magnitude, power(k) - largest)
            if (val(k) == 0.0_rk) valid = .false.
        end do
        valid = valid .and. abs(sum(val)) <= sqrt(epsilon(1.0_rk)) * sum(abs(val))
    end subroutine equilibrate_field_row

    !> Test exact structural nonzero status for sparse/refinement coefficients.
    !! Returns false only for positive or negative floating-point zero. Every
    !! finite nonzero value, infinity, and NaN is structural; no tolerance is
    !! applied. Keeping NaNs structural allows invalid arithmetic to propagate.
    pure elemental logical function structural_nonzero(x) result(nonzero)
        real(rk), intent(in) :: x

        nonzero = x < 0.0_rk .or. x > 0.0_rk .or. ieee_is_nan(x)
    end function structural_nonzero

    !> Minimum-norm least-squares correction in the row space. Optional
    !! flags identify dependent equations in their original input order.
    logical function minimum_constraint_correction(matrix, rhs, tolerance, correction, dependent) result(solved)
        real(rk), intent(in), contiguous :: matrix(:, :), rhs(:, :)
        real(rk), intent(in) :: tolerance
        real(rk), allocatable, intent(out) :: correction(:, :)
        logical, optional, intent(out) :: dependent(:)
        real(rk), allocatable :: basis(:, :), row(:), reduced(:, :), solution(:, :)
        real(rk) :: norm, threshold
        integer :: i, j, pass, rank, nrows, ncontrols, status

        solved = .false.
        nrows = size(matrix, 1)
        ncontrols = size(matrix, 2)
        if (present(dependent)) then
            if (size(dependent) /= nrows) return
            dependent = .true.
        end if
        allocate(basis(ncontrols, min(nrows, ncontrols)), stat = status)
        if (status /= 0) return
        allocate(row(ncontrols), stat = status)
        if (status /= 0) return
        threshold = tolerance * maxval(abs(matrix))
        rank = 0
        do i = 1, nrows
            row = matrix(i, :)
            do pass = 1, 2
                do j = 1, rank
                    row = row - dot_product(row, basis(:, j)) * basis(:, j)
                end do
            end do
            norm = norm2(row)
            if (norm <= threshold) cycle
            if (present(dependent)) dependent(i) = .false.
            rank = rank + 1
            basis(:, rank) = row / norm
            if (rank == ncontrols) exit
        end do
        if (rank == 0 .or. all(rhs == 0.0_rk)) then
            allocate(correction(ncontrols, size(rhs, 2)), source = 0.0_rk, stat = status)
            solved = status == 0
            return
        end if
        reduced = matmul(matrix, basis(:, :rank))
        solution = solve_least_squares_qr(reduced, rhs)
        if (size(solution, 1) /= rank) return
        correction = matmul(basis(:, :rank), solution)
        solved = all(ieee_is_finite(correction))
    end function minimum_constraint_correction

    !> Solve an overdetermined full-rank least-squares problem by pivoted QR.
    !!
    !! For \(A\in\mathbb R^{m\times n}\), \(m\ge n\), and one or more
    !! right-hand sides, Householder transformations with column pivoting form
    !!
    !! \[
    !! A P = Q R,\qquad
    !! X=P R^{-1}Q_1^T B.
    !! \]
    !!
    !! Columns are pivoted by recomputed trailing two-norms. Recomputing rather
    !! than downdating the norms costs additional work but avoids accumulated
    !! downdate error in this fallback path. The matrix and right-hand side are
    !! independently multiplied by exact radix powers before factorization;
    !! the solution scale is restored afterward. A diagonal of \(R\) not
    !! exceeding
    !! `64*max(m,n)*epsilon(rk)*max(initial column norm)` is classified as
    !! numerically rank deficient. Invalid shapes, nonfinite inputs, rank
    !! deficiency, or a nonfinite result return `X(0,0)`.
    !!
    !! This routine is intended as the accuracy fallback after a structured
    !! normal-equation solve fails. Its storage is \(O(mn+m\,n_{rhs})\), and
    !! it deliberately returns no arbitrary solution for a rank-deficient
    !! design.
    !!
    !! **References:** LAPACK `DGELS` uses QR for overdetermined full-rank
    !! least squares; `DGEQP3` computes QR with column pivoting; `DGELSY`
    !! extends that factorization to rank-deficient minimum-norm problems.
    !! [DGELS](https://netlib.org/lapack/explore-html/d8/d83/group__gels_gaa65298f8ef218a625e40d0da3c95803c.html),
    !! [DGEQP3](https://netlib.org/lapack/explore-html/d0/dea/group__geqp3_gae96659507d789266660af28c617ef87f.html),
    !! [DGELSY](https://netlib.org/lapack/explore-html/dc/d8b/group__gelsy_ga6d1d46ead18df76e993cd4eda6dc1bbb.html).
    pure function solve_least_squares_qr(a, b) result(x)
        real(rk), intent(in), contiguous :: a(:, :)
            !! Design matrix `[m,n]` with `m>=n>=1`.
        real(rk), intent(in) :: b(:, :)
            !! Right-hand sides `[m,nrhs]`.
        real(rk), allocatable :: x(:, :)
        real(rk), allocatable :: awork(:, :), bwork(:, :), solution(:, :)
        real(rk), allocatable :: column_norm(:), householder(:)
        integer, allocatable :: permutation(:)
        real(rk) :: matrix_scale, rhs_scale, first_norm, rank_tol
        real(rk) :: column_value, vector_norm, alpha, projection, factor, swap_value
        integer :: m, n, nrhs, i, j, k, r, pivot
        integer :: matrix_exponent, rhs_exponent, recovery_exponent, swap_index

        m = size(a, 1)
        n = size(a, 2)
        nrhs = size(b, 2)
        if (m < n .or. n < 1 .or. nrhs < 1 .or. size(b, 1) /= m .or. .not. all(ieee_is_finite(a)) .or. &
            .not. all(ieee_is_finite(b))) then
            allocate(x(0, 0))
            return
        end if

        matrix_scale = maxval(abs(a))
        if (.not. ieee_is_finite(matrix_scale) .or. matrix_scale <= 0.0_rk) then
            allocate(x(0, 0))
            return
        end if
        matrix_exponent = exponent(matrix_scale)
        rhs_scale = maxval(abs(b))
        rhs_exponent = 0
        if (rhs_scale > 0.0_rk) rhs_exponent = exponent(rhs_scale)

        allocate(awork(m, n), bwork(m, nrhs))
        awork = scale(a, -matrix_exponent)
        bwork = scale(b, -rhs_exponent)
        allocate(column_norm(n), householder(m), permutation(n))
        do j = 1, n
            column_value = 0.0_rk
            do i = 1, m
                column_value = column_value + awork(i, j) * awork(i, j)
            end do
            column_norm(j) = sqrt(column_value)
            permutation(j) = j
        end do
        first_norm = maxval(column_norm)
        rank_tol = 64.0_rk * real(max(m, n), rk) * epsilon(1.0_rk) * first_norm

        do k = 1, n
            pivot = k
            do j = k + 1, n
                if (column_norm(j) > column_norm(pivot)) pivot = j
            end do
            if (.not. ieee_is_finite(column_norm(pivot)) .or. column_norm(pivot) <= rank_tol) then
                allocate(x(0, 0))
                return
            end if
            if (pivot /= k) then
                do i = 1, m
                    swap_value = awork(i, k)
                    awork(i, k) = awork(i, pivot)
                    awork(i, pivot) = swap_value
                end do
                swap_value = column_norm(k)
                column_norm(k) = column_norm(pivot)
                column_norm(pivot) = swap_value
                swap_index = permutation(k)
                permutation(k) = permutation(pivot)
                permutation(pivot) = swap_index
            end if

            vector_norm = 0.0_rk
            do i = k, m
                vector_norm = vector_norm + awork(i, k) * awork(i, k)
            end do
            vector_norm = sqrt(vector_norm)
            if (.not. ieee_is_finite(vector_norm) .or. vector_norm <= rank_tol) then
                allocate(x(0, 0))
                return
            end if
            alpha = -sign(vector_norm, awork(k, k))
            householder(k:m) = awork(k:m, k)
            householder(k) = householder(k) - alpha
            factor = 0.0_rk
            do i = k, m
                factor = factor + householder(i) * householder(i)
            end do
            if (.not. ieee_is_finite(factor) .or. factor <= 0.0_rk) then
                allocate(x(0, 0))
                return
            end if
            factor = 2.0_rk / factor

            do j = k, n
                projection = 0.0_rk
                do i = k, m
                    projection = projection + householder(i) * awork(i, j)
                end do
                projection = factor * projection
                do i = k, m
                    awork(i, j) = awork(i, j) - projection * householder(i)
                end do
            end do
            do r = 1, nrhs
                projection = 0.0_rk
                do i = k, m
                    projection = projection + householder(i) * bwork(i, r)
                end do
                projection = factor * projection
                do i = k, m
                    bwork(i, r) = bwork(i, r) - projection * householder(i)
                end do
            end do
            awork(k, k) = alpha
            if (k < m) awork(k + 1:m, k) = 0.0_rk

            do j = k + 1, n
                column_value = 0.0_rk
                do i = k + 1, m
                    column_value = column_value + awork(i, j) * awork(i, j)
                end do
                column_norm(j) = sqrt(column_value)
            end do
        end do

        allocate(solution(n, nrhs), source = 0.0_rk)
        do r = 1, nrhs
            do i = n, 1, -1
                projection = bwork(i, r)
                do j = i + 1, n
                    projection = projection - awork(i, j) * solution(j, r)
                end do
                if (abs(awork(i, i)) <= rank_tol) then
                    allocate(x(0, 0))
                    return
                end if
                solution(i, r) = projection / awork(i, i)
            end do
        end do

        recovery_exponent = rhs_exponent - matrix_exponent
        allocate(x(n, nrhs), source = 0.0_rk)
        do r = 1, nrhs
            do i = 1, n
                x(permutation(i), r) = scale(solution(i, r), recovery_exponent)
            end do
        end do
        if (.not. all(ieee_is_finite(x))) then
            deallocate(x)
            allocate(x(0, 0))
        end if
    end function solve_least_squares_qr

    !> Form the Kronecker product of two vectors.
    !!
    !! The result is ordered in blocks of `v`:
    !! `w((i-1)*size(v)+j)=u(i)*v(j)`.
    pure function kron_vectors(u, v) result(w)
        real(rk), intent(in), contiguous :: u(:)
            !! Left vector.
        real(rk), intent(in), contiguous :: v(:)
            !! Right vector, varying fastest in the result.
        real(rk) :: w(size(u) * size(v))
        !! Kronecker product of length `size(u)*size(v)`.
        integer :: n

        n = size(v)

        do concurrent (integer :: i = 1:size(u), j = 1:n)
            w((i - 1) * n + j) = u(i) * v(j)
        end do
    end function kron_vectors

    !> Form the Kronecker product of a vector and a matrix.
    !!
    !! Every row of `A` is scaled by each entry of `u`; the matrix columns are
    !! retained and the `A` row index varies fastest inside each `u` block.
    pure function kron_vector_matrix(u, a) result(b)
        real(rk), intent(in), contiguous :: u(:)
            !! Left vector of length `m`.
        real(rk), intent(in), contiguous :: a(:, :)
            !! Right matrix of shape `[r,c]`.
        real(rk) :: b(size(u) * size(a, 1), size(a, 2))
        !! Kronecker product of shape `[m*r,c]`.
        integer :: m, r, c

        m = size(u)
        r = size(a, 1)
        c = size(a, 2)

        do concurrent (integer :: i = 1:m, j = 1:r, k = 1:c)
            b((i - 1) * r + j, k) = u(i) * a(j, k)
        end do
    end function kron_vector_matrix

    !> Matrix Kronecker product, with the right factor varying fastest.
    pure function kron_matrices(a, b) result(c)
        real(rk), intent(in) :: a(:, :), b(:, :)
        real(rk) :: c(size(a, 1) * size(b, 1), size(a, 2) * size(b, 2))
        do concurrent (integer :: j = 1:size(a, 2), i = 1:size(a, 1), b_ = 1:size(b, 2), a_ = 1:size(b, 1))
            c(a_ + (i - 1) * size(b, 1), b_ + (j - 1) * size(b, 2)) = a(i, j) * b(a_, b_)
        end do
    end function kron_matrices

    !> Form a flattened three-vector tensor product.
    !!
    !! `w` varies fastest, followed by `v` and then `u`, matching the ordering
    !! used by the ForCAD tensor-product geometry modules.
    pure function kron_three_vectors(u, v, w) result(out)
        real(rk), intent(in), contiguous :: u(:)
            !! First tensor factor, varying slowest.
        real(rk), intent(in), contiguous :: v(:)
            !! Second tensor factor.
        real(rk), intent(in), contiguous :: w(:)
            !! Third tensor factor, varying fastest.
        real(rk) :: out(size(u) * size(v) * size(w))
        !! Flattened product `u(i)*v(j)*w(k)`.
        integer :: nv, nw

        nv = size(v)
        nw = size(w)

        do concurrent (integer :: i = 1:size(u), j = 1:nv, k = 1:nw)
            out(((i - 1) * nv + j - 1) * nw + k) = u(i) * v(j) * w(k)
        end do
    end function kron_three_vectors

    !> Expand a scalar operator independently over `ncoord` components.
    !!
    !! The result is the control-point-major representation of
    !! \(A\otimes I_{ncoord}\):
    !! `B((i-1)*ncoord+r,(j-1)*ncoord+r)=A(i,j)`. Nonpositive `ncoord` returns `B(0,0)`.
    pure function kron_eye(a, ncoord) result(b)
        real(rk), intent(in), contiguous :: a(:, :)
            !! Scalar operator `[m,n]`.
        integer, intent(in) :: ncoord
            !! Number of independent components.
        real(rk), allocatable :: b(:, :)

        if (ncoord <= 0) then
            allocate(b(0, 0))
            return
        end if

        allocate(b(size(a, 1) * ncoord, size(a, 2) * ncoord), source = 0.0_rk)
        do concurrent (integer :: r = 1:ncoord, i = 1:size(a, 1), j = 1:size(a, 2))
            b((i - 1) * ncoord + r, (j - 1) * ncoord + r) = a(i, j)
        end do
    end function kron_eye

    !> Compute `C=matmul(A,B)` by scanning structural nonzeros of `A`.
    !! Intended for local-support refinement maps, where A is structurally sparse
    !! but the existing API still needs a dense transformation matrix. NaN
    !! coefficients remain structural and therefore propagate rather than being
    !! silently dropped. Incompatible inner dimensions return `C(0,0)`.
    !! This is not a compressed sparse representation: every entry of dense
    !! `A` is inspected and exact zeros alone are skipped. For dimensions
    !! \(m\times k\) and \(k\times n\), work is
    !! \(O(mk+\operatorname{nnz}(A)n+mn)\), including the scan and result
    !! initialization. `A`, `B`, and the returned `C` all remain dense; result
    !! storage is \(O(mn)\).
    !!
    pure subroutine sparse_left_matmul(a, b, c)
        real(rk), intent(in), contiguous :: a(:, :)
            !! Left matrix, commonly a refinement transformation.
        real(rk), intent(in), contiguous :: b(:, :)
            !! Dense right-hand matrix.
        real(rk), allocatable, intent(out) :: c(:, :)
            !! Allocatable result of shape `[size(A,1),size(B,2)]`.
        real(rk) :: aik
        integer :: j, k, nrow, nmid, ncol

        if (size(a, 2) /= size(b, 1)) then
            allocate(c(0, 0))
            return
        end if

        nrow = size(a, 1)
        nmid = size(a, 2)
        ncol = size(b, 2)
        allocate(c(nrow, ncol))

        do concurrent (integer :: i = 1:nrow) local(aik, j, k)
            do j = 1, ncol
                c(i, j) = 0.0_rk
            end do
            do k = 1, nmid
                aik = a(i, k)
                if (structural_nonzero(aik)) then
                    do j = 1, ncol
                        c(i, j) = c(i, j) + aik * b(k, j)
                    end do
                end if
            end do
        end do
    end subroutine sparse_left_matmul

    !> Repeat each value according to a corresponding nonnegative count.
    !! Values retain input order. Shape mismatch or a negative count returns a
    !! zero-length array.
    pure function repelem(a, b) result(c)
        real(rk), intent(in), contiguous :: a(:)
            !! Values to repeat.
        integer, intent(in), contiguous :: b(:)
            !! Repetition counts with `size(b)==size(a)`.
        real(rk), allocatable :: c(:)
        integer :: i, l, n

        if (size(a) /= size(b) .or. any(b < 0)) then
            allocate(c(0))
            return
        end if

        allocate(c(sum(b)))
        l = 0
        do i = 1, size(a)
            n = b(i)
            if (n > 0) c(l + 1:l + n) = a(i)
            l = l + n
        end do
    end function repelem

    !> Return distinct integer values in stable first-occurrence order.
    !!
    !! Equality is exact. The implementation performs \(O(n^2)\) comparisons
    !! and uses \(O(n)\) temporary storage, so it is intended for short metadata
    !! and connectivity vectors rather than large unsorted datasets.
    pure function unique_integer(vec) result(output)
        integer, intent(in), contiguous :: vec(:)
            !! Input sequence; it is not sorted or modified.
        integer, allocatable :: output(:)
        !! Stable sequence of distinct values.
        integer, allocatable :: tmp(:)
        integer :: i, j, nunique
        logical :: found

        allocate(tmp(size(vec)))
        nunique = 0
        do i = 1, size(vec)
            found = .false.
            do j = 1, nunique
                if (vec(i) == tmp(j)) then
                    found = .true.
                    exit
                end if
            end do
            if (.not. found) then
                nunique = nunique + 1
                tmp(nunique) = vec(i)
            end if
        end do

        allocate(output(nunique))
        if (nunique > 0) output = tmp(:nunique)
    end function unique_integer

    !> Return numerically distinct real values in stable first-occurrence order.
    !!
    !! Two entries are treated as equal when their absolute difference is at
    !! most `32*epsilon(1.0_rk)*maxval(abs(vec))`. The comparison is therefore
    !! scale-relative but not transitive clustering. Complexity is \(O(n^2)\).
    pure function unique_real(vec) result(output)
        real(rk), intent(in), contiguous :: vec(:)
            !! Input sequence; an empty input returns an empty result.
        real(rk), allocatable :: output(:)
        !! Stable sequence of tolerance-distinct values.
        real(rk), allocatable :: tmp(:)
        integer :: i, j, nunique
        real(rk) :: tol
        logical :: found

        if (size(vec) == 0) then
            allocate(output(0))
            return
        end if

        allocate(tmp(size(vec)))
        tol = 32.0_rk * epsilon(1.0_rk) * maxval(abs(vec))
        nunique = 0
        do i = 1, size(vec)
            found = .false.
            do j = 1, nunique
                if (abs(vec(i) - tmp(j)) <= tol) then
                    found = .true.
                    exit
                end if
            end do
            if (.not. found) then
                nunique = nunique + 1
                tmp(nunique) = vec(i)
            end if
        end do

        allocate(output(nunique))
        if (nunique > 0) output = tmp(:nunique)
    end function unique_real

    !> Compute a small determinant or a surface-Jacobian area factor.
    !!
    !! Square matrices of order one through three return their determinant. A
    !! `3x2` matrix returns \(\sqrt{\det(A^T A)}\), the magnitude of the cross
    !! product of its columns. Other shapes return quiet NaN. Finite entries
    !! whose intermediate products do not overflow are a caller precondition;
    !! this low-level routine performs no numerical-range diagnostics.
    pure function det(a) result(deta)
        real(rk), intent(in) :: a(:, :)
        real(rk) :: deta

        deta = ieee_value(1.0_rk, ieee_quiet_nan)
        if (size(a, 1) == size(a, 2)) then
            select case (size(a, 1))
            case (1)
                deta = a(1, 1)
            case (2)
                deta = a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)
            case (3)
                deta = +a(1, 1) * (a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2)) - a(1, 2) * (a(2, 1) * a(3, 3) - a(2, &
                    3) * a(3, 1)) + a(1, 3) * (a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1))
            case default
                deta = ieee_value(1.0_rk, ieee_quiet_nan)
            end select
        else if (size(a, 1) == 3 .and. size(a, 2) == 2) then
            deta = sqrt((a(2, 1) * a(3, 2) - a(3, 1) * a(2, 2))**2 + (a(3, 1) * a(1, 2) - a(1, 1) * a(3, &
                2))**2 + (a(1, 1) * a(2, 2) - a(2, 1) * a(1, 2))**2)
        end if
    end function det

    !> Compute a small inverse or full-rank Moore-Penrose pseudoinverse.
    !!
    !! Let \(e\) be the model exponent of \(\max_{ij}|A_{ij}|\), and define the
    !! exact radix-power scaling
    !! \(s=\operatorname{radix}(A)^e\). Orders one through three use explicit
    !! formulas for \((A/s)^{-1}\); larger square matrices delegate to
    !! [[solve]] and are rescaled to the same representation. Because radix
    !! scaling introduces no rounding, the dimensionless reciprocal
    !! infinity-norm condition number
    !!
    !! \[
    !! r_\infty=
    !! \frac{1}{\|A/s\|_\infty\,\|(A/s)^{-1}\|_\infty}
    !! \]
    !!
    !! must be finite and greater than \(32\epsilon_{rk}\). Thus uniform
    !! nonzero scaling cannot change acceptance, while singular and
    !! numerically singular matrices return `A_inv(0,0)`.
    !!
    !! For a full-column-rank \(m\times n\) matrix with \(m>n\), the
    !! rectangular path computes the equivalent scaled form
    !! \(s^{-1}[(A/s)^T(A/s)]^{-1}(A/s)^T\). For full row rank with \(m<n\),
    !! it computes \(s^{-1}(A/s)^T[(A/s)(A/s)^T]^{-1}\). These are the
    !! Moore-Penrose inverse only under the stated rank assumptions and the
    !! condition test applied recursively to the normal matrix. Empty,
    !! nonfinite, or numerically rejected input returns `A_inv(0,0)`.
    !!
    !! @warning This routine is intended for geometry Jacobians, not general
    !! large least-squares problems. Normal equations square the condition
    !! number. Use a rank-revealing QR or singular-value decomposition for
    !! ill-conditioned rectangular problems.
    !! @endwarning
    !!
    !! **Reference:** R. Penrose, "A Generalized Inverse for Matrices,"
    !! *Proceedings of the Cambridge Philosophical Society* 51 (1955),
    !! 406--413.
    !! [doi:10.1017/S0305004100030401](https://doi.org/10.1017/S0305004100030401).
    !!
    !! **Numerical reference:** LAPACK `DGECON` defines the reciprocal
    !! condition number as
    !! \(1/(\|A\|\|A^{-1}\|)\):
    !! [Netlib LAPACK](https://netlib.org/lapack/explore-html/d4/daf/group__gecon_ga4f9b830e19e12c7f082ddb497a57af18.html).
    recursive pure function inv(a) result(a_inv)
        real(rk), intent(in), contiguous :: a(:, :)
        real(rk), allocatable :: a_inv(:, :)
        integer :: m, n, i, j, scale_exponent
        real(rk) :: deta, matrix_scale, matrix_norm, inverse_norm, row_norm, rcond
        real(rk) :: s11, s12, s13, s21, s22, s23, s31, s32, s33
        real(rk), allocatable :: a_transpose(:, :), normal_inv(:, :)

        m = size(a, 1)
        n = size(a, 2)
        if (m < 1 .or. n < 1) then
            allocate(a_inv(0, 0))
            return
        end if

        if (.not. all(ieee_is_finite(a))) then
            allocate(a_inv(0, 0))
            return
        end if
        matrix_scale = maxval(abs(a))
        if (.not. ieee_is_finite(matrix_scale) .or. matrix_scale <= 0.0_rk) then
            allocate(a_inv(0, 0))
            return
        end if
        scale_exponent = exponent(matrix_scale)

        if (m == n) then
            select case (m)
            case (1)
                allocate(a_inv(1, 1))
                a_inv(1, 1) = 1.0_rk / scale(a(1, 1), -scale_exponent)
            case (2)
                allocate(a_inv(m, n))
                s11 = scale(a(1, 1), -scale_exponent)
                s12 = scale(a(1, 2), -scale_exponent)
                s21 = scale(a(2, 1), -scale_exponent)
                s22 = scale(a(2, 2), -scale_exponent)
                deta = s11 * s22 - s12 * s21
                if (.not. ieee_is_finite(deta) .or. abs(deta) <= 0.0_rk) then
                    deallocate(a_inv)
                    allocate(a_inv(0, 0))
                    return
                end if
                a_inv(1, 1) = s22
                a_inv(1, 2) = -s12
                a_inv(2, 1) = -s21
                a_inv(2, 2) = s11
                a_inv = a_inv / deta
            case (3)
                allocate(a_inv(m, n))
                s11 = scale(a(1, 1), -scale_exponent)
                s12 = scale(a(1, 2), -scale_exponent)
                s13 = scale(a(1, 3), -scale_exponent)
                s21 = scale(a(2, 1), -scale_exponent)
                s22 = scale(a(2, 2), -scale_exponent)
                s23 = scale(a(2, 3), -scale_exponent)
                s31 = scale(a(3, 1), -scale_exponent)
                s32 = scale(a(3, 2), -scale_exponent)
                s33 = scale(a(3, 3), -scale_exponent)
                deta = s11 * (s22 * s33 - s23 * s32) - s12 * (s21 * s33 - s23 * s31) + s13 * (s21 * s32 - s22 * s31)
                if (.not. ieee_is_finite(deta) .or. abs(deta) <= 0.0_rk) then
                    deallocate(a_inv)
                    allocate(a_inv(0, 0))
                    return
                end if
                a_inv(1, 1) = s22 * s33 - s23 * s32
                a_inv(1, 2) = s13 * s32 - s12 * s33
                a_inv(1, 3) = s12 * s23 - s13 * s22
                a_inv(2, 1) = s23 * s31 - s21 * s33
                a_inv(2, 2) = s11 * s33 - s13 * s31
                a_inv(2, 3) = s13 * s21 - s11 * s23
                a_inv(3, 1) = s21 * s32 - s22 * s31
                a_inv(3, 2) = s12 * s31 - s11 * s32
                a_inv(3, 3) = s11 * s22 - s12 * s21
                a_inv = a_inv / deta
            case default
                a_inv = solve(a, eye(m))
                if (size(a_inv, 1) == 0) return
                a_inv = scale(a_inv, scale_exponent)
            end select

            if (.not. all(ieee_is_finite(a_inv))) then
                deallocate(a_inv)
                allocate(a_inv(0, 0))
                return
            end if

            matrix_norm = 0.0_rk
            inverse_norm = 0.0_rk
            do i = 1, m
                row_norm = 0.0_rk
                do j = 1, n
                    row_norm = row_norm + abs(scale(a(i, j), -scale_exponent))
                end do
                matrix_norm = max(matrix_norm, row_norm)

                row_norm = 0.0_rk
                do j = 1, n
                    row_norm = row_norm + abs(a_inv(i, j))
                end do
                inverse_norm = max(inverse_norm, row_norm)
            end do

            if (.not. ieee_is_finite(matrix_norm) .or. .not. ieee_is_finite(inverse_norm) .or. &
                matrix_norm <= 0.0_rk .or. inverse_norm <= 0.0_rk) then
                deallocate(a_inv)
                allocate(a_inv(0, 0))
                return
            end if

            rcond = (1.0_rk / inverse_norm) / matrix_norm
            if (.not. ieee_is_finite(rcond) .or. rcond <= 32.0_rk * epsilon(1.0_rk)) then
                deallocate(a_inv)
                allocate(a_inv(0, 0))
                return
            end if

            a_inv = scale(a_inv, -scale_exponent)
            if (.not. all(ieee_is_finite(a_inv))) then
                deallocate(a_inv)
                allocate(a_inv(0, 0))
                return
            end if
        else if (m > n) then
            allocate(a_transpose(n, m))
            do i = 1, m
                do j = 1, n
                    a_transpose(j, i) = scale(a(i, j), -scale_exponent)
                end do
            end do
            normal_inv = inv(matmul(a_transpose, transpose(a_transpose)))
            if (size(normal_inv, 1) == 0) then
                allocate(a_inv(0, 0))
                return
            end if
            a_inv = matmul(normal_inv, a_transpose)
            a_inv = scale(a_inv, -scale_exponent)
        else if (m < n) then
            allocate(a_transpose(n, m))
            do i = 1, m
                do j = 1, n
                    a_transpose(j, i) = scale(a(i, j), -scale_exponent)
                end do
            end do
            normal_inv = inv(matmul(transpose(a_transpose), a_transpose))
            if (size(normal_inv, 1) == 0) then
                allocate(a_inv(0, 0))
                return
            end if
            a_inv = matmul(a_transpose, normal_inv)
            a_inv = scale(a_inv, -scale_exponent)
        end if

        if (.not. all(ieee_is_finite(a_inv))) then
            deallocate(a_inv)
            allocate(a_inv(0, 0))
        end if
    end function inv

    !> Allocate an `n` by `n` identity matrix.
    pure function eye(n) result(i)
        integer, intent(in) :: n
            !! Nonnegative matrix order.
        real(rk), allocatable :: i(:, :)

        allocate(i(n, n), source = 0.0_rk)
        do concurrent (integer :: k = 1:n)
            i(k, k) = 1.0_rk
        end do
    end function eye

    !> Form the dyadic product of two real vectors.
    !!
    !! The allocated result has shape `[size(a),size(b)]` and entries
    !! \(c_{ij}=a_i b_j\).
    pure function dyad(a, b) result(c)
        real(rk), intent(in), contiguous :: a(:)
            !! Row-index factor.
        real(rk), intent(in), contiguous :: b(:)
            !! Column-index factor.
        real(rk), allocatable :: c(:, :)
        !! Allocated dyadic-product matrix.
        integer :: i, j

        allocate(c(size(a), size(b)))
        do j = 1, size(c, 2)
            do i = 1, size(c, 1)
                c(i, j) = a(i) * b(j)
            end do
        end do
    end function dyad

    !> Solve the square dense system \(AX=B\) for one or more right-hand sides.
    !!
    !! A matrix is classified as numerically symmetric when every compared
    !! pair satisfies the scale-invariant test
    !!
    !! \[
    !! |\widehat A_{ij}-\widehat A_{ji}|\le
    !! 32\,\epsilon_{rk},\qquad
    !! \widehat A=A/\operatorname{radix}(A)^e,
    !! \]
    !!
    !! That path first attempts unpivoted Cholesky using the lower triangle.
    !! Before accepting its solution, the full input matrix is checked with the
    !! componentwise backward-residual bound
    !!
    !! \[
    !! |(AX-B)_{ir}|\le 64n\epsilon_{rk}
    !! \left(|B_{ir}|+\sum_j|A_{ij}|\,|X_{jr}|\right).
    !! \]
    !!
    !! where \(e\) is the model exponent of the largest entry. Scaling by a
    !! radix power is exact. Cholesky and LU both solve
    !! \(\widehat A X=\widehat B\), with \(\widehat B=B/\operatorname{radix}(A)^e\),
    !! so their pivot decisions and arithmetic do not depend on the physical
    !! units of the system.
    !!
    !! If Cholesky encounters a nonpositive pivot, the residual check fails, or
    !! the symmetry test fails, LU factorization with partial pivoting solves
    !! the normalized general system. Shape mismatch, an exactly zero LU
    !! pivot, a nonfinite pivot, or a nonfinite solution returns `X(0,0)`. A
    !! small nonzero normalized pivot is accepted; its magnitude alone does not
    !! prove singularity.
    !!
    !! The routine is allocation-based and intended for small or medium dense
    !! systems. Work is \(O(n^3+n^2n_{rhs})\), and dense factor and solution
    !! storage is allocated internally. The routine does not estimate a
    !! condition number or perform iterative refinement.
    !! All entries of `A` and `B` must be finite.
    !!
    !! **Reference implementations:**
    !!
    !! - LAPACK `DPOSV`, symmetric positive-definite solution by Cholesky
    !!   factorization:
    !!   [Netlib LAPACK](https://netlib.org/lapack/explore-html/de/d6c/group__posv_ga4844053bd30fe88a17a7e08d93bbae4b.html).
    !! - LAPACK `DGESV`, general solution by LU factorization with partial
    !!   pivoting:
    !!   [Netlib LAPACK](https://netlib.org/lapack/explore-html/d8/da6/group__gesv_ga831ce6a40e7fd16295752d18aed2d541.html).
    pure function solve(a, b) result(x)
        real(rk), intent(in), contiguous :: a(:, :)
            !! Square coefficient matrix, shape `[n,n]`.
        real(rk), intent(in), contiguous :: b(:, :)
            !! Right-hand sides, shape `[n,nrhs]`.
        real(rk), allocatable :: x(:, :)

        integer :: n, m, i, j, p, r, scale_exponent
        real(rk) :: matrix_scale, sym_tol, residual, residual_scale, residual_tol
        logical :: symmetric, ok

        p = size(a, 1)
        n = size(a, 2)
        m = size(b, 2)

        if (p /= n .or. p /= size(b, 1) .or. n < 1) then
            allocate(x(0, 0))
            return
        end if

        if (.not. all(ieee_is_finite(a)) .or. .not. all(ieee_is_finite(b))) then
            allocate(x(0, 0))
            return
        end if
        matrix_scale = maxval(abs(a))
        if (matrix_scale <= 0.0_rk) then
            allocate(x(0, 0))
            return
        end if
        scale_exponent = exponent(matrix_scale)
        sym_tol = 32.0_rk * epsilon(1.0_rk)
        symmetric = .true.
        do i = 2, n
            do j = 1, i - 1
                if (abs(scale(a(i, j), -scale_exponent) - scale(a(j, i), -scale_exponent)) > sym_tol) then
                    symmetric = .false.
                    exit
                end if
            end do
            if (.not. symmetric) exit
        end do

        if (symmetric) then
            call solve_cholesky(a, b, scale_exponent, x, ok)
            if (ok) then
                residual_tol = 64.0_rk * real(n, rk) * epsilon(1.0_rk)
                do r = 1, m
                    do i = 1, n
                        residual = -scale(b(i, r), -scale_exponent)
                        residual_scale = abs(residual)
                        do j = 1, n
                            residual = residual + scale(a(i, j), -scale_exponent) * x(j, r)
                            residual_scale = residual_scale + abs(scale(a(i, j), -scale_exponent)) * abs(x(j, r))
                        end do
                        if (.not. ieee_is_finite(residual) .or. .not. ieee_is_finite(residual_scale) .or. &
                            abs(residual) > residual_tol * residual_scale) then
                            ok = .false.
                            exit
                        end if
                    end do
                    if (.not. ok) exit
                end do
                if (ok) return
            end if
        end if

        call solve_lu(a, b, scale_exponent, x)
        if (size(x, 1) > 0 .and. .not. all(ieee_is_finite(x))) then
            deallocate(x)
            allocate(x(0, 0))
        end if
    end function solve

    !> Solve a symmetric positive-definite band system by banded Cholesky factorization.
    !!
    !! `A_band(0,j)` is \(A_{jj}\), and `A_band(i-j,j)` stores the lower entry
    !! \(A_{ij}\) for `0<=i-j<=kd`; entries outside that symmetric band are
    !! assumed zero. Factorization costs \(O(n\,kd^2)\), and triangular solves
    !! cost \(O(n\,kd\,n_{rhs})\). Internal factor and solution storage is
    !! \(O(n(kd+1)+n\,n_{rhs})\), avoiding a dense \(n\times n\) matrix.
    !!
    !! Before factorization, the valid stored entries and right-hand sides are
    !! scaled by the exact radix power
    !! \(s=\operatorname{radix}(A)^e\), where \(e\) is the model exponent of
    !! the largest stored magnitude. The resulting factorization
    !! \((A/s)=LL^T\) has the same solution because it solves
    !! \((A/s)X=B/s\). A normalized Cholesky pivot not greater than
    !! \(32\epsilon_{rk}\max_{ij}|A_{ij}/s|\), or a nonfinite pivot, returns
    !! `X(0,0)`. Consequently, positive uniform rescaling cannot change the
    !! numerical-definiteness decision. The routine does not estimate a
    !! condition number. Right-hand-side entries must be finite.
    !!
    !! **Reference implementation:** LAPACK `DPBTRF` factors symmetric
    !! positive-definite band matrices and reports a failed positive-definite
    !! leading principal minor:
    !! [Netlib LAPACK](https://netlib.org/lapack/explore-html/dc/d58/group__pbtrf_gafd2c3ba375ecee6dba1fba62696993e0.html).
    !!
    pure function solve_spd_banded(a_band, b) result(x)
        real(rk), intent(in), contiguous :: a_band(0:, :)
            !! Lower symmetric band storage, lower bound zero in dimension 1.
        real(rk), intent(in), contiguous :: b(:, :)
            !! Right-hand sides, shape `[n,nrhs]`.
        real(rk), allocatable :: x(:, :)
        real(rk), allocatable :: l(:, :)
        integer :: kd, n, m, i, j, k, r, k0, i1, scale_exponent
        real(rk) :: acc, matrix_scale, pivot_tol

        kd = size(a_band, 1) - 1
        n = size(a_band, 2)
        m = size(b, 2)
        if (size(b, 1) /= n .or. n < 1 .or. kd < 0) then
            allocate(x(0, 0))
            return
        end if

        matrix_scale = 0.0_rk
        do j = 1, n
            do i = 0, min(kd, n - j)
                if (.not. ieee_is_finite(a_band(i, j))) then
                    allocate(x(0, 0))
                    return
                end if
                matrix_scale = max(matrix_scale, abs(a_band(i, j)))
            end do
        end do
        if (matrix_scale <= 0.0_rk .or. .not. all(ieee_is_finite(b))) then
            allocate(x(0, 0))
            return
        end if
        scale_exponent = exponent(matrix_scale)
        pivot_tol = 32.0_rk * epsilon(1.0_rk) * scale(matrix_scale, -scale_exponent)

        allocate(l(0:kd, n), x(n, m), source = 0.0_rk)
        x = scale(b, -scale_exponent)

        do j = 1, n
            acc = scale(a_band(0, j), -scale_exponent)
            k0 = max(1, j - kd)
            do k = k0, j - 1
                acc = acc - l(j - k, k) * l(j - k, k)
            end do
            if (.not. ieee_is_finite(acc) .or. acc <= pivot_tol) then
                deallocate(x)
                allocate(x(0, 0))
                return
            end if
            l(0, j) = sqrt(acc)

            do i = j + 1, min(n, j + kd)
                acc = scale(a_band(i - j, j), -scale_exponent)
                k0 = max(1, max(j - kd, i - kd))
                do k = k0, j - 1
                    acc = acc - l(i - k, k) * l(j - k, k)
                end do
                l(i - j, j) = acc / l(0, j)
            end do
        end do

        do r = 1, m
            do i = 1, n
                acc = x(i, r)
                i1 = max(1, i - kd)
                do j = i1, i - 1
                    acc = acc - l(i - j, j) * x(j, r)
                end do
                x(i, r) = acc / l(0, i)
            end do

            do i = n, 1, -1
                acc = x(i, r)
                do j = i + 1, min(n, i + kd)
                    acc = acc - l(j - i, i) * x(j, r)
                end do
                x(i, r) = acc / l(0, i)
            end do
        end do

        if (.not. all(ieee_is_finite(x))) then
            deallocate(x)
            allocate(x(0, 0))
        end if
    end function solve_spd_banded

    !> Solve a dense symmetric positive-definite system by Cholesky factorization.
    !!
    !! This private path factors \(A=LL^T\) without pivoting, then performs
    !! forward and backward substitutions for every right-hand side. A
    !! normalized pivot not greater than
    !! \(32\epsilon_{rk}\max_{ij}|A_{ij}/s|\), or a nonfinite pivot, sets
    !! `ok=.false.`; `X` remains allocated but must not be used unless `ok` is
    !! true. Finite inputs are a caller precondition.
    !!
    !! **First published account:** Commandant Benoit, "Note sur une methode de
    !! resolution des equations normales provenant de l'application de la
    !! methode des moindres carres a un systeme d'equations lineaires en nombre
    !! inferieur a celui des inconnues -- Application de la methode a la
    !! resolution d'un systeme defini d'equations lineaires (procede du
    !! Commandant Cholesky)," *Bulletin Geodesique* 2 (1924), 67--77.
    !! [doi:10.1007/BF03031308](https://doi.org/10.1007/BF03031308).
    pure subroutine solve_cholesky(a, b, scale_exponent, x, ok)
        real(rk), intent(in), contiguous :: a(:, :)
            !! Symmetric coefficient matrix `[n,n]`.
        real(rk), intent(in), contiguous :: b(:, :)
            !! Right-hand sides `[n,nrhs]`.
        integer, intent(in) :: scale_exponent
            !! Radix-power exponent used to normalize `A` and `B`.
        real(rk), allocatable, intent(out) :: x(:, :)
            !! Solution matrix `[n,nrhs]` when `ok` is true.
        logical, intent(out) :: ok
            !! True only when all Cholesky pivots are positive.
        integer :: n, m, i, j, k
        real(rk), allocatable :: l(:, :)
        real(rk) :: acc, pivot_tol

        n = size(a, 2)
        m = size(b, 2)
        ok = .true.
        pivot_tol = 32.0_rk * epsilon(1.0_rk) * scale(maxval(abs(a)), -scale_exponent)
        allocate(l(n, n), x(n, m), source = 0.0_rk)
        x = scale(b, -scale_exponent)

        do i = 1, n
            do j = 1, i
                acc = scale(a(i, j), -scale_exponent)
                do k = 1, j - 1
                    acc = acc - l(i, k) * l(j, k)
                end do
                if (i == j) then
                    if (.not. ieee_is_finite(acc) .or. acc <= pivot_tol) then
                        ok = .false.
                        return
                    end if
                    l(i, j) = sqrt(acc)
                else
                    l(i, j) = acc / l(j, j)
                end if
            end do
        end do

        ! Forward substitution: L*X = B
        do j = 1, m
            do i = 1, n
                acc = x(i, j)
                do k = 1, i - 1
                    acc = acc - l(i, k) * x(k, j)
                end do
                x(i, j) = acc / l(i, i)
            end do
        end do

        ! Backward substitution: transpose(L)*X = X
        do j = 1, m
            do i = n, 1, -1
                acc = x(i, j)
                do k = i + 1, n
                    acc = acc - l(k, i) * x(k, j)
                end do
                x(i, j) = acc / l(i, i)
            end do
        end do
    end subroutine solve_cholesky

    !> Solve a dense square system by Gaussian elimination with partial pivoting.
    !!
    !! Row interchanges use the largest available absolute pivot in each
    !! column. Invalid shapes, an exactly zero pivot, or a nonfinite pivot
    !! returns `X(0,0)`. As in LAPACK `DGESV`, no fixed magnitude threshold is
    !! used to infer singularity: uniform rescaling therefore does not change
    !! whether a finite nonzero pivot is accepted. A very small pivot can still
    !! indicate severe ill-conditioning; this routine does not estimate the
    !! condition number. Finite right-hand-side entries are a caller
    !! precondition.
    !!
    !! **Reference:** J. von Neumann and H. H. Goldstine, "Numerical Inverting
    !! of Matrices of High Order," *Bulletin of the American Mathematical
    !! Society* 53 (1947), 1021--1099.
    !! [doi:10.1090/S0002-9904-1947-08909-6](https://doi.org/10.1090/S0002-9904-1947-08909-6).
    !!
    !! **Reference implementation:** LAPACK `DGESV`,
    !! [Netlib LAPACK](https://netlib.org/lapack/explore-html/d8/da6/group__gesv_ga831ce6a40e7fd16295752d18aed2d541.html).
    pure subroutine solve_lu(a, b, scale_exponent, x)
        real(rk), intent(in), contiguous :: a(:, :)
            !! Square coefficient matrix `[n,n]`.
        real(rk), intent(in), contiguous :: b(:, :)
            !! Right-hand sides `[n,nrhs]`.
        integer, intent(in) :: scale_exponent
            !! Radix-power exponent used to normalize `A` and `B`.
        real(rk), allocatable, intent(out) :: x(:, :)
            !! Solution matrix, or an empty matrix on failure.
        integer :: n, m, i, j, k, pivot
        real(rk), allocatable :: u(:, :)
        real(rk) :: factor, pivot_abs, candidate_abs, tmp, acc

        n = size(a, 2)
        m = size(b, 2)
        if (n < 1 .or. size(a, 1) /= n .or. size(b, 1) /= n) then
            allocate(x(0, 0))
            return
        end if
        allocate(u(n, n), x(n, m))
        u = scale(a, -scale_exponent)
        x = scale(b, -scale_exponent)

        do k = 1, n - 1
            pivot = k
            pivot_abs = abs(u(k, k))
            do i = k + 1, n
                candidate_abs = abs(u(i, k))
                if (candidate_abs > pivot_abs) then
                    pivot_abs = candidate_abs
                    pivot = i
                end if
            end do
            if (.not. ieee_is_finite(pivot_abs) .or. pivot_abs <= 0.0_rk) then
                deallocate(x)
                allocate(x(0, 0))
                return
            end if

            if (pivot /= k) then
                do j = k, n
                    tmp = u(k, j)
                    u(k, j) = u(pivot, j)
                    u(pivot, j) = tmp
                end do
                do j = 1, m
                    tmp = x(k, j)
                    x(k, j) = x(pivot, j)
                    x(pivot, j) = tmp
                end do
            end if

            do i = k + 1, n
                factor = u(i, k) / u(k, k)
                u(i, k) = 0.0_rk
                do j = k + 1, n
                    u(i, j) = u(i, j) - factor * u(k, j)
                end do
                do j = 1, m
                    x(i, j) = x(i, j) - factor * x(k, j)
                end do
            end do
        end do

        if (.not. ieee_is_finite(u(n, n)) .or. abs(u(n, n)) <= 0.0_rk) then
            deallocate(x)
            allocate(x(0, 0))
            return
        end if

        do j = 1, m
            do i = n, 1, -1
                acc = x(i, j)
                do k = i + 1, n
                    acc = acc - u(i, k) * x(k, j)
                end do
                x(i, j) = acc / u(i, i)
            end do
        end do
    end subroutine solve_lu
end module forcad_core_algebra
