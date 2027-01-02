! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Interpolate tensor-product boundaries using transfinite blending.
module forcad_core_fill

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug

    use forcad_core_controls, only: nonuniform_weights
    use forcad_core_diagnostics, only: construction_error, fill_count_error, fill_dimension_error, net_size_error, &
        unclamped_boundary
    use forcad_core_kinds, only: rk
    use forcad_core_knots, only: valid_knot_vector
    use forcad_core_splines, only: interval_ratio

    implicit none(type, external)
    private

    public :: transfinite_controls

    type, public :: fill_axis
        real(rk), allocatable :: knots(:)
        integer :: degree = 0
    end type fill_axis

    type, public :: fill_side
        type(fill_axis) :: basis(2)
        real(rk), allocatable :: points(:, :), weights(:)
    end type fill_side

contains

    !> Boolean-sum transfinite interpolation in homogeneous spline control space.
    !! Input sides are ordered min/max in each axis, with the remaining axes increasing.
    pure subroutine transfinite_controls(sides, basis, points, weights, err, detail)
        type(fill_side), intent(in) :: sides(:)
        type(fill_axis), intent(out) :: basis(:)
        real(rk), allocatable, intent(out) :: points(:, :), weights(:)
        character(:), allocatable, optional, intent(out) :: detail
        type(debug), intent(out) :: err
        real(rk), allocatable :: homogeneous(:, :), knots(:), origin(:), h(:), blend(:, :), accum(:)
        integer :: nc(3), stride(3), idx(3), dims(3), rank, ndim, nctrl, t(2), n, d, i, j, k, l, m, side, axis, p, id, &
            mask, pick, ref
        integer, parameter :: visit(6) = [1, 3, 2, 4, 5, 6]
        integer :: term, terms, choice(3, 26), node(0:2, 3), x, y, z
        real(rk) :: signs(26), coeff(0:2, 3)
        real(rk) :: gauge, anchor_weight, lo, hi, rel, w, geometry_scale, factor, span
        logical :: ready, polynomial
        character(5), parameter :: side_name(6) = [character(5) :: "U min", "U max", "V min", "V max", "W min", "W max"]

        if (present(detail)) detail = ""
        polynomial = .true.
        rank = size(basis)
        if ((rank /= 2 .and. rank /= 3) .or. size(sides) /= 2 * rank) then
            call fill_count_error(err, "fill", detail)
            return
        end if
        do side = 1, 2 * rank
            if (.not. allocated(sides(side)%points) .or. .not. allocated(sides(side)%weights)) then
                call construction_error(err, "fill", 1271, &
                    "A boundary is missing control coordinates or weight data.", &
                    "Supply control coordinates and weights for each side.", detail)
                return
            end if
            if (size(sides(side)%points, 1) == 0 .or. .not. all(ieee_is_finite(sides(side)%points)) .or. &
                .not. all(ieee_is_finite(sides(side)%weights)) .or. any(sides(side)%weights <= 0.0_rk)) then
                call construction_error(err, "fill", 1272, &
                    "Boundary coordinates must be finite and weights must be positive and finite.", &
                    "Replace nonfinite coordinates and use positive finite weights.", detail)
                return
            end if
            if (nonuniform_weights(sides(side)%weights)) polynomial = .false.
        end do
        ndim = size(sides(1)%points, 2)
        nc = 1
        dims = [1, 2, 3]
        do side = 1, 2 * rank
            axis = (side + 1) / 2
            t = pack(dims, dims /= axis)
            if (size(sides(side)%points, 2) /= ndim .or. ndim < rank) then
                call fill_dimension_error(err, "fill", detail)
                return
            end if
            do j = 1, rank - 1
                d = t(j)
                p = sides(side)%basis(j)%degree
                if (.not. allocated(sides(side)%basis(j)%knots)) then
                    call construction_error(err, "fill", 1273, "A boundary knot vector is missing.", &
                        "Provide a knot vector in every boundary direction.", detail)
                    return
                end if
                knots = sides(side)%basis(j)%knots
                n = size(knots) - p - 1
                if (p < 1 .or. n <= p) then
                    call construction_error(err, "fill", 1274, &
                        "The fill requires positive degrees and valid boundary bases.", &
                        "Choose a degree of at least one with more controls than the degree.", detail)
                    return
                end if
                if (.not. valid_knot_vector(knots, n, p)) then
                    call construction_error(err, "fill", 1275, "Invalid boundary knot vector.", &
                        "Check knot order, multiplicities and the active interval.", detail)
                    return
                end if
                lo = knots(p + 1)
                hi = knots(n + 1)
                if (any(knots(:p + 1) /= lo) .or. any(knots(n + 1:) /= hi) .or. hi <= lo) then
                    call unclamped_boundary(err, "fill", detail)
                    return
                end if
                knots = interval_ratio(lo, knots, lo, hi)
                if (.not. allocated(basis(d)%knots)) then
                    basis(d)%knots = knots
                    basis(d)%degree = p
                    nc(d) = n
                else
                    if (p /= basis(d)%degree .or. n /= nc(d)) then
                        call construction_error(err, "fill", 1276, &
                            "Corresponding boundary degrees or control counts differ.", &
                            "Match the degrees and control counts or use fill(match=.true.).", detail)
                        return
                    end if
                    span = minval(knots(2:) - knots(:size(knots) - 1), mask = knots(2:) > knots(:size(knots) - 1))
                    if (maxval(abs(knots - basis(d)%knots)) > 32 * epsilon(lo) * span) then
                        call construction_error(err, "fill", 1277, &
                            "The knot vectors of corresponding boundary directions differ.", &
                            "Align the knot vectors or use fill(match=.true.).", detail)
                        return
                    end if
                end if
            end do
        end do
        stride = 1
        nctrl = 1
        do d = 1, rank
            if (nctrl > huge(nctrl) / nc(d)) then
                call net_size_error(err, "fill", detail)
                return
            end if
            stride(d) = nctrl
            nctrl = nctrl * nc(d)
        end do
        do side = 1, 2 * rank
            n = nctrl / nc((side + 1) / 2)
            if (size(sides(side)%points, 1) /= n .or. (size(sides(side)%weights) /= 0 .and. &
                size(sides(side)%weights) /= n)) then
                call construction_error(err, "fill", 1278, &
                    "Control and weight counts do not match the boundary basis.", &
                    "Supply one point per basis function and one weight per point for rational sides.", detail)
                return
            end if
        end do
        origin = sides(1)%points(1, :)
        geometry_scale = 0.0_rk
        do side = 1, 2 * rank
            do j = 1, ndim
                geometry_scale = max(geometry_scale, maxval(abs(sides(side)%points(:, j) - origin(j))))
            end do
        end do
        rel = 256 * epsilon(lo)
        allocate(homogeneous(ndim + 1, nctrl), h(ndim + 1), accum(ndim + 1), blend(maxval(nc), 3))
        homogeneous = 0.0_rk
        do m = 1, 2 * rank
            side = visit(m)
            axis = (side + 1) / 2
            t = pack(dims, dims /= axis)
            k = merge(0, nc(axis) - 1, mod(side, 2) == 1) * stride(axis)
            gauge = 1.0_rk
            anchor_weight = 1.0_rk
            ready = m == 1
            if (ready .and. size(sides(side)%weights) > 0) anchor_weight = sides(side)%weights(1)
            do l = 1, 2
                do j = 1, size(sides(side)%points, 1)
                    id = 1 + k + mod(j - 1, nc(t(1))) * stride(t(1)) + (j - 1) / nc(t(1)) * stride(t(2))
                    w = 1.0_rk
                    if (size(sides(side)%weights) > 0) w = sides(side)%weights(j)
                    if (l == 1) then
                        if (ready) exit
                        if (homogeneous(ndim + 1, id) > 0.0_rk) then
                            gauge = homogeneous(ndim + 1, id)
                            anchor_weight = w
                            ready = .true.
                            exit
                        end if
                    else
                        h(ndim + 1) = scale(fraction(w) * fraction(gauge) / fraction(anchor_weight), &
                            exponent(w) + exponent(gauge) - exponent(anchor_weight))
                        if (.not. ieee_is_finite(h(ndim + 1)) .or. h(ndim + 1) <= 0.0_rk) then
                            call construction_error(err, "fill", 1279, &
                                "Boundary weights cannot be represented in a common positive gauge.", &
                                "Rescale the weights of each boundary without changing their ratios.", detail)
                            return
                        end if
                        h(:ndim) = (sides(side)%points(j, :) - origin) * h(ndim + 1)
                        if (homogeneous(ndim + 1, id) > 0.0_rk) then
                            if (abs(h(ndim + 1) - homogeneous(ndim + 1, id)) > rel * max(h(ndim + 1), &
                                homogeneous(ndim + 1, id))) then
                                call construction_error(err, "fill", 1282, &
                                    side_name(side) // &
                                    " has incompatible relative weights on a shared edge or corner.", &
                                    "Match weight ratios along the entire shared boundary.", detail)
                                return
                            end if
                            if (maxval(abs(sides(side)%points(j, :) - origin - homogeneous(:ndim, &
                                id) / homogeneous(ndim + 1, id))) > rel * geometry_scale) then
                                call construction_error(err, "fill", 1280, &
                                    side_name(side) // " has incompatible control points on a shared edge or corner.", &
                                    "Match the control points and orientation along the entire shared boundary.", &
                                    detail)
                                return
                            end if
                        else
                            homogeneous(:, id) = h
                        end if
                    end if
                end do
            end do
        end do
        do d = 1, rank
            p = basis(d)%degree
            do i = 1, nc(d)
                blend(i, d) = sum(basis(d)%knots(i + 1:i + p)) / p
            end do
        end do
        ! Each term uses the current coordinate (0), minimum (1) or maximum (2)
        ! on each axis. Keep the inclusion-exclusion order for reproducible sums.
        terms = 0
        choice = 0
        do mask = 1, 2**rank - 1
            do pick = 0, 2**rank - 1
                if (iand(pick, mask) /= pick) cycle
                terms = terms + 1
                signs(terms) = merge(1.0_rk, -1.0_rk, mod(popcnt(mask), 2) == 1)
                do d = 1, rank
                    if (btest(mask, d - 1)) choice(d, terms) = 1 + ibits(pick, d - 1, 1)
                end do
            end do
        end do
        node = 0
        node(2, :) = (nc - 1) * stride
        coeff = 1.0_rk
        do id = 1, nctrl
            if (homogeneous(ndim + 1, id) > 0.0_rk) cycle
            idx = mod((id - 1) / stride, nc) + 1
            node(0, :) = (idx - 1) * stride
            do d = 1, rank
                coeff(2, d) = blend(idx(d), d)
                coeff(1, d) = 1.0_rk - coeff(2, d)
            end do
            accum = 0.0_rk
            do term = 1, terms
                x = choice(1, term)
                y = choice(2, term)
                z = choice(3, term)
                ref = 1 + node(x, 1) + node(y, 2) + node(z, 3)
                factor = signs(term) * coeff(x, 1) * coeff(y, 2) * coeff(z, 3)
                accum = accum + factor * homogeneous(:, ref)
            end do
            if (polynomial) accum(ndim + 1) = 1.0_rk
            homogeneous(:, id) = accum
        end do
        weights = homogeneous(ndim + 1, :)
        if (minval(weights) <= 0.0_rk .or. .not. all(ieee_is_finite(homogeneous))) then
            call construction_error(err, "fill", 1281, &
                "The transfinite blend produced nonpositive weights or unrepresentable controls.", &
                "Check boundary orientation and reduce extreme differences in weights.", detail)
            return
        end if
        allocate(points(nctrl, ndim))
        do j = 1, ndim
            points(:, j) = origin(j) + homogeneous(j, :) / weights
        end do
    end subroutine transfinite_controls
end module forcad_core_fill
