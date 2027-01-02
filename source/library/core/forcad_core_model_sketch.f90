!> Planar and spatial sketch constraints in local coordinates. Eliminate signed coordinate
!! differences exactly, then solve only the remaining coupled dimensions.
module forcad_core_model_sketch

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error

    use forcad_core_algebra, only: minimum_constraint_correction, frame_cross
    use forcad_core_frames, only: coordinate_frame, plane_xy, plane_xz, plane_yz, plane_axes
    use forcad_core_kinds, only: rk, pi
    use forcad_core_topology, only: disjoint_set_map, disjoint_set_union

    implicit none(type, external)
    private

    public :: sketch_constraint, sketch_layout, sketch_report, solve_sketch, check_sketch, same_sketch

    real(rk), parameter :: sketch_tolerance = 128 * epsilon(1.0_rk)

    !> A and B select a directed segment. C and D select a second one.
    !! Driver indexes the dimensions of the sketch, starting at one.
    !!
    !! - `fix` holds A at its input coordinates. `x`, `y`, `z` set one
    !!   coordinate of A. `dx`, `dy`, `dz` set signed components of B−A.
    !! - `coincident` joins points. `horizontal`, `vertical`, `along_z`
    !!   align AB with local X, Y, Z respectively.
    !! - `distance` sets the positive length of AB. `equal` matches
    !!   lengths of AB and CD. `parallel` allows either direction.
    !! - `angle` measures from local X to AB or from AB to CD. It is
    !!   signed in XY and unsigned (0 to pi) in space. `perpendicular`
    !!   requires orthogonal directions, even for skew lines.
    !! - `distance_xy`, `distance_xz`, `distance_yz` measure projections.
    !!   `angle_xy`, `angle_xz`, `angle_yz` measure signed projected turns,
    !!   positive from the first named local axis toward the second.
    !! - `coplanar` places both lines in a common plane. `line_distance`
    !!   sets the positive shortest distance between nonparallel infinite
    !!   lines AB and CD. Use coplanar to bring skew lines together.
    type :: sketch_constraint
        character(16) :: kind = ""
        integer :: a = 0, b = 0, c = 0, d = 0, driver = 0
    end type sketch_constraint

    type :: sketch_layout
        type(sketch_constraint), allocatable :: rules(:)
        logical, allocatable :: angular(:)
        integer :: ndim = 2
        logical :: closed = .false.
    end type sketch_layout

    type :: sketch_report
        integer :: free = 0
        integer, allocatable :: redundant(:)
    end type sketch_report

contains

    function identify(i, rule) result(label)
        integer, intent(in) :: i
        type(sketch_constraint), intent(in) :: rule
        character(:), allocatable :: label
        character(24) :: index

        write(index, "(i0)") i
        label = "Constraint " // trim(index) // " (" // trim(rule%kind) // ") - "
    end function identify

    pure integer function projection(kind) result(plane)
        character(*), intent(in) :: kind
        select case (kind)
        case ("distance_xy", "angle_xy")
            plane = plane_xy
        case ("distance_xz", "angle_xz")
            plane = plane_xz
        case ("distance_yz", "angle_yz")
            plane = plane_yz
        case default
            plane = 0
        end select
    end function projection

    ! Called once at definition time and again when decoding a design.
    subroutine check_sketch(layout, n, drivers, error)
        type(sketch_layout), intent(inout) :: layout
        integer, intent(in) :: n, drivers
        character(:), allocatable, intent(out) :: error
        logical, allocatable :: used(:)
        logical :: driven, angle
        integer :: i, j, indices(4), arity

        error = "Supply one local XY or XYZ vertex per row."
        if (layout%ndim /= 2 .and. layout%ndim /= 3) return
        error = "Use at least two vertices or three for a closed profile."
        if (n < 2 .or. (layout%closed .and. n < 3)) return
        error = "The sketch exceeds the supported vertex count."
        if (n > (huge(n) - mod(huge(n), 3)) / 3 - 1) return
        if (drivers > huge(n) - layout%ndim * n) return
        error = "Supply one or more sketch constraints."
        if (size(layout%rules) == 0) return
        error = "Check the number of driving dimensions."
        if (drivers < 0 .or. drivers > size(layout%rules)) return
        allocate(used(drivers), layout%angular(drivers), source = .false.)
        do i = 1, size(layout%rules)
            associate (r => layout%rules(i))
                if (layout%ndim == 2) then
                    if (projection(r%kind) > plane_xy .or. r%kind == "z" .or. r%kind == "dz" .or. &
                        r%kind == "along_z" .or. r%kind == "coplanar" .or. r%kind == "line_distance") then
                        error = identify(i, r) // "Supply XYZ points for this spatial constraint."
                        return
                    end if
                end if
                angle = index(r%kind, "angle") == 1
                driven = .false.
                select case (r%kind)
                case ("fix")
                    arity = 1
                case ("x", "y", "z")
                    arity = 1
                    driven = .true.
                case ("horizontal", "vertical", "along_z", "coincident")
                    arity = 2
                case ("dx", "dy", "dz", "distance", "angle", "distance_xy", "distance_xz", "distance_yz", "angle_xy", &
                    "angle_xz", "angle_yz")
                    arity = 2
                    if (angle .and. r%c /= 0) arity = 4
                    driven = .true.
                case ("parallel", "perpendicular", "equal", "coplanar", "line_distance")
                    arity = 4
                    driven = r%kind == "line_distance"
                case default
                    error = identify(i, r) // "Unknown sketch constraint."
                    return
                end select
                indices = [r%a, r%b, r%c, r%d]
                if (any(indices(:arity) < 1) .or. any(indices(:arity) > n) .or. any(indices(arity + 1:) /= 0) .or. &
                    (arity >= 2 .and. r%a == r%b) .or. (arity == 4 .and. r%c == r%d)) then
                    error = identify(i, r) // "Check the vertex indices."
                    return
                end if
                j = r%driver
                if (driven) then
                    if (j < 1 .or. j > drivers) then
                        error = identify(i, r) // "Select a driving dimension."
                        return
                    end if
                    if (used(j) .and. (layout%angular(j) .neqv. angle)) then
                        error = identify(i, r) // "Use separate angle and length dimensions."
                        return
                    end if
                    used(j) = .true.
                    layout%angular(j) = angle
                else if (j /= 0) then
                    error = identify(i, r) // "This constraint does not take a dimension."
                    return
                end if
            end associate
        end do
        error = ""
        if (.not. all(used)) error = "Remove unused sketch dimensions."
    end subroutine check_sketch

    logical function same_sketch(a, b) result(same)
        type(sketch_layout), intent(in) :: a, b
        integer :: i

        same = .false.
        if (a%ndim /= b%ndim .or. (a%closed .neqv. b%closed)) return
        if (size(a%rules) /= size(b%rules)) return
        do i = 1, size(a%rules)
            associate (x => a%rules(i), y => b%rules(i))
                if (x%kind /= y%kind .or. x%a /= y%a .or. x%b /= y%b .or. x%c /= y%c .or. x%d /= y%d .or. &
                    x%driver /= y%driver) return
            end associate
        end do
        same = .true.
    end function same_sketch

    ! The forest records x(i) = x(parent(i)) + shift(i). Coordinate zero
    ! is the fixed origin. Path compression keeps long dimension chains cheap.
    subroutine root_of(i, parent, shift, root)
        integer, intent(in) :: i
        integer, intent(inout) :: parent(0:)
        real(rk), intent(inout) :: shift(0:)
        integer, intent(out) :: root
        integer :: next
        real(rk) :: distance

        root = i
        distance = 0
        do while (parent(root) /= root)
            next = parent(root)
            shift(root) = shift(root) + shift(next)
            parent(root) = parent(next)
            distance = distance + shift(root)
            root = parent(root)
        end do
        parent(i) = root
        shift(i) = distance
    end subroutine root_of

    ! Keep the constraint index in the local detail. Do not copy expressions into a diagnostic.
    subroutine sketch_error(error, diagnostic, code, message, suggestion, context)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        integer, intent(in) :: code
        character(*), intent(in) :: message, suggestion
        character(*), optional, intent(in) :: context

        error = message
        if (present(context)) error = context // message
        if (present(diagnostic)) call diagnostic%set(code = code, category = "design", location = "solve_sketch", &
            message = message, suggestion = suggestion, severity = debug_error)
    end subroutine sketch_error

    subroutine solve_sketch(layout, n, x, xyz, report, error, diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(sketch_layout), intent(in) :: layout
        integer, intent(in) :: n
        real(rk), intent(in) :: x(:)
        real(rk), allocatable, intent(out) :: xyz(:)
        type(sketch_report), intent(out) :: report
        character(:), allocatable, intent(out) :: error
        real(rk), allocatable :: shift(:), values(:), seed(:), drivers(:)
        integer, allocatable :: parent(:), members(:), nonlinear(:)
        logical, allocatable :: redundant(:)
        integer :: i, j, k, m, a, b, root, before, ndim
        real(rk) :: scale, target

        error = ""
        ndim = layout%ndim
        m = ndim * n
        drivers = x(m + 1:)
        scale = max(maxval(abs(x(:m))), maxval(abs(drivers), mask = .not. layout%angular))
        if (scale == 0) scale = 1
        ! A radix power keeps exact offsets intact far from the origin.
        scale = set_exponent(1.0_rk, exponent(scale))
        seed = x(:m) / scale
        where (.not. layout%angular) drivers = drivers / scale
        allocate(parent(0:m), shift(0:m), values(0:m), members(0:m))
        parent = [(i, i = 0, m)]
        shift = 0
        allocate(redundant(size(layout%rules)), source = .false.)
        allocate(nonlinear(size(layout%rules)))
        k = 0
        report%free = m
        do i = 1, size(layout%rules)
            associate (r => layout%rules(i))
                a = ndim * (r%a - 1) + 1
                b = ndim * (r%b - 1) + 1
                target = 0
                if (r%driver > 0) target = drivers(r%driver)
                before = report%free
                select case (r%kind)
                case ("fix")
                    do j = a, a + ndim - 1
                        call tie(0, j, seed(j))
                    end do
                case ("x", "y", "z")
                    j = index("xyz", r%kind(1:1)) - 1
                    call tie(0, a + j, target)
                case ("dx", "dy", "dz")
                    j = index("xyz", r%kind(2:2)) - 1
                    call tie(a + j, b + j, target)
                case ("horizontal", "vertical", "along_z", "coincident")
                    if (r%kind /= "horizontal") call tie(a, b, 0.0_rk)
                    if (r%kind /= "vertical") call tie(a + 1, b + 1, 0.0_rk)
                    if (ndim == 3 .and. r%kind /= "along_z") call tie(a + 2, b + 2, 0.0_rk)
                case default
                    if (index(r%kind, "distance") > 0 .and. target <= 0) then
                        call sketch_error(error, diagnostic, 1691, "A distance constraint has a nonpositive length.", &
                            "Enter a positive length.", identify(i, r))
                        return
                    end if
                    if (ndim == 3 .and. r%kind == "angle" .and. (target < 0 .or. target > pi)) then
                        call sketch_error(error, diagnostic, 1692, "The spatial angle is outside 0 to 180 degrees.", &
                            "Use an unsigned angle within this range.", identify(i, r))
                        return
                    end if
                    k = k + 1
                    nonlinear(k) = i
                end select
                if (report%free < before) redundant(i) = .false.
            end associate
            if (len(error) > 0) return
        end do

        ! For each unanchored component choose the translation closest to
        ! the input points. Never use the previous result as a hidden input.
        members = 0
        values = 0
        do i = 1, m
            call root_of(i, parent, shift, root)
            if (root == 0) cycle
            members(root) = members(root) + 1
            values(root) = values(root) + (seed(i) - shift(i) - values(root)) / members(root)
        end do
        if (k > 0) then
            call solve_remaining(layout, nonlinear(:k), drivers, parent, shift, values, report%free, redundant, error, &
                diagnostic)
            if (len(error) /= 0) return
        end if
        report%redundant = pack([(i, i = 1, size(redundant))], redundant)
        seed = values(parent(1:)) + shift(1:)
        if (scale > 1) then
            if (maxval(abs(seed)) > huge(scale) / scale) then
                call sketch_error(error, diagnostic, 1688, "The solved sketch exceeds the coordinate range.", &
                    "Reduce the magnitude of the sketch coordinates.")
                return
            end if
        end if
        seed = seed * scale
        if (.not. all(ieee_is_finite(seed))) then
            call sketch_error(error, diagnostic, 1689, "The solved sketch has nonfinite coordinates.", &
                "Check the scale of the starting vertices and driving dimensions.")
            return
        end if
        allocate(xyz(3 * (n + merge(1, 0, layout%closed))), source = 0.0_rk)
        do j = 1, ndim
            xyz(j:3 * n:3) = seed(j :: ndim)
        end do
        if (layout%closed) xyz(3 * n + 1:) = xyz(:3)
        error = ""

    contains

        subroutine tie(first, last, difference)
            integer, intent(in) :: first, last
            real(rk), intent(in) :: difference
            integer :: u, v
            real(rk) :: delta

            call root_of(first, parent, shift, u)
            call root_of(last, parent, shift, v)
            delta = difference + shift(first) - shift(last)
            if (u == v) then
                if (abs(delta) > sketch_tolerance * max(abs(difference), abs(shift(first)), abs(shift(last)))) then
                    call sketch_error(error, diagnostic, 1693, "Conflicting dimensions.", &
                        "Remove the conflicting coordinate or change its target.", identify(i, layout%rules(i)))
                else
                    redundant(i) = .true.
                end if
                return
            end if
            report%free = report%free - 1
            if (u < v) then
                parent(v) = u
                shift(v) = delta
            else
                parent(u) = v
                shift(u) = -delta
            end if
        end subroutine tie
    end subroutine solve_sketch

    ! Rows interact only if they share a free coordinate. Partition them
    ! before allocating a Jacobian, even for one long connected outline.
    subroutine solve_remaining(layout, ids, drivers, parent, shift, values, free, redundant, error, diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(sketch_layout), intent(in) :: layout
        integer, intent(in) :: ids(:), parent(0:)
        real(rk), intent(in) :: drivers(:), shift(0:)
        real(rk), intent(inout) :: values(0:)
        integer, intent(inout) :: free
        logical, intent(inout) :: redundant(:)
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: owner(:), group(:), order(:), starts(:), forest(:), coords(:, :), unknowns(:)
        integer :: i, j, k, m, g, n, vertex(4), p, ndim, plane, skip

        error = ""
        m = size(ids)
        ndim = layout%ndim
        forest = [(i, i = 1, m)]
        allocate(coords(4 * ndim, m), source = 0)
        allocate(owner(0:ubound(values, 1)), source = 0)
        do i = 1, m
            associate (r => layout%rules(ids(i)))
                plane = projection(r%kind)
                skip = 0
                if (plane > 0) skip = abs(plane_axes(3, plane))
                vertex = [r%a, r%b, r%c, r%d]
            end associate
            do j = 1, 4
                if (vertex(j) == 0) exit
                p = ndim * (vertex(j) - 1)
                do k = 1, ndim
                    if (k == skip) cycle
                    n = parent(p + k)
                    coords(ndim * (j - 1) + k, i) = n
                    if (n == 0) cycle
                    if (owner(n) > 0) call disjoint_set_union(forest, owner(n), i)
                    owner(n) = i
                end do
            end do
        end do
        call disjoint_set_map(forest, group)
        allocate(starts(maxval(group) + 1), source = 0)
        allocate(order(m), unknowns(size(values) - 1))
        do i = 1, m
            starts(group(i)) = starts(group(i)) + 1
        end do
        do g = 2, size(starts)
            starts(g) = starts(g) + starts(g - 1)
        end do
        do i = m, 1, -1
            g = group(i)
            order(starts(g)) = i
            starts(g) = starts(g) - 1
        end do
        owner = 0
        do g = 1, size(starts) - 1
            n = 0
            do i = starts(g) + 1, starts(g + 1)
                do j = 1, size(coords, 1)
                    k = coords(j, order(i))
                    if (k == 0 .or. owner(k) /= 0) cycle
                    n = n + 1
                    unknowns(n) = k
                    owner(k) = n
                end do
            end do
            call solve_group(layout, ids(order(starts(g) + 1:starts(g + 1))), drivers, parent, shift, values, owner, &
                unknowns(:n), free, redundant, error, diagnostic)
            if (len(error) /= 0) return
        end do
    end subroutine solve_remaining

    ! Damped Gauss-Newton in the independent coordinates. Reuse the Core
    ! minimum-norm QR path used for multipatch continuity corrections.
    subroutine solve_group(layout, ids, drivers, parent, shift, values, column, unknowns, free, redundant, error, &
        diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(sketch_layout), intent(in) :: layout
        integer, intent(in) :: ids(:), parent(0:), column(0:), unknowns(:)
        real(rk), intent(in) :: drivers(:), shift(0:)
        real(rk), intent(inout) :: values(0:)
        integer, intent(inout) :: free
        logical, intent(inout) :: redundant(:)
        character(:), allocatable, intent(out) :: error
        real(rk), allocatable :: jac(:, :), rhs(:, :), step(:, :), current(:), delta(:), measure(:), bend(:, :)
        logical, allocatable :: dependent(:)
        integer, allocatable :: first(:)
        real(rk) :: merit, factor
        integer :: m, n, i, iteration, worst, status, ndim
        logical :: valid, converged, spatial_angle

        ! Spatial parallelism fixes two rotations. Keep its two rows
        ! together so diagnostics still refer to the input constraint.

        ndim = layout%ndim
        allocate(first(size(ids) + 1))
        first(1) = 1
        spatial_angle = .false.
        do i = 1, size(ids)
            first(i + 1) = first(i) + 1
            if (ndim == 2) cycle
            associate (r => layout%rules(ids(i)))
                if (r%kind == "parallel") first(i + 1) = first(i + 1) + 1
                if (r%kind == "angle") then
                    if (drivers(r%driver) == 0 .or. drivers(r%driver) == pi) then
                        first(i + 1) = first(i + 1) + 1
                    else
                        spatial_angle = .true.
                    end if
                end if
            end associate
        end do
        m = first(size(first)) - 1
        n = size(unknowns)
        allocate(jac(m, n), stat = status)
        if (status == 0) allocate(rhs(m, 1), stat = status)
        if (status == 0) allocate(dependent(m), stat = status)
        if (status == 0) allocate(current(n), stat = status)
        if (status == 0) allocate(delta(0:n), stat = status)
        if (status == 0) allocate(measure(m), stat = status)
        if (status == 0 .and. spatial_angle) allocate(bend(3, m), stat = status)
        if (status /= 0) then
            call sketch_error(error, diagnostic, 1690, "Insufficient memory for coupled sketch dimensions.", &
                "Reduce the number of coupled constraints.")
            return
        end if
        delta = 0
        error = ""
        do iteration = 1, 64
            call equations(.true., valid)
            if (.not. valid) return
            ! Compare each length to its own scale. Unrelated points can be
            ! many orders of magnitude farther away than the edge being solved.
            worst = maxloc(abs(rhs(:, 1)) / measure, dim = 1)
            converged = abs(rhs(worst, 1)) <= sketch_tolerance * measure(worst)
            if (n == 0) then
                if (.not. converged) exit
                redundant(ids) = .true.
                return
            end if
            merit = norm2(rhs)
            if (converged) rhs = 0
            if (.not. minimum_constraint_correction(jac, rhs, sketch_tolerance, step, dependent)) then
                call sketch_error(error, diagnostic, 1694, "Could not resolve the sketch constraint directions.", &
                    "Separate coincident vertices or remove conflicting constraints.")
                return
            end if
            if (converged) then
                values(unknowns) = values(unknowns) + delta(1:)
                free = free - count(.not. dependent)
                do i = 1, size(ids)
                    redundant(ids(i)) = all(dependent(first(i):first(i + 1) - 1))
                end do
                return
            end if
            current = delta(1:)
            factor = 1
            do i = 1, 20
                delta(1:) = current + factor * step(:, 1)
                call equations(.false., valid)
                if (valid) then
                    if (norm2(rhs) < merit) exit
                end if
                factor = factor / 2
            end do
            if (i > 20) exit
        end do
        i = ids(findloc(first > worst, .true., dim = 1) - 1)
        call sketch_error(error, diagnostic, 1695, &
            "Conflicting dimensions or no convergence from these starting points.", &
            "Check the indicated constraint and move the starting vertices closer to a solution.", identify(i, &
            layout%rules(i)))

    contains

        subroutine equations(linearize, ok)
            logical, intent(in) :: linearize
            logical, intent(out) :: ok
            real(rk) :: u(3), v(3), du(3), dv(3), target, lu, lv, residual, angle, period
            real(rk) :: normal(3), sine, orientation
            integer :: row, a, b, c, d, plane, j, k, x, y, skip
            logical :: aligned, is_length

            ok = .false.
            if (linearize) jac = 0
            do j = 1, size(ids)
                row = first(j)
                associate (r => layout%rules(ids(j)))
                    a = ndim * (r%a - 1)
                    b = ndim * (r%b - 1)
                    c = ndim * (r%c - 1)
                    d = ndim * (r%d - 1)
                    target = 0
                    if (r%driver > 0) target = drivers(r%driver)
                    plane = projection(r%kind)
                    if (ndim == 2) plane = plane_xy
                    skip = 0
                    if (plane > 0) skip = abs(plane_axes(3, plane))
                    u = difference(a, b, skip)
                    lu = norm2(u)
                    is_length = index(r%kind, "distance") == 1
                    if (lu > 0) then
                        u = u / lu
                    else if (is_length) then
                        ! Linear ties may have collapsed a starting edge.
                        do k = 1, ndim
                            if (k == skip .or. parent(a + k) == parent(b + k)) cycle
                            u(k) = 1
                            exit
                        end do
                    else
                        if (linearize) call sketch_error(error, diagnostic, 1696, &
                            "A direction needs distinct endpoints in the measurement space.", &
                            "Separate the projected endpoints.", identify(ids(j), r))
                        return
                    end if
                    if (c >= 0) then
                        v = difference(c, d, skip)
                        lv = norm2(v)
                        if (lv == 0) then
                            if (linearize) call sketch_error(error, diagnostic, 1696, &
                                "A direction needs distinct endpoints in the measurement space.", &
                                "Separate the projected endpoints.", identify(ids(j), r))
                            return
                        end if
                        v = v / lv
                    else
                        ! A one-segment angle starts on the first local axis.
                        v = [1, 0, 0]
                        lv = lu
                    end if
                    if (linearize) measure(row) = min(lu, lv)
                    if (is_length) then
                        if (linearize) measure(row) = max(lu, target)
                        residual = lu - target
                        du = u
                    else if (r%kind == "equal") then
                        if (linearize) measure(row) = max(lu, lv)
                        residual = lu - lv
                        du = u
                        dv = -v
                    else if (plane > 0) then
                        x = plane_axes(1, plane)
                        y = plane_axes(2, plane)
                        angle = atan2(u(y), u(x))
                        if (c >= 0) angle = atan2(v(y), v(x)) - angle
                        if (linearize) then
                            du = 0
                            du([x, y]) = [-u(y), u(x)] * (measure(row) / lu)
                            if (c >= 0) then
                                du = -du
                                dv = 0
                                dv([x, y]) = [-v(y), v(x)] * (measure(row) / lv)
                            end if
                        end if
                        period = merge(2 * pi, pi, index(r%kind, "angle") == 1)
                        if (r%kind == "perpendicular") target = pi / 2
                        residual = measure(row) * (modulo(angle - modulo(target, period) + period / 2, &
                            period) - period / 2)
                    else if (first(j + 1) == row + 2) then
                        orientation = sign(1.0_rk, dot_product(u, v))
                        if (r%kind == "angle") orientation = merge(1, -1, target == 0)
                        call parallel_rows(row, a, b, c, d, u, orientation * v, lu, lv, orientation, linearize, aligned)
                        if (.not. aligned) then
                            if (linearize) call sketch_error(error, diagnostic, 1697, &
                                "The starting direction is incompatible with the constraint.", &
                                "Start closer to the requested direction.", identify(ids(j), r))
                            return
                        end if
                        cycle
                    else
                        normal = frame_cross(u, v)
                        sine = norm2(normal)
                        select case (r%kind)
                        case ("coplanar", "line_distance")
                            if (target > 0 .and. sine <= sketch_tolerance) then
                                if (linearize) call sketch_error(error, diagnostic, 1698, &
                                    "Line distance needs nonparallel directions.", &
                                    "Rotate one line or constrain a point to the other line.", identify(ids(j), r))
                                return
                            end if
                            call line_gap(row, a, c, u, v, lu, lv, normal, sine, target, linearize, residual, du, dv)
                        case default
                            if (sine <= sketch_tolerance) then
                                if (linearize) call sketch_error(error, diagnostic, 1699, &
                                    "The two directions are collinear.", &
                                    "Start the angle with noncollinear directions.", identify(ids(j), r))
                                return
                            end if
                            if (r%kind == "perpendicular") then
                                target = pi / 2
                            else if (linearize) then
                                bend(:, row) = normal
                            else if (dot_product(normal, bend(:, row)) < 0) then
                                ! Crossing a collinear configuration can give
                                ! the same unsigned angle on the wrong side.
                                ! Shorten this step to stay on the seed branch.
                                return
                            end if
                            residual = measure(row) * (atan2(sine, dot_product(u, v)) - target)
                            if (linearize) then
                                normal = normal / sine
                                du = frame_cross(u, normal) * (measure(row) / lu)
                                dv = frame_cross(normal, v) * (measure(row) / lv)
                            end if
                        end select
                    end if
                    rhs(row, 1) = -residual
                    if (.not. linearize) cycle
                    call segment_gradient(row, a, b, du)
                    if (c >= 0) call segment_gradient(row, c, d, dv)
                end associate
            end do
            ok = .true.
        end subroutine equations

        ! The unit-direction difference is tangent to the bisector. Use
        ! its two components to avoid an extra dependent equation.
        subroutine parallel_rows(row, a, b, c, d, u, v, lu, lv, orientation, linearize, ok)
            integer, intent(in) :: row, a, b, c, d
            real(rk), intent(in) :: u(3), v(3), lu, lv, orientation
            logical, intent(in) :: linearize
            logical, intent(out) :: ok
            type(coordinate_frame) :: basis
            real(rk) :: normal(3), du(3), dv(3)
            integer :: k, h

            call basis%from_normal([0.0_rk, 0.0_rk, 0.0_rk], u + v, ok)
            if (.not. ok) return
            if (linearize) measure(row + 1) = measure(row)
            do k = 1, 2
                h = row + k - 1
                normal = basis%axes(:, k)
                rhs(h, 1) = measure(h) * dot_product(normal, v - u)
                if (.not. linearize) cycle
                du = (normal - u * dot_product(normal, u)) * (measure(h) / lu)
                dv = -orientation * (normal - v * dot_product(normal, v)) * (measure(h) / lv)
                call segment_gradient(h, a, b, du)
                if (c >= 0) call segment_gradient(h, c, d, dv)
            end do
        end subroutine parallel_rows

        ! Coplanarity uses the signed triple product directly. Only a
        ! positive distance needs a unique unit normal to both lines.
        subroutine line_gap(row, a, c, u, v, lu, lv, normal, sine, target, linearize, residual, du, dv)
            integer, intent(in) :: row, a, c
            real(rk), intent(in) :: u(3), v(3), lu, lv, normal(3), sine, target
            logical, intent(in) :: linearize
            real(rk), intent(out) :: residual, du(3), dv(3)
            real(rk) :: offset(3), axis(3), gradient(3), gap

            offset = difference(a, c, 0)
            axis = normal
            if (target > 0) axis = axis / sine
            gap = dot_product(offset, axis)
            residual = gap - sign(target, gap)
            if (.not. linearize) return
            if (target > 0) then
                measure(row) = max(abs(gap), target)
                offset = (offset - axis * gap) / sine
            end if
            gradient = frame_cross(v, offset)
            du = (gradient - u * dot_product(gradient, u)) / lu
            gradient = frame_cross(offset, u)
            dv = (gradient - v * dot_product(gradient, v)) / lv
            call segment_gradient(row, a, c, axis)
        end subroutine line_gap

        ! Apply increments to local differences. Updating absolute coordinates
        ! during each trial can erase corrections smaller than one unit in
        ! the last place at a large origin. Column zero is the fixed datum.
        function difference(a, b, skip) result(vector)
            integer, intent(in) :: a, b, skip
            real(rk) :: vector(3)
            integer :: k, left, right

            vector = 0
            do k = 1, ndim
                if (k == skip) cycle
                left = parent(a + k)
                right = parent(b + k)
                vector(k) = (values(right) - values(left)) + (shift(b + k) - shift(a + k)) + (delta(column(right)) - &
                    delta(column(left)))
            end do
        end function difference

        subroutine segment_gradient(row, a, b, gradient)
            integer, intent(in) :: row, a, b
            real(rk), intent(in) :: gradient(3)
            integer :: j, k
            do j = 1, ndim
                if (gradient(j) == 0) cycle
                k = column(parent(a + j))
                if (k > 0) jac(row, k) = jac(row, k) - gradient(j)
                k = column(parent(b + j))
                if (k > 0) jac(row, k) = jac(row, k) + gradient(j)
            end do
        end subroutine segment_gradient
    end subroutine solve_group
end module forcad_core_model_sketch
