!> Exact span extraction, differential evaluation and ray queries for 3D surfaces.
!! The prepared object owns a snapshot. A worker owns the mutable subdivision
!! stack and basis storage. Neither the source nor a display grid is retained.
module forcad_core_rays

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use fordebug, only: debug
    use forcad_core_algebra, only: frame_cross, scaled_norm
    use forcad_core_controls, only: project_control_layers
    use forcad_core_kinds, only: rk
    use forcad_core_splines, only: bezier_axis, spline_span_plan
    use forcad_core_surface, only: nurbs_surface
    use forcad_core_topology, only: exterior_faces
    use forcad_core_volume, only: nurbs_volume

    implicit none(type, external)
    private

    integer, parameter, public :: ray_invalid = -1, ray_miss = 0, ray_found = 1, ray_unresolved = 2, ray_coincident = 3
    integer, parameter :: real_bytes = storage_size(1.0_rk) / 8
    integer, parameter :: stack_size = 2 * digits(1.0_rk) + 4
    real(rk), parameter :: eps = epsilon(1.0_rk)
    real(rk), parameter :: angle_tol = 32.0_rk * sqrt(eps)
    real(rk), parameter :: safe_limit = huge(1.0_rk) / 16.0_rk

    !> Only ray_found carries an isolated point. An ambiguous hit has a
    !! singular normal, unreliable orientation or grazing incidence. A ray
    !! lying along a patch has its own status and no crossing classification.
    type, public :: surface_hit
        integer :: status = ray_invalid, iterations = 0, subdivisions = 0
        logical :: ambiguous = .false.
        real(rk) :: distance = huge(1.0_rk), residual = 0
        real(rk) :: uv(2) = 0, uvw(3) = 0
        real(rk) :: xyz(3) = 0, du(3) = 0, dv(3) = 0, normal(3) = 0
    end type surface_hit

    type :: extraction
        integer :: first
        real(rk), allocatable :: matrix(:, :) !! Omitted for the identity.
    end type extraction

    type :: axis_plan
        real(rk), allocatable :: knots(:)
        type(extraction), allocatable :: span(:)
    end type axis_plan

    type :: span_info
        real(rk) :: domain(2, 2), bounds(3, 2), anchor(3), orientation
    end type span_info

    type :: region
        real(rk) :: lo(2), hi(2)
        integer :: depth
    end type region

    type, public :: surface_workspace
        private
        real(rk), allocatable :: net(:, :, :), basis(:, :, :)
        type(region), allocatable :: stack(:)
    contains
        procedure :: bytes => workspace_bytes
    end type surface_workspace

    !> Element IDs are in the same order as surface%bezier, U varying fastest.
    !! Reserve one workspace against all snapshots before issuing queries.
    type, public :: surface_query
        private
        type(axis_plan) :: axis(2)
        type(span_info), allocatable :: span(:)
        real(rk), allocatable :: control(:, :, :) !! Anchored homogeneous coordinates, by span.
        integer :: order(2) = 0, fixed_axis = 0, coordinates = 0
        real(rk) :: fixed_value = 0
    contains
        procedure, private :: prepare_surface, prepare_face
        generic :: prepare => prepare_surface, prepare_face
        procedure :: count => span_count
        procedure :: bounds
        procedure :: domain
        procedure :: bytes => query_bytes
        procedure :: workspace_bytes => workspace_size
        procedure :: reserve
        procedure :: evaluate
        procedure :: intersect
    end type surface_query

contains

    pure integer function span_count(self) result(n)
        class(surface_query), intent(in) :: self

        n = 0
        if (allocated(self%span)) n = size(self%span)
    end function span_count

    !> Lower and upper XYZ corners in columns. A bad index returns an empty box.
    pure function bounds(self, ie) result(box)
        class(surface_query), intent(in) :: self
        integer, intent(in) :: ie
        real(rk) :: box(3, 2)

        box(:, 1) = huge(1.0_rk)
        box(:, 2) = -huge(1.0_rk)
        if (ie >= 1 .and. ie <= self%count()) box = self%span(ie)%bounds
    end function bounds

    !> Columns are literal lower and upper parameters. Omit ie for the whole patch.
    pure function domain(self, ie) result(uv)
        class(surface_query), intent(in) :: self
        integer, optional, intent(in) :: ie
        real(rk) :: uv(2, 2)

        uv = 0
        if (self%count() == 0) return
        if (present(ie)) then
            if (ie >= 1 .and. ie <= self%count()) uv = self%span(ie)%domain
        else
            uv(:, 1) = self%span(1)%domain(:, 1)
            uv(:, 2) = self%span(self%count())%domain(:, 2)
        end if
    end function domain

    pure integer(int64) function query_bytes(self) result(n)
        class(surface_query), intent(in) :: self
        integer :: i, j

        n = storage_size(self) / 8
        if (allocated(self%control)) n = n + size(self%control, kind = int64) * real_bytes
        if (allocated(self%span)) n = n + size(self%span, kind = int64) * (storage_size(self%span) / 8)
        do i = 1, 2
            associate (axis => self%axis(i))
                if (allocated(axis%knots)) n = n + size(axis%knots, kind = int64) * real_bytes
                if (.not. allocated(axis%span)) cycle
                n = n + size(axis%span, kind = int64) * (storage_size(axis%span) / 8)
                do j = 1, size(axis%span)
                    if (allocated(axis%span(j)%matrix)) n = n + size(axis%span(j)%matrix, kind = int64) * real_bytes
                end do
            end associate
        end do
    end function query_bytes

    pure integer(int64) function workspace_bytes(self) result(n)
        class(surface_workspace), intent(in) :: self

        n = storage_size(self) / 8
        if (allocated(self%net)) n = n + size(self%net, kind = int64) * real_bytes
        if (allocated(self%basis)) n = n + size(self%basis, kind = int64) * real_bytes
        if (allocated(self%stack)) n = n + size(self%stack, kind = int64) * (storage_size(self%stack) / 8)
    end function workspace_bytes

    !> Preflight one worker, including descriptors. For a heterogeneous
    !! scene use its largest net and the largest directional order over
    !! all patches (which need not belong to that same net).
    pure integer(int64) function workspace_size(self, max_axis) result(n)
        class(surface_query), intent(in) :: self
        integer, optional, intent(in) :: max_axis
        type(surface_workspace) :: work
        type(region) :: box
        integer :: m

        n = storage_size(work) / 8
        if (self%count() == 0) return
        m = maxval(self%order)
        if (present(max_axis)) m = max(m, max_axis)
        n = n + 4_int64 * real_bytes * (product(self%order) * int(stack_size, int64) + m) + &
            stack_size * (storage_size(box) / 8)
    end function workspace_size

    !> Grow only as needed. No allocation occurs in evaluate or intersect.
    pure subroutine reserve(self, work, ok)
        class(surface_query), intent(in) :: self
        type(surface_workspace), intent(inout) :: work
        logical, intent(out) :: ok
        integer :: n, m, stat

        ok = .false.
        if (self%count() == 0) return
        n = product(self%order)
        m = maxval(self%order)
        if (allocated(work%net)) then
            if (size(work%net, 2) < n) deallocate(work%net)
        end if
        if (.not. allocated(work%net)) then
            allocate(work%net(4, n, stack_size), stat = stat)
            if (stat /= 0) return
        end if
        if (allocated(work%basis)) then
            if (size(work%basis, 1) < m) deallocate(work%basis)
        end if
        if (.not. allocated(work%basis)) then
            allocate(work%basis(m, 2, 2), stat = stat)
            if (stat /= 0) return
        end if
        if (.not. allocated(work%stack)) then
            allocate(work%stack(stack_size), stat = stat)
            if (stat /= 0) return
        end if
        ok = .true.
    end subroutine reserve

    pure logical function ready(self, ie, work) result(ok)
        class(surface_query), intent(in) :: self
        integer, intent(in) :: ie
        type(surface_workspace), intent(in) :: work

        ok = ie >= 1 .and. ie <= self%count() .and. allocated(work%net) .and. allocated(work%basis) .and. &
            allocated(work%stack)
        if (ok) ok = size(work%net, 2) >= product(self%order) .and. size(work%basis, 1) >= maxval(self%order)
    end function ready

    pure logical function same_knots(axis, knots) result(same)
        type(axis_plan), intent(in) :: axis
        real(rk), intent(in) :: knots(:)

        same = allocated(axis%knots)
        if (same) same = size(axis%knots) == size(knots)
        if (same) same = all(axis%knots == knots)
    end function same_knots

    pure subroutine plan_axis(axis, knots, p, spans, ok)
        type(axis_plan), intent(out) :: axis
        real(rk), allocatable, intent(inout) :: knots(:)
        integer, intent(in) :: p, spans(:)
        logical, intent(out) :: ok
        type(debug) :: err
        integer :: s, i, stat

        ok = .false.
        allocate(axis%span(count(spans > 0)), stat = stat)
        if (stat /= 0) return
        do i = 1, size(axis%span)
            s = spans(i)
            axis%span(i)%first = s - p
            if (all(knots(s - p + 1:s) == knots(s)) .and. all(knots(s + 1:s + p) == knots(s + 1))) cycle
            call bezier_axis(knots, p, s, axis%span(i)%matrix, err)
            if (.not. err%ok) return
        end do
        call move_alloc(knots, axis%knots)
        ok = .true.
    end subroutine plan_axis

    !> Reuse directional extraction matrices when the knots are unchanged.
    !! XY sheets are embedded at Z = 0 during extraction. Native storage is unchanged.
    !! Optional changed lists ALL edited flattened source controls or weights.
    !! Omitting it updates every element. Failure invalidates the snapshot.
    pure subroutine prepare_surface(self, patch, ok, changed)
        class(surface_query), intent(inout) :: self
        class(nurbs_surface), intent(in) :: patch
        logical, intent(out) :: ok
        integer, optional, intent(in) :: changed(:)
        real(rk), allocatable :: u(:), v(:), points(:, :), weights(:)
        integer, allocatable :: plan(:, :)
        integer :: p(2), nc(2), ne(2), i, j, ie, stat, lo(2), hi(2), id(2), d
        logical :: reuse, valid, sparse

        ok = .false.
        prepare: block
            logical, allocatable :: dirty(:, :)
            real(rk), allocatable :: x(:, :), w(:)

            if (.not. patch%err%ok .or. .not. patch%is_valid()) exit prepare
            if (patch%coordinate_count() < 2 .or. patch%coordinate_count() > 3) exit prepare
            p = patch%degree()
            nc = patch%control_count()
            if (present(changed)) then
                if (any(changed < 1) .or. any(changed > product(nc))) exit prepare
            end if
            u = patch%knots(1)
            v = patch%knots(2)
            reuse = self%count() > 0 .and. all(self%order == p + 1) .and. same_knots(self%axis(1), u) .and. &
                same_knots(self%axis(2), v)
            if (.not. reuse) then
                plan = spline_span_plan(nc, p, u, v)
                call plan_axis(self%axis(1), u, p(1), plan(:, 1), valid)
                if (.not. valid) exit prepare
                call plan_axis(self%axis(2), v, p(2), plan(:, 2), valid)
                if (.not. valid) exit prepare
                ne = [size(self%axis(1)%span), size(self%axis(2)%span)]
                self%order = p + 1
                if (allocated(self%span)) deallocate(self%span)
                if (allocated(self%control)) deallocate(self%control)
                allocate(self%span(product(ne)), stat = stat)
                if (stat /= 0) exit prepare
                allocate(self%control(4, product(self%order), product(ne)), stat = stat)
                if (stat /= 0) exit prepare
            end if
            ne = [size(self%axis(1)%span), size(self%axis(2)%span)]
            lo = 1
            hi = ne
            sparse = .false.
            if (reuse .and. present(changed) .and. self%fixed_axis == 0 .and. &
                self%coordinates == patch%coordinate_count()) then
                ! Span starts are strictly increasing even at repeated knots.
                ! One edit visits just its tensor support, without a mask. Mark
                ! overlapping supports once for batches (including duplicates).
                if (size(changed) == 0) then
                    ok = .true.
                    return
                end if
                if (size(changed) > 1) then
                    allocate(dirty(ne(1), ne(2)), stat = stat)
                    if (stat /= 0) exit prepare
                    dirty = .false.
                end if
                do i = 1, size(changed)
                    id = [mod(changed(i) - 1, nc(1)), (changed(i) - 1) / nc(1)] + 1
                    do d = 1, 2
                        lo(d) = first_span(self%axis(d), id(d) - p(d))
                        hi(d) = first_span(self%axis(d), id(d) + 1) - 1
                    end do
                    if (allocated(dirty)) dirty(lo(1):hi(1), lo(2):hi(2)) = .true.
                end do
                if (allocated(dirty)) then
                    lo = 1
                    hi = ne
                    sparse = count(dirty) < product(nc) / product(self%order)
                else
                    sparse = product(hi - lo + 1) < product(nc) / product(self%order)
                end if
            end if
            self%coordinates = patch%coordinate_count()
            allocate(x(product(self%order), 3), stat = stat)
            if (stat /= 0) exit prepare
            ! Gather a sparse support directly. Bulk extraction amortizes
            ! the contiguous copy when adjacent elements share controls.
            if (.not. sparse) points = patch%control_points()
            if (patch%is_rational()) then
                if (.not. sparse) weights = patch%stored_weights()
                allocate(w(product(self%order)), stat = stat)
                if (stat /= 0) exit prepare
            end if
            do j = lo(2), hi(2)
                do i = lo(1), hi(1)
                    if (allocated(dirty)) then
                        if (.not. dirty(i, j)) cycle
                    end if
                    ie = i + ne(1) * (j - 1)
                    call extract(self, [i, j], ie, nc(1), patch, points, weights, x, w, valid)
                    if (.not. valid) exit prepare
                end do
            end do
            self%fixed_axis = 0
            self%fixed_value = 0
            ok = .true.
        end block prepare
        if (.not. ok .and. allocated(self%span)) deallocate(self%span)
    end subroutine prepare_surface

    !> Lower bound on the first participating control index in one direction.
    pure integer function first_span(axis, control) result(lo)
        type(axis_plan), intent(in) :: axis
        integer, intent(in) :: control
        integer :: hi, mid

        lo = 1
        hi = size(axis%span) + 1
        do while (lo < hi)
            mid = lo + (hi - lo) / 2
            if (axis%span(mid)%first < control) then
                lo = mid + 1
            else
                hi = mid
            end if
        end do
    end function first_span

    !> Use the same positive projective contraction as surface%bezier.
    !! Each net has its own weight gauge and local Cartesian origin.
    pure subroutine extract(self, id, ie, nu, patch, points, weights, x, w, ok)
        class(surface_query), intent(inout) :: self
        integer, intent(in) :: id(2), ie, nu
        class(nurbs_surface), intent(in) :: patch
        real(rk), allocatable, intent(in) :: points(:, :), weights(:)
        logical, intent(out) :: ok
        real(rk), allocatable, intent(inout) :: x(:, :), w(:)
        real(rk), allocatable :: next_x(:, :), next_w(:)
        real(rk) :: pad(3), magnitude(3), weight
        integer :: i, j, d, n, k, row, first(2), s
        type(debug) :: err

        ok = .false.
        n = product(self%order)
        associate (span => self%span(ie))
            do d = 1, 2
                first(d) = self%axis(d)%span(id(d))%first
                s = first(d) + self%order(d) - 1
                span%domain(d, :) = self%axis(d)%knots(s:s + 1)
            end do
            if (maxval(abs(span%domain)) > safe_limit) return
            k = 0
            if (self%coordinates == 2) x(:, 3) = 0.0_rk
            do j = 0, self%order(2) - 1
                row = first(1) + (first(2) - 1 + j) * nu
                do i = 0, self%order(1) - 1
                    k = k + 1
                    if (allocated(points)) then
                        x(k, :self%coordinates) = points(row + i, :)
                        if (allocated(w)) w(k) = weights(row + i)
                    else
                        if (self%coordinates == 3) then
                            x(k, :) = patch%control_points(row + i, [1, 2, 3])
                        else
                            x(k, :2) = patch%control_points(row + i, [1, 2])
                        end if
                        if (allocated(w)) w(k) = patch%weight(row + i)
                    end if
                end do
            end do
            do d = 1, 2
                associate (op => self%axis(d)%span(id(d)))
                    if (.not. allocated(op%matrix)) cycle
                    call project_control_layers(x, w, self%order, d, 1, op%matrix, allocated(w), next_x, next_w, err)
                    if (.not. err%ok) return
                    call move_alloc(next_x, x)
                    call move_alloc(next_w, w)
                end associate
            end do
            magnitude = maxval(abs(x), dim = 1)
            if (any(magnitude > safe_limit)) return
            pad = (16 * sum(self%order) * eps) * magnitude + tiny(eps)
            span%bounds(:, 1) = minval(x, dim = 1) - pad
            span%bounds(:, 2) = maxval(x, dim = 1) + pad
            span%anchor = x(1, :)
            span%orientation = 1
            if (allocated(w)) then
                w = w / maxval(w)
                if (any(w < tiny(eps))) return
            end if
            weight = 1
            do k = 1, n
                if (allocated(w)) weight = w(k)
                self%control(1:3, k, ie) = weight * (x(k, :) - span%anchor)
                self%control(4, k, ie) = weight
            end do
        end associate
        ok = .true.
    end subroutine extract

    !> A volume side is 2*axis-1 (lower) or 2*axis (upper). Retained axes
    !! stay in ascending order, exactly as in volume%slice. A wrapped axis
    !! has no exterior cap. Test the transverse derivative, including for
    !! reflected volumes, instead of assuming a positive Jacobian.
    pure subroutine prepare_face(self, solid, side, ok)
        class(surface_query), intent(inout) :: self
        class(nurbs_volume), intent(in) :: solid
        integer, intent(in) :: side
        logical, intent(out) :: ok
        type(nurbs_surface) :: face
        type(surface_workspace) :: work
        type(surface_hit) :: hit
        real(rk), allocatable :: transverse(:)
        integer :: axis, index, ie, i, order(3)
        real(rk) :: fixed, projection
        logical :: active(6), valid

        ok = .false.
        prepare: block
            if (.not. solid%err%ok .or. .not. solid%is_valid() .or. solid%coordinate_count() /= 3) exit prepare
            if (side < 1 .or. side > 6) exit prepare
            axis = (side + 1) / 2
            active = exterior_faces([(solid%parameter_wrapping(i), i = 1, 3)])
            if (.not. active(side)) exit prepare
            index = merge(solid%degree(axis), solid%control_count(axis), mod(side, 2) == 1) + 1
            fixed = solid%knots(axis, index)
            face = solid%slice(axis, fixed, wrap = .false.)
            call self%prepare(face, valid)
            if (.not. valid) exit prepare
            self%fixed_axis = axis
            self%fixed_value = fixed
            order = 0
            order(axis) = 1
            call self%reserve(work, valid)
            if (.not. valid) exit prepare
            do ie = 1, self%count()
                associate (span => self%span(ie))
                    call self%evaluate(ie, 0.5_rk * (span%domain(:, 1) + span%domain(:, 2)), work, hit)
                    if (hit%status /= ray_found) exit prepare
                    transverse = solid%evaluate(hit%uvw, order)
                    if (size(transverse) /= 3) exit prepare
                    projection = dot_product(transverse, hit%normal)
                    span%orientation = 0
                    if (abs(projection) > angle_tol * scaled_norm(transverse)) then
                        span%orientation = sign(1.0_rk, projection) * merge(-1, 1, mod(side, 2) == 1)
                    end if
                end associate
            end do
            ok = .true.
        end block prepare
        if (.not. ok .and. allocated(self%span)) deallocate(self%span)
    end subroutine prepare_face

    !> Stable triangular Bernstein recursion, retaining degree p-1 for the
    !! derivative. Uses the caller's rows, including at the one-sided limits.
    pure subroutine bernstein(n, t, b)
        integer, intent(in) :: n
        real(rk), intent(in) :: t
        real(rk), contiguous, intent(out) :: b(:, :)
        real(rk) :: s
        integer :: k, i

        s = 1 - t
        ! Linear and quadratic spans are common for swept profiles and
        ! circular arcs. Evaluate the same recurrence without a loop.
        select case (n)
        case (1)
            b(1, :) = [1.0_rk, 0.0_rk]
            return
        case (2)
            b(:2, 1) = [s, t]
            b(:2, 2) = [-1.0_rk, 1.0_rk]
            return
        case (3)
            b(:3, 1) = [s * s, 2 * t * s, t * t]
            b(:3, 2) = [-2 * s, 2 * (s - t), 2 * t]
            return
        case default
            b(1, 1) = 1
        end select
        do k = 2, n
            if (k == n) then
                b(1, 2) = -(n - 1) * b(1, 1)
                do i = 2, n - 1
                    b(i, 2) = (n - 1) * (b(i - 1, 1) - b(i, 1))
                end do
                b(n, 2) = (n - 1) * b(n - 1, 1)
            end if
            b(k, 1) = t * b(k - 1, 1)
            do i = k - 1, 2, -1
                b(i, 1) = t * b(i - 1, 1) + s * b(i, 1)
            end do
            b(1, 1) = s * b(1, 1)
        end do
    end subroutine bernstein

    !> Joint homogeneous value and first derivatives on the unit square.
    !! Called on both Cartesian and ray-projected nets. No automatic arrays
    !! proportional to the degrees or the number of spans are needed.
    pure subroutine jet(net, order, t, basis, point, du, dv)
        integer, intent(in) :: order(2)
        real(rk), intent(in) :: net(4, product(order)), t(2)
        real(rk), contiguous, intent(out) :: basis(:, :, :)
        real(rk), intent(out) :: point(4), du(4), dv(4)
        real(rk) :: row(4), tangent(4)
        integer :: i, j, k

        call bernstein(order(1), t(1), basis(:, :, 1))
        call bernstein(order(2), t(2), basis(:, :, 2))
        point = 0
        du = 0
        dv = 0
        k = 0
        do j = 1, order(2)
            k = k + 1
            row = basis(1, 1, 1) * net(:, k)
            tangent = basis(1, 2, 1) * net(:, k)
            do i = 2, order(1)
                k = k + 1
                row = row + basis(i, 1, 1) * net(:, k)
                tangent = tangent + basis(i, 2, 1) * net(:, k)
            end do
            point = point + basis(j, 1, 2) * row
            du = du + basis(j, 1, 2) * tangent
            dv = dv + basis(j, 2, 2) * row
        end do
    end subroutine jet

    pure subroutine evaluate(self, ie, uv, work, hit)
        class(surface_query), intent(in) :: self
        integer, intent(in) :: ie
        real(rk), intent(in) :: uv(2)
        type(surface_workspace), intent(inout) :: work
        type(surface_hit), intent(out) :: hit
        real(rk) :: lo(2), hi(2)

        hit = surface_hit()
        if (.not. ready(self, ie, work) .or. .not. all(ieee_is_finite(uv))) return
        lo = self%span(ie)%domain(:, 1)
        hi = self%span(ie)%domain(:, 2)
        if (any(uv < lo) .or. any(uv > hi)) return
        call differential(self, ie, (uv - lo) / (hi - lo), work, hit)
        hit%uv = uv
        hit%uvw = volume_parameters(self, uv)
    end subroutine evaluate

    pure function volume_parameters(self, uv) result(uvw)
        class(surface_query), intent(in) :: self
        real(rk), intent(in) :: uv(2)
        real(rk) :: uvw(3)

        select case (self%fixed_axis)
        case (1)
            uvw = [self%fixed_value, uv]
        case (2)
            uvw = [uv(1), self%fixed_value, uv(2)]
        case default
            uvw = [uv, self%fixed_value]
        end select
    end function volume_parameters

    pure subroutine differential(self, ie, t, work, hit)
        class(surface_query), intent(in) :: self
        integer, intent(in) :: ie
        real(rk), intent(in) :: t(2)
        type(surface_workspace), intent(inout) :: work
        type(surface_hit), intent(inout) :: hit
        real(rk) :: point(4), u(4), v(4), delta(3), scale_u, scale_v, length, width(2)

        hit%status = ray_unresolved
        call jet(self%control(:, :, ie), self%order, t, work%basis, point, u, v)
        if (point(4) <= 0) return
        associate (span => self%span(ie))
            width = span%domain(:, 2) - span%domain(:, 1)
            hit%uv = (1 - t) * span%domain(:, 1) + t * span%domain(:, 2)
            hit%uvw = volume_parameters(self, hit%uv)
            delta = point(1:3) / point(4)
            hit%xyz = span%anchor + delta
            hit%du = ((u(1:3) - delta * u(4)) / point(4)) / width(1)
            hit%dv = ((v(1:3) - delta * v(4)) / point(4)) / width(2)
            if (.not. all(ieee_is_finite(hit%du)) .or. .not. all(ieee_is_finite(hit%dv))) return
            hit%status = ray_found
            hit%normal = 0
            hit%ambiguous = .true.
            scale_u = maxval(abs(hit%du))
            scale_v = maxval(abs(hit%dv))
            if (scale_u <= 0 .or. scale_v <= 0 .or. span%orientation == 0) return
            hit%normal = frame_cross(hit%du / scale_u, hit%dv / scale_v)
            length = sqrt(dot_product(hit%normal, hit%normal))
            if (length <= 64 * eps) then
                hit%normal = 0
                return
            end if
            hit%normal = span%orientation * hit%normal / length
            hit%ambiguous = .false.
        end associate
    end subroutine differential

    !> Intersect one literal span with O + t D for a unit D. Both ends of
    !! [t_min,t_max] are included, in world units. The optional any_hit
    !! permits early exit at an isolated hit. A cancellation or exhausted
    !! work budget cannot certify a miss or hide a possibly nearer branch.
    pure subroutine intersect(self, ie, origin, direction, t_min, t_max, work, hit, any_hit, cancelled, max_subdivisions)
        class(surface_query), intent(in) :: self
        integer, intent(in) :: ie
        real(rk), intent(in) :: origin(3), direction(3), t_min, t_max
        type(surface_workspace), intent(inout) :: work
        type(surface_hit), intent(out) :: hit
        logical, optional, intent(in) :: any_hit, cancelled
        integer, optional, intent(in) :: max_subdivisions
        integer :: top, n, limit, axis, unknown, steps
        real(rk) :: length, tol, distance_tol, nearest, untested, lower, upper, t(2), uv(2), distance, lower_tol
        logical :: accept_any, excluded, unique, solved, coincident, corner, planar
        type(region) :: box

        hit = surface_hit()
        if (.not. ready(self, ie, work)) return
        if (.not. all(ieee_is_finite(origin)) .or. .not. all(ieee_is_finite(direction))) return
        if (.not. ieee_is_finite(t_min) .or. .not. ieee_is_finite(t_max)) return
        if (t_min < 0 .or. t_max < t_min .or. maxval(abs(direction)) > 2) return
        if (abs(dot_product(direction, direction) - 1) > 256 * eps) return
        limit = 2048
        if (present(max_subdivisions)) limit = max_subdivisions
        if (limit < 0) return
        accept_any = .false.
        if (present(any_hit)) accept_any = any_hit
        hit%status = ray_unresolved
        if (maxval(abs(origin)) > safe_limit) return
        if (present(cancelled)) then
            if (cancelled) return
        end if

        n = product(self%order)
        call project_ray(self, ie, origin, direction, work%net(:, :n, 1), length)
        tol = (12 + 2 * sum(self%order)) * eps
        distance_tol = tol * length
        lower_tol = merge(16 * eps * t_min, distance_tol, t_min > 0)
        nearest = t_max
        untested = huge(1.0_rk)
        unknown = ray_miss
        planar = .false.
        hit%status = ray_miss
        top = 1
        work%stack(top) = region([0.0_rk, 0.0_rk], [1.0_rk, 1.0_rk], 0)
        do while (top > 0)
            box = work%stack(top)
            top = top - 1
            associate (net => work%net(:, :n, top + 1))
                call hull(net, length, tol, lower, upper, excluded, corner)
                if (excluded .or. upper < t_min - lower_tol .or. lower - distance_tol > nearest) cycle
                if (any(self%order < 2)) then
                    hit%status = ray_unresolved
                    return
                end if
                if (hit%status == ray_found .and. lower >= nearest) cycle

                solved = .false.
                unique = .false.
                coincident = .false.
                if (corner) then
                    call boundary(net, self%order, merge(tol, eps, box%depth == 0), length, t_min, nearest, &
                        t, distance, solved, coincident)
                    if (box%depth > 0 .and. .not. planar) coincident = .false.
                end if
                if (solved) then
                    unique = .true.
                else
                    call derivative_hull(net, self%order, box%hi - box%lo, unique, axis)
                    if (.not. unique .and. .not. coincident) then
                        ! A curved patch can become numerically flat near a
                        ! tangent. Only the original net may establish rank.
                        if (box%depth == 0 .and. upper - lower > distance_tol) planar = on_plane(net, self%order, tol)
                        if (planar .and. lower >= t_min - lower_tol .and. upper - distance_tol <= nearest) then
                            coincident = on_plane(net, self%order, tol)
                        end if
                    end if
                    if (.not. coincident) then
                        call solve_local(net, self%order, work%basis, tol, t, distance, solved, steps, excluded)
                        hit%iterations = hit%iterations + steps
                        if (excluded) cycle
                        distance = distance * length
                    end if
                end if
                if (coincident) then
                    if (lower < untested) then
                        untested = lower
                        unknown = ray_coincident
                    end if
                    cycle
                end if
                if (solved) then
                    if (distance >= t_min - lower_tol .and. distance - distance_tol <= nearest) then
                        if (hit%status /= ray_found .or. distance < nearest) then
                            uv = box%lo + t * (box%hi - box%lo)
                            nearest = min(t_max, max(t_min, distance))
                            hit%status = ray_found
                            if (accept_any .and. .not. planar) exit
                        end if
                    end if
                    if (unique) cycle
                    if (upper - lower <= distance_tol .and. hit%status == ray_found) cycle
                end if

                if (.not. solved .and. outside_hull(net, tol)) cycle
                if (hit%subdivisions >= limit .or. box%depth >= stack_size - 1 .or. &
                    maxval(box%hi - box%lo) <= 16 * eps) then
                    if (lower < untested) then
                        untested = lower
                        unknown = ray_unresolved
                    end if
                    cycle
                end if
            end associate
            call subdivide(work, top, self%order, box, axis)
            hit%subdivisions = hit%subdivisions + 1
        end do

        if (unknown /= ray_miss) then
            if (hit%status /= ray_found .or. (.not. accept_any .and. untested < nearest - distance_tol) .or. &
                (planar .and. unknown == ray_coincident .and. untested - distance_tol <= nearest)) then
                hit%status = unknown
                hit%ambiguous = .true.
                return
            end if
        end if
        if (hit%status /= ray_found) return
        call differential(self, ie, uv, work, hit)
        hit%distance = nearest
        hit%residual = scaled_norm((hit%xyz - origin) - nearest * direction)
        if (hit%residual > 4 * distance_tol + 8 * eps * maxval(abs(hit%xyz))) hit%status = ray_unresolved
        if (.not. hit%ambiguous) call classify_contact(self, ie, uv, direction, tol, work, hit)
    end subroutine intersect

    !> A double root has O(sqrt(residual)) parameter uncertainty. At shallow
    !! incidence check for a change of facing over that neighborhood before
    !! certifying an entering or leaving crossing. This is diagnostic only.
    pure subroutine classify_contact(self, ie, t, direction, tol, work, hit)
        class(surface_query), intent(in) :: self
        integer, intent(in) :: ie
        real(rk), intent(in) :: t(2), direction(3), tol
        type(surface_workspace), intent(inout) :: work
        type(surface_hit), intent(inout) :: hit
        type(surface_hit) :: neighbor
        real(rk) :: incidence, uv(2)
        integer :: axis, side

        incidence = dot_product(hit%normal, direction)
        hit%ambiguous = abs(incidence) <= angle_tol
        if (hit%ambiguous .or. abs(incidence) > sqrt(angle_tol)) return
        do axis = 1, 2
            do side = -1, 1, 2
                uv = t
                uv(axis) = min(1.0_rk, max(0.0_rk, uv(axis) + side * 2 * sqrt(tol)))
                call differential(self, ie, uv, work, neighbor)
                if (neighbor%status /= ray_found .or. neighbor%ambiguous .or. &
                    dot_product(neighbor%normal, direction) * incidence <= 0) then
                    hit%ambiguous = .true.
                    return
                end if
            end do
        end do
    end subroutine classify_contact

    !> Project homogeneous controls into an orthonormal ray frame. The first
    !! two coordinates vanish at a root. The third divided by the fourth is
    !! distance in units of length. Centering first avoids multiplying large
    !! world translations by the rational weights and then subtracting them.
    pure subroutine project_ray(self, ie, origin, direction, net, length)
        class(surface_query), intent(in) :: self
        integer, intent(in) :: ie
        real(rk), intent(in) :: origin(3), direction(3)
        real(rk), contiguous, intent(out) :: net(:, :)
        real(rk), intent(out) :: length
        real(rk) :: a(3), b(3), x(3), shift(3), w
        integer :: k

        a = 0
        a(minloc(abs(direction), dim = 1)) = 1
        b = frame_cross(direction, a)
        b = b / sqrt(dot_product(b, b))
        a = frame_cross(b, direction)
        shift = self%span(ie)%anchor - origin
        length = max(maxval(abs(shift)), maxval(self%span(ie)%bounds(:, 2) - self%span(ie)%bounds(:, 1)), tiny(eps))
        do k = 1, size(net, 2)
            w = self%control(4, k, ie)
            x = (self%control(1:3, k, ie) + w * shift) / length
            net(1, k) = dot_product(a, x)
            net(2, k) = dot_product(b, x)
            net(3, k) = dot_product(direction, x)
            net(4, k) = w
        end do
    end subroutine project_ray

    !> Positive weights bound each dehomogenized coordinate by its controls.
    pure subroutine hull(net, length, tol, lower, upper, excluded, boundary_candidate)
        real(rk), contiguous, intent(in) :: net(:, :)
        real(rk), intent(in) :: length, tol
        real(rk), intent(out) :: lower, upper
        logical, intent(out) :: excluded, boundary_candidate
        real(rk) :: lo(3), hi(3), x(3)
        integer :: k

        lo = huge(eps)
        hi = -huge(eps)
        boundary_candidate = .false.
        do k = 1, size(net, 2)
            x = net(1:3, k) / net(4, k)
            lo = min(lo, x)
            hi = max(hi, x)
            if (max(abs(x(1)), abs(x(2))) <= tol) boundary_candidate = .true.
        end do
        lower = lo(3) * length
        upper = hi(3) * length
        excluded = any(lo(:2) > tol) .or. any(hi(:2) < -tol)
    end subroutine hull

    !> A supporting line through projected zero isolates a corner or a
    !! collapsed edge (e.g. a pole). An entire edge on the ray with varying
    !! depth instead gives a continuum. Never infer a normal at a pole.
    pure subroutine boundary(net, order, tol, length, near, far, t, distance, isolated, coincident)
        real(rk), contiguous, intent(in) :: net(:, :)
        integer, intent(in) :: order(2)
        real(rk), intent(in) :: tol, length, near, far
        real(rk), intent(out) :: t(2), distance
        logical, intent(out) :: isolated, coincident
        integer :: n, a, b, j, k, corner(4), stride(4)
        real(rk) :: x(3), axis(2), lo, hi, r
        logical :: different

        n = size(net, 2)
        isolated = .false.
        coincident = .false.
        corner = [1, order(1), n, n - order(1) + 1]
        stride = [1, order(1), -1, -order(1)]
        do j = 1, 4
            a = corner(j)
            if (maxval(abs(net(:2, a))) > tol * net(4, a)) cycle
            b = corner(mod(j, 4) + 1)
            lo = length * net(3, a) / net(4, a)
            hi = length * net(3, b) / net(4, b)
            if (min(hi, lo) >= far .or. max(hi, lo) <= near .or. abs(hi - lo) <= tol * length) cycle
            do k = a, b, stride(j)
                if (maxval(abs(net(:2, k))) > tol * net(4, k)) exit
            end do
            if (k /= b + stride(j)) cycle
            coincident = .true.
            return
        end do
        do j = 1, 4
            a = corner(j)
            if (maxval(abs(net(:2, a))) <= tol * net(4, a)) exit
        end do
        if (j > 4) return
        t = [real(mod(a - 1, order(1)), rk), real((a - 1) / order(1), rk)] / (order - 1)
        distance = net(3, a) / net(4, a)
        axis = 0
        different = .false.
        do k = 1, n
            x = net(1:3, k) / net(4, k)
            r = maxval(abs(x(:2)))
            if (r <= tol) then
                different = different .or. abs(x(3) - distance) > tol
            else
                axis = axis + x(:2) / r
            end if
        end do
        distance = distance * length
        if (different) return
        r = maxval(abs(axis))
        if (r > 0) axis = axis / r
        do k = 1, n
            if (maxval(abs(net(:2, k))) <= tol * net(4, k)) cycle
            if (dot_product(net(:2, k), axis) <= tol * net(4, k)) return
        end do
        isolated = .true.
    end subroutine boundary

    !> A plane containing the ray projects to a line through zero. Opposite
    !! corner signs witness a crossing of that line within the clipped region.
    pure logical function on_plane(net, order, tol) result(coincident)
        real(rk), contiguous, intent(in) :: net(:, :)
        integer, intent(in) :: order(2)
        real(rk), intent(in) :: tol
        real(rk) :: axis(2), largest, r, value, lo, hi
        integer :: k, n

        n = size(net, 2)
        coincident = .false.
        largest = 0
        axis = 0
        do k = 1, n
            r = maxval(abs(net(:2, k))) / net(4, k)
            if (r <= largest) cycle
            largest = r
            axis = net(:2, k) / net(4, k)
        end do
        if (largest <= tol) return
        axis = axis / largest
        lo = 0
        hi = 0
        do k = 1, n
            if (abs(axis(1) * net(2, k) - axis(2) * net(1, k)) > tol * net(4, k)) return
            if (k /= 1 .and. k /= order(1) .and. k /= n - order(1) + 1 .and. k /= n) cycle
            value = dot_product(axis, net(:2, k)) / net(4, k)
            lo = min(lo, value)
            hi = max(hi, value)
        end do
        coincident = lo < -tol .and. hi > tol
    end function on_plane

    !> The two columns of the homogeneous residual Jacobian are convex
    !! combinations of forward differences. If the determinant interval
    !! excludes zero, every average Jacobian along a line is nonsingular.
    !! Integrating between two putative roots then proves uniqueness. This
    !! deliberately says nothing about existence, which requires a witness.
    pure subroutine derivative_hull(net, order, width, unique, axis)
        real(rk), contiguous, intent(in) :: net(:, :)
        integer, intent(in) :: order(2)
        real(rk), intent(in) :: width(2)
        logical, intent(out) :: unique
        integer, intent(out) :: axis
        real(rk) :: lo(2, 2), hi(2, 2), delta(2), a(4), b(4), variation(2), margin
        integer :: i, j, k

        lo = huge(eps)
        hi = -huge(eps)
        k = 0
        do j = 1, order(2)
            do i = 1, order(1)
                k = k + 1
                if (i > 1) then
                    delta = net(:2, k) - net(:2, k - 1)
                    lo(:, 1) = min(lo(:, 1), delta)
                    hi(:, 1) = max(hi(:, 1), delta)
                end if
                if (j > 1) then
                    delta = net(:2, k) - net(:2, k - order(1))
                    lo(:, 2) = min(lo(:, 2), delta)
                    hi(:, 2) = max(hi(:, 2), delta)
                end if
            end do
        end do
        a = [lo(1, 1) * lo(2, 2), lo(1, 1) * hi(2, 2), hi(1, 1) * lo(2, 2), hi(1, 1) * hi(2, 2)]
        b = [lo(2, 1) * lo(1, 2), lo(2, 1) * hi(1, 2), hi(2, 1) * lo(1, 2), hi(2, 1) * hi(1, 2)]
        margin = 32 * eps * max(maxval(abs(a)), maxval(abs(b)))
        unique = minval(a) - maxval(b) > margin .or. minval(b) - maxval(a) > margin
        variation = maxval(hi - lo, dim = 1) * (order - 1)
        if (unique .or. minval(variation) >= 0.75_rk * maxval(variation)) then
            axis = maxloc(width, dim = 1)
        else
            axis = maxloc(variation, dim = 1)
            if (width(axis) <= 8 * eps) axis = 3 - axis
        end if
    end subroutine derivative_hull

    !> Damped, box-constrained Newton. Failure to progress triggers
    !! subdivision, never rejection. Projective residuals are divided by W
    !! for the merit test but differentiated in homogeneous coordinates.
    pure subroutine solve_local(net, order, basis, tol, t, distance, solved, steps, excluded)
        real(rk), contiguous, intent(in) :: net(:, :)
        integer, intent(in) :: order(2)
        real(rk), contiguous, intent(out) :: basis(:, :, :)
        real(rk), intent(in) :: tol
        real(rk), intent(out) :: t(2), distance
        logical, intent(out) :: solved, excluded
        integer, intent(out) :: steps
        real(rk) :: p(4), u(4), v(4), det, residual, prev, delta(2), trial(2), last(2), scale_u, scale_v

        solved = .false.
        distance = 0
        excluded = .false.
        t = 0.5_rk
        last = t
        prev = huge(eps)
        do steps = 1, 14
            call jet(net, order, t, basis, p, u, v)
            if (p(4) <= 0) return
            residual = maxval(abs(p(:2))) / p(4)
            distance = p(3) / p(4)
            solved = residual <= tol
            if (residual <= 0.5_rk * eps) return
            if (residual >= prev) then
                if (solved .or. steps >= 6) return
                t = 0.5_rk * (last + t)
                cycle
            end if
            scale_u = maxval(abs(u(:2)))
            scale_v = maxval(abs(v(:2)))
            if (min(scale_u, scale_v) <= tiny(eps)) return
            u(:2) = u(:2) / scale_u
            v(:2) = v(:2) / scale_v
            det = u(1) * v(2) - u(2) * v(1)
            if (abs(det) <= 32 * eps) return
            delta(1) = ((p(1) * v(2) - p(2) * v(1)) / det) / scale_u
            delta(2) = ((p(2) * u(1) - p(1) * u(2)) / det) / scale_v
            if (solved .and. maxval(abs(delta)) <= 16 * eps) return
            trial = min(1.0_rk, max(0.0_rk, t - delta))
            ! At a clipped Newton step minimize the remaining linearized
            ! residual along the free edge. Simple componentwise clipping
            ! is poorly conditioned for oblique rays through a seam.
            if (t(1) - delta(1) /= trial(1)) then
                trial(2) = t(2) - dot_product(v(:2), p(:2) + (trial(1) - t(1)) * scale_u * u(:2)) / &
                    (scale_v * dot_product(v(:2), v(:2)))
                trial(2) = min(1.0_rk, max(0.0_rk, trial(2)))
            else if (t(2) - delta(2) /= trial(2)) then
                trial(1) = t(1) - dot_product(u(:2), p(:2) + (trial(2) - t(2)) * scale_v * v(:2)) / &
                    (scale_u * dot_product(u(:2), u(:2)))
                trial(1) = min(1.0_rk, max(0.0_rk, trial(1)))
            end if
            if (all(t == trial)) then
                if (solved) return
                ! At a clamped boundary the tangent often gives a separating
                ! line even when neither coordinate interval rejects the ray.
                excluded = separated(net, [-u(2), u(1)], tol)
                if (.not. excluded) excluded = separated(net, [-v(2), v(1)], tol)
                return
            end if
            if (steps == 14) return
            last = t
            prev = residual
            t = trial
        end do
    end subroutine solve_local

    !> Try to enclose all projected controls in an angular sector narrower
    !! than pi. The two extreme directions suggest a separating axis. Verify
    !! it against every control so rounding in the angle comparisons cannot
    !! produce a false miss. Called only after a Newton failure.
    pure logical function outside_hull(net, tol) result(outside)
        real(rk), contiguous, intent(in) :: net(:, :)
        real(rk), intent(in) :: tol
        real(rk) :: left(2), right(2), axis(2), value(2), r
        integer :: k

        outside = .false.
        left = net(:2, 1)
        right = left
        do k = 2, size(net, 2)
            value = net(:2, k)
            if (left(1) * value(2) > left(2) * value(1)) left = value
            if (right(1) * value(2) < right(2) * value(1)) right = value
        end do
        if (min(maxval(abs(left)), maxval(abs(right))) <= 0) return
        left = left / maxval(abs(left))
        right = right / maxval(abs(right))
        axis = [left(2) - right(2), right(1) - left(1)]
        r = maxval(abs(axis))
        if (r > 0) outside = separated(net, axis / r, tol)
    end function outside_hull

    pure logical function separated(net, axis, tol) result(outside)
        real(rk), contiguous, intent(in) :: net(:, :)
        real(rk), intent(in) :: axis(2), tol
        real(rk) :: sign_axis(2), margin
        integer :: k

        outside = .false.
        ! Project the arithmetic error in the two homogeneous components
        ! onto this axis. Reserve the other half of the solve tolerance
        ! for evaluating the Bernstein sum and the final world-space hit.
        margin = 0.5_rk * tol * sum(abs(axis))
        sign_axis = sign(1.0_rk, dot_product(axis, net(:2, 1))) * axis
        do k = 1, size(net, 2)
            if (dot_product(sign_axis, net(:2, k)) <= margin * net(4, k)) return
        end do
        outside = .true.
    end function separated

    !> In-place de Casteljau halving. The left child occupies its parent's
    !! slot and the right child takes one free slot. Keep the nearer child
    !! on top of the DFS stack. No intermediate surface objects are built.
    pure subroutine subdivide(work, top, order, box, axis)
        type(surface_workspace), intent(inout) :: work
        integer, intent(inout) :: top
        integer, intent(in) :: order(2), axis
        type(region), intent(in) :: box
        integer :: n, stride, line, first, i, j, k
        real(rk) :: mid, lo, hi, temp(4)
        type(region) :: left, right

        n = product(order)
        stride = merge(1, order(1), axis == 1)
        left = box
        right = box
        mid = 0.5_rk * (box%lo(axis) + box%hi(axis))
        left%hi(axis) = mid
        right%lo(axis) = mid
        left%depth = box%depth + 1
        right%depth = box%depth + 1
        associate (a => work%net(:, :n, top + 1), b => work%net(:, :n, top + 2))
            do line = 0, order(3 - axis) - 1
                first = 1 + line * merge(order(1), 1, axis == 1)
                do i = 0, order(axis) - 1
                    k = first + (order(axis) - 1) * stride
                    b(:, k - i * stride) = a(:, k)
                    do j = order(axis) - 1, i + 1, -1
                        k = first + j * stride
                        a(:, k) = 0.5_rk * (a(:, k) + a(:, k - stride))
                    end do
                end do
            end do
            lo = huge(eps)
            hi = huge(eps)
            do k = 1, n
                lo = min(lo, a(3, k) / a(4, k))
                hi = min(hi, b(3, k) / b(4, k))
            end do
            if (lo < hi) then
                do k = 1, n
                    temp = a(:, k)
                    a(:, k) = b(:, k)
                    b(:, k) = temp
                end do
                work%stack(top + 1) = right
                work%stack(top + 2) = left
            else
                work%stack(top + 1) = left
                work%stack(top + 2) = right
            end if
        end associate
        top = top + 2
    end subroutine subdivide
end module forcad_core_rays
