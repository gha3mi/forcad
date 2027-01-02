!> Measure incremental design edits, shared control sensitivities and isogeometric analysis.
module benchmark_core_analysis
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use forcad_core, only: rk, volume_t => volume, multipatch_volume, model, algebra, diagnostic, mesh, analysis_data, simulation
    use benchmark_core_timing, only: measurement, checked_abs
    implicit none(type, external)
    private

    public :: regeneration, sensitivity, poisson, result_fields
    real(rk), allocatable :: host_result(:, :)
    real(rk), parameter :: wave(3) = acos(-1.0_rk)/[3, 1, 1]

contains

    ! Stack plates on successive end faces. Only the stack depends on Width.
    subroutine regeneration(scale, m)
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(model) :: design
        type(volume_t) :: top
        integer :: i, layers, evaluated, rebuilt
        integer(int64) :: independent
        character(32) :: plate, profile
        real(rk) :: corner(3)

        layers = 2 * scale
        call design%set_parameter("Width", "20 mm")
        call design%box("Independent", 1, 2, 3)
        independent = design%revision("Independent")
        profile = "Base"
        call design%rectangle(profile, "Width", "2 * Width")
        do i = 1, layers
            write(plate, "('Plate',i0)") i
            call design%extrude(plate, profile, "5 mm")
            if (i < layers) then
                write(profile, "('Face',i0)") i
                call design%end_face(profile, plate)
            end if
        end do
        if (.not. design%err%ok) error stop design%err%get_message()

        m%work = 2 * layers
        call m%start()
        call design%set_value("Width", 30.0_rk)
        call m%stop()

        if (.not. design%err%ok) error stop design%err%get_message()
        call design%statistics(evaluated, rebuilt)
        if (rebuilt /= m%work .or. evaluated /= rebuilt + 1) error stop "Unexpected regeneration count"
        if (design%revision("Independent") /= independent) error stop "Unrelated feature regenerated"
        call design%volume(plate, top)
        if (.not. design%err%ok) error stop design%err%get_message()
        corner = top%evaluate([1.0_rk, 1.0_rk, 1.0_rk])
        call m%check(real(maxval(checked_abs(corner - [30, 60, 5 * layers])), real64))
    end subroutine regeneration

    ! Differentiate both volume integrals with respect to the same face control and log weight.
    subroutine sensitivity(m)
        type(measurement), intent(inout) :: m
        integer, parameter :: face_control(2) = [15, 13], rule(3) = [8, 8, 8]
        real(rk), parameter :: x0 = 1.5_rk, w0 = 1.25_rk, h = epsilon(1.0_rk)**0.25_rk
        type(multipatch_volume) :: pair
        type(volume_t) :: member(2)
        type(diagnostic) :: issue
        integer, allocatable :: offset(:), map(:)
        integer :: p, first, last, row(2), joint
        real(rk), allocatable :: basis(:, :), grad(:, :, :), dv(:), dpoint(:, :, :), dlogw(:, :)
        real(rk), allocatable :: local_x(:, :), local_eta(:), global_x(:, :), global_eta(:)
        real(rk) :: measures(2), analytic(3, 2), difference(3, 2)

        call build_pair(x0, w0, member, pair)
        offset = pair%dof_offsets()
        allocate(local_x(offset(3), 3), local_eta(offset(3)))
        m%work = size(member) * product(rule)
        call m%start()
        do p = 1, size(member)
            call member(p)%ansatz_element(1, basis, grad, dv, quadrature_order=rule, &
                dmeasure_dxc=dpoint, dmeasure_dlogwc=dlogw, strict=.true.)
            if (.not. member(p)%err%ok) error stop member(p)%err%get_message()
            first = offset(p) + 1
            last = offset(p + 1)
            measures(p) = sum(dv)
            local_x(first:last, :) = sum(dpoint, dim=3)
            local_eta(first:last) = sum(dlogw, dim=2)
        end do
        call pair%assemble_sensitivities(local_x, local_eta, global_x, global_eta, err=issue, map=map)
        call m%stop()

        if (.not. issue%ok) error stop issue%get_message()
        row = offset(1:2) + face_control
        if (.not. allocated(map)) error stop "Missing design variable map"
        if (size(map) /= offset(3)) error stop "Incomplete design variable map"
        joint = map(row(1))
        if (joint < 1 .or. joint /= map(row(2))) error stop "Expected one shared control"
        analytic(1:2, 1) = local_x(row, 1)
        analytic(1:2, 2) = local_eta(row) / w0
        analytic(3, :) = [global_x(joint, 1), global_eta(joint) / w0]

        ! Central differences are independent of the analytic derivative calculation.
        difference(1:2, 1) = (volumes_at(x0 + h, w0) - volumes_at(x0 - h, w0)) / (2 * h)
        difference(1:2, 2) = (volumes_at(x0, w0 + h) - volumes_at(x0, w0 - h)) / (2 * h)
        difference(3, :) = sum(difference(1:2, :), dim=1)
        m%tolerance = 10 * h**2
        call m%check(real(maxval(checked_abs(analytic - difference)), real64))
        call m%check(real(sum(measures) - 3, real64))
        call m%check(real(maxval(checked_abs(analytic(3, :))), real64))

    contains

        subroutine build_pair(x, weight, parts, domain)
            real(rk), intent(in) :: x, weight
            type(volume_t), intent(out) :: parts(2)
            type(multipatch_volume), intent(out), optional :: domain
            integer :: i

            do i = 1, size(parts)
                call parts(i)%box([real(i, rk), 1.0_rk, 1.0_rk], counts=[3, 3, 3])
                if (i == 2) call parts(i)%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
                call parts(i)%set_control_points(value=x, index=face_control(i), coordinate=1)
                call parts(i)%set_weights(value=weight, index=face_control(i))
                if (.not. parts(i)%err%ok) error stop parts(i)%err%get_message()
                if (present(domain)) call domain%add_patch(parts(i))
            end do
            if (.not. present(domain)) return
            call domain%connect(1, "u_max", 2, "u_min", continuity=0)
            if (.not. domain%err%ok) error stop domain%err%get_message()
        end subroutine build_pair

        function volumes_at(x, weight) result(measured)
            real(rk), intent(in) :: x, weight
            real(rk) :: measured(2)
            type(volume_t) :: parts(2)
            integer :: i

            call build_pair(x, weight, parts)
            do i = 1, size(parts)
                call parts(i)%volume(measured(i), quadrature_order=rule, strict=.true.)
                if (.not. parts(i)%err%ok) error stop parts(i)%err%get_message()
            end do
        end function volumes_at
    end subroutine sensitivity

    ! The scalar field x + 2y - 3z is exact on linear hexes and rational
    ! trilinear patches. Compare to closed-form physical coordinates.
    subroutine result_fields(name, scale, m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(volume_t) :: block
        type(mesh) :: grid
        type(analysis_data) :: data
        real(rk), allocatable :: output(:, :), controls(:, :)
        real(rk) :: x, y, z, offset, spacing
        integer :: i, j, k, row, n
        logical :: ok, iga

        n = 16 * scale
        m%work = n**3
        call block%box([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        if (name /= "field-fem" .and. name /= "field-iga") then
            call field_series(block, n, m, name)
            return
        end if
        allocate(output(m%work, 1))
        iga = name == "field-iga"
        if (iga) then
            ! Weights alternate 1 and 3 along U, giving x(u) = 3u/(1+2u).
            call block%set_weights(weights=[1, 3, 1, 3, 1, 3, 1, 3] * 1.0_rk)
            call block%analysis(data)
            if (.not. data%err%ok) error stop data%err%get_message()
            controls = block%control_points()
            call data%add_field("f", "coefficient", controls(:, 1) + 2 * controls(:, 2) - 3 * controls(:, 3))
            if (.not. data%err%ok) error stop data%err%get_message()
            offset = 1.0_rk
            spacing = 1.0_rk / (n - 1)
            call m%start()
            call block%sample_field(data, 1, [n, n, n], output, ok)
            call m%stop()
            if (.not. ok) error stop "Could not evaluate IGA result"
        else
            call grid%generate(block, [n, n, n] + 1, ok)
            if (.not. ok) error stop "Could not prepare hex mesh"
            call grid%analysis(data)
            if (.not. data%err%ok) error stop data%err%get_message()
            call data%add_field("f", "node", grid%points(:, 1) + 2 * grid%points(:, 2) - 3 * grid%points(:, 3))
            if (.not. data%err%ok) error stop data%err%get_message()
            offset = 0.5_rk
            spacing = 1.0_rk / n
            call m%start()
            do row = 1, m%work
                call grid%evaluate_field(data, 1, row, [0.5_rk, 0.5_rk, 0.5_rk], output(row, :), ok)
                if (.not. ok) error stop "Could not interpolate FEM result"
            end do
            call m%stop()
        end if

        row = 0
        do k = 1, n
            z = (k - offset) * spacing
            do j = 1, n
                y = (j - offset) * spacing
                do i = 1, n
                    x = (i - offset) * spacing
                    if (iga) x = 3 * x / (1 + 2 * x)
                    row = row + 1
                    call m%check(real(output(row, 1) - (x + 2 * y - 3 * z), real64))
                end do
            end do
        end do
    end subroutine result_fields

    ! Reuse a nodal frame on the same unit cube. The exact vector field is
    ! u(x,t) = (1 + t) x. Interpolate one third of the way along the last interval.
    subroutine field_series(block, n, m, name)
        type(volume_t), intent(inout) :: block
        integer, intent(in) :: n
        type(measurement), intent(inout) :: m
        character(*), intent(in) :: name
        real(rk), parameter :: times(*) = [0.0_rk, 0.5_rk, 2.0_rk], t = 1.0_rk
        integer(int64), parameter :: real_bytes = storage_size(0.0_rk) / 8, index_bytes = storage_size(0) / 8
        type(mesh) :: grid
        type(analysis_data) :: data, frame
        type(simulation) :: connection
        integer :: i, c
        real(rk) :: time, progress
        logical :: ok, available, finished

        call grid%generate(block, [n, n, n], ok)
        if (.not. ok) error stop "Could not prepare time series mesh"
        call block%clear()
        call grid%analysis(data)
        if (.not. data%err%ok) error stop data%err%get_message()
        call data%add_field("U", "node", grid%points)
        if (.not. data%err%ok) error stop data%err%get_message()
        ! Numeric payload only. Setup and checks are untimed.
        m%work = size(grid%points, 1)
        m%geometry_bytes = size(grid%points) * real_bytes + size(grid%cells) * index_bytes
        select case (name)
        case ("field-record")
            ! Time a single overwrite in an already full rolling history.
            call data%append_step(0.0_rk, capacity = 2)
            if (data%err%has_error()) error stop data%err%get_message()
            call data%append_step(0.5_rk)
            if (data%err%has_error()) error stop data%err%get_message()
            call data%update_field("U", (1.0_rk + t) * grid%points)
            if (data%err%has_error()) error stop data%err%get_message()
            m%scratch_bytes = (3 * size(grid%points) + 2) * real_bytes
            call m%start()
            call data%append_step(t)
            call m%stop()
            if (data%err%has_error()) error stop data%err%get_message()
            if (data%step_count() /= 2 .or. data%step_time(1) /= 0.5_rk) error stop "Invalid rolling window"
            call data%read_step(frame, step=2)
        case ("field-solver")
            ! Time a publication into a reusable field. The external host
            ! supplies an already computed result on the original numbering.
            allocate(host_result, source = (1.0_rk + t) * grid%points)
            call data%move_to(frame)
            call connection%connect(begin_publication, publish_solution)
            call connection%update(frame)
            if (.not. connection%err%ok) error stop connection%err%get_message()
            m%scratch_bytes = 2 * size(grid%points) * real_bytes
            call m%start()
            call connection%poll(frame, time, available, finished, progress)
            call m%stop()
            if (.not. connection%err%ok) error stop connection%err%get_message()
            if (.not. available .or. .not. finished .or. time /= t .or. progress /= 1.0_rk) error stop "Invalid publication"
            call connection%disconnect()
            deallocate(host_result)
        case ("field-series")
            call data%snapshot(frame)
            do i = 1, size(times)
                call data%update_field("U", (1.0_rk + times(i)) * grid%points)
                if (.not. data%err%ok) error stop data%err%get_message()
                call data%append_step(times(i))
                if (.not. data%err%ok) error stop data%err%get_message()
            end do

            m%scratch_bytes = ((size(times) + 2) * size(grid%points) + size(times)) * real_bytes
            call m%start()
            call data%read_step(frame, time=t, interpolate=.true.)
            call m%stop()
        case default
            error stop "Unknown field benchmark"
        end select

        if (.not. frame%err%ok) error stop frame%err%get_message()
        do c = 1, size(grid%points, 2)
            do i = 1, m%work
                call m%check(real(frame%value(1, i, c) - (1.0_rk + t) * grid%points(i, c), real64))
            end do
        end do
    end subroutine field_series

    subroutine begin_publication(fields)
        type(analysis_data), intent(inout) :: fields

        if (fields%entity_count("node") /= size(host_result, 1)) error stop "Solver numbering mismatch"
    end subroutine begin_publication

    subroutine publish_solution(fields, time, available, finished, progress)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time, progress
        logical, intent(out) :: available, finished

        call fields%update_field("U", host_result)
        time = 1.0_rk
        available = .true.
        finished = .true.
        progress = 1.0_rk
    end subroutine publish_solution

    ! Solve -Laplacian(u) = f with homogeneous Dirichlet data on two connected quadratic patches.
    ! The exact solution u = x(3-x)y(1-y)z(1-z) is in every refined space.
    subroutine poisson(name, scale, m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(volume_t) :: blocks(2)
        type(multipatch_volume) :: domain
        integer, allocatable :: elements(:, :), owner(:), local(:), free(:)
        real(rk), allocatable :: stiffness(:, :), load(:), exact(:), matrix(:, :), rhs(:, :), solution(:, :)
        integer :: p, direction, n, spans, i
        logical :: smooth

        smooth = name == "iga-sine"
        spans = scale + 1
        do p = 1, size(blocks)
            call blocks(p)%box([real(p, rk), 1.0_rk, 1.0_rk], counts=[3, 3, 3])
            if (p == 2) call blocks(p)%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
            do direction = 1, 3
                call blocks(p)%refine(direction, divisions=spans)
            end do
            if (.not. blocks(p)%err%ok) error stop blocks(p)%err%get_message()
            call domain%add_patch(blocks(p))
        end do
        call domain%connect(1, "u_max", 2, "u_min", continuity=0)
        if (.not. domain%err%ok) error stop domain%err%get_message()

        elements = domain%elements(shared=.true.)
        owner = domain%element_patch()
        local = domain%local_element()
        n = maxval(elements)
        if (n /= (2 * spans + 3) * (spans + 2)**2) error stop "Incorrect shared basis count"
        if (size(elements, 1) /= 2 * spans**3) error stop "Incorrect element count"
        allocate(stiffness(n, n), load(n), source=0.0_rk)
        if (name == "iga-assembly") call m%start()
        call assemble_system(blocks, elements, owner, local, stiffness, load, smooth)
        if (name == "iga-assembly") call m%stop()

        ! All interior coefficients are positive, with prescribed zero values on the boundary.
        allocate(exact(n))
        call exact_coefficients(blocks(1)%knots(1), domain%dof_map(), exact)
        free = pack([(i, i=1,n)], exact > 0)
        if (size(free) /= (2 * spans + 1) * spans**2) error stop "Incorrect interior basis count"
        matrix = stiffness(free, free)
        rhs = reshape(load(free), [size(free), 1])
        if (.not. smooth) call m%check(real(maxval(checked_abs(matmul(matrix, exact(free)) - load(free))), real64))

        select case (name)
        case ("iga-assembly")
            m%work = size(elements, 1)
        case ("iga-solve", "iga-sine")
            m%work = size(free)
            call m%start()
            solution = algebra%solve(matrix, rhs)
            call m%stop()
            if (any(shape(solution) /= shape(rhs))) error stop "Poisson solve failed"
            if (smooth) then
                if (maxval(checked_abs(matmul(matrix, solution(:, 1)) - load(free))) > m%tolerance) then
                    error stop "Sine Poisson residual exceeds tolerance"
                end if
                exact(free) = solution(:, 1)
                m%tolerance = 1.0_real64/spans**3
                call check_sine_error(blocks, elements, owner, local, exact, m)
            else
                call m%check(real(maxval(checked_abs(solution(:, 1) - exact(free))), real64))
            end if
        case default
            error stop "Unknown Poisson benchmark"
        end select
    end subroutine poisson

    ! Use an independent six-point rule per direction to measure the L2 norm.
    subroutine check_sine_error(blocks, elements, owner, local, coefficients, m)
        type(volume_t), intent(inout) :: blocks(:)
        integer, intent(in) :: elements(:, :), owner(:), local(:)
        real(rk), intent(in) :: coefficients(:)
        type(measurement), intent(inout) :: m
        real(rk), allocatable :: basis(:, :), gradient(:, :, :), dv(:), points(:, :)
        real(rk) :: difference, squared
        integer :: e, q

        squared = 0
        do e = 1, size(elements, 1)
            associate (block => blocks(owner(e)))
                call block%ansatz_element(local(e), basis, gradient, dv, quadrature_order=[6, 6, 6], xg=points)
                if (.not. block%err%ok) error stop block%err%get_message()
            end associate
            do q = 1, size(dv)
                difference = dot_product(coefficients(elements(e, :)), basis(:, q)) - product(sin(wave*points(:, q)))
                squared = squared + dv(q)*difference**2
            end do
        end do
        call m%check(real(sqrt(squared*8/3), real64))
    end subroutine check_sine_error

    subroutine assemble_system(blocks, elements, owner, local, stiffness, load, smooth)
        logical, intent(in) :: smooth
        type(volume_t), intent(inout) :: blocks(:)
        integer, intent(in) :: elements(:, :), owner(:), local(:)
        real(rk), intent(inout) :: stiffness(:, :), load(:)
        integer :: e, q, d, ids(size(elements, 2))
        real(rk), allocatable :: basis(:, :), gradient(:, :, :), dv(:), points(:, :)
        real(rk) :: factors(3), source

        do e = 1, size(elements, 1)
            ids = elements(e, :)
            associate (block => blocks(owner(e)))
                call block%ansatz_element(local(e), basis, gradient, dv, xg=points)
                if (.not. block%err%ok) error stop block%err%get_message()
            end associate
            do q = 1, size(dv)
                if (smooth) then
                    source = sum(wave**2)*product(sin(wave*points(:, q)))
                else
                    factors = points(:, q) * ([3, 1, 1] - points(:, q))
                    source = 2 * dot_product(factors, cshift(factors, 1))
                end if
                load(ids) = load(ids) + basis(:, q) * source * dv(q)
                gradient(:, :, q) = gradient(:, :, q) * sqrt(dv(q))
            end do
            do d = 1, 3
                stiffness(ids, ids) = stiffness(ids, ids) + matmul(gradient(:, d, :), transpose(gradient(:, d, :)))
            end do
        end do
    end subroutine assemble_system

    ! The quadratic B-spline coefficient of t(L-t) for consecutive knots a,b is L(a+b)/2 - ab.
    ! Both blocks have the same knots. Their X intervals are [0,1] and [1,3].
    subroutine exact_coefficients(knots, map, exact)
        real(rk), intent(in) :: knots(:)
        integer, intent(in) :: map(:)
        real(rk), intent(out) :: exact(:)
        real(rk) :: yz(size(knots) - 3), x(size(knots)), horizontal
        integer :: n, p, i, j, k, row

        n = size(yz)
        yz = (knots(2:n + 1) + knots(3:n + 2)) / 2 - knots(2:n + 1) * knots(3:n + 2)
        row = 0
        do p = 1, 2
            x = (p - 1) + p * knots
            do k = 1, n
                do j = 1, n
                    do i = 1, n
                        row = row + 1
                        horizontal = 3 * (x(i + 1) + x(i + 2)) / 2 - x(i + 1) * x(i + 2)
                        exact(map(row)) = horizontal * yz(j) * yz(k)
                    end do
                end do
            end do
        end do
    end subroutine exact_coefficients
end module benchmark_core_analysis
