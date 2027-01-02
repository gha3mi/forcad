module benchmark_core_geometry
    use, intrinsic :: iso_fortran_env, only: real64
    use forcad_core, only: rk, curve, surface, volume
    use benchmark_core_timing, only: measurement, checked_abs
    implicit none(type, external)
    private
    public :: construction, evaluation, measures, edit_patch, fitting, projection, export_geometry
    real(rk), parameter :: zero(3) = 0.0_rk, up(3) = [0.0_rk, 0.0_rk, 1.0_rk], pi = acos(-1.0_rk)
contains
    subroutine construction(name, m)
        character(*), intent(in) :: name
        type(measurement), intent(inout) :: m
        type(curve) :: edge, sections(2)
        type(surface) :: wall, ring
        type(volume) :: solid
        real(rk) :: ends(2, 3), point(3), expected(3)
        ends(1, :) = [2.0_rk, 0.0_rk, 0.0_rk]
        ends(2, :) = [2.0_rk, 0.0_rk, 3.0_rk]
        call edge%define(points=ends)
        select case (name)
        case ("revolve")
            call m%start()
            call wall%revolve(edge, pivot=zero, axis=up, angle=pi/2)
            call m%stop()
            expected = [0.0_rk, 2.0_rk, 3.0_rk]
            point = wall%evaluate([1.0_rk, 1.0_rk])
        case ("extrude")
            call ring%ring(center=zero, radius1=1.0_rk, radius2=2.0_rk)
            call m%start()
            call solid%extrude(ring, 3*up)
            call m%stop()
            if (.not. solid%err%ok) error stop "Extrusion failed"
            point = solid%evaluate([0.35_rk, 0.63_rk, 1.0_rk])
            expected = ring%evaluate([0.35_rk, 0.63_rk]) + 3*up
        case ("sweep")
            call sections(1)%circle(center=zero, radius=2.0_rk)
            call m%start()
            call wall%sweep(edge, sections(1), origin=ends(1, :))
            call m%stop()
            expected = [-2.0_rk, 0.0_rk, 3.0_rk]
            point = wall%evaluate([1.0_rk, 0.5_rk])
        case ("loft")
            call sections(1)%circle(center=zero, radius=2.0_rk)
            call sections(2)%circle(center=3*up, radius=1.0_rk)
            call m%start()
            call wall%loft(sections)
            call m%stop()
            expected = [1.5_rk, 0.0_rk, 1.5_rk]
            point = wall%evaluate([0.0_rk, 0.5_rk])
        case default
            error stop "Unknown construction"
        end select
        if (name /= "extrude" .and. .not. wall%err%ok) error stop "Surface construction failed"
        call m%check(real(maxval(checked_abs(point - expected)), real64))
    end subroutine construction

    subroutine evaluation(name, scale, m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(curve) :: circle
        type(surface) :: panel
        type(volume) :: block
        real(rk), allocatable :: uvw(:, :), values(:, :), positions(:, :)
        real(rk) :: expected(3)
        integer :: i, n

        n = 256*scale**2
        allocate (uvw(n, 3))
        do i = 1, n
            uvw(i, :) = (real(mod(i*[1, 43, 79], n), rk) + 0.5_rk)/n
        end do
        m%work = n
        select case (name)
        case ("evaluate-curve", "tangent-curve")
            call circle%circle(center=zero, radius=2.0_rk)
            if (.not. circle%err%ok) error stop circle%err%get_message()
            if (name == "evaluate-curve") then
                call m%start()
                values = circle%evaluate(uvw(:, 1))
                call m%stop()
                do i = 1, n
                    call m%check(real(norm2(checked_abs(values(i, :))) - 2, real64))
                end do
            else
                positions = circle%evaluate(uvw(:, 1))
                call m%start()
                values = circle%evaluate(uvw(:, 1), order=1)
                call m%stop()
                do i = 1, n
                    if (norm2(values(i, :)) <= 0) error stop "Missing tangent"
                    call m%check(real(dot_product(positions(i, :), values(i, :)), real64))
                end do
            end if
        case ("evaluate-surface", "derivative-surface")
            call panel%rectangle(lengths=[2.0_rk, 3.0_rk], counts=[2, 2])
            if (.not. panel%err%ok) error stop panel%err%get_message()
            if (name == "evaluate-surface") then
                call m%start()
                values = panel%evaluate(uvw(:, :2))
                call m%stop()
            else
                call m%start()
                values = panel%evaluate(uvw(:, :2), order=[0, 1])
                call m%stop()
            end if
            do i = 1, n
                expected = [2*uvw(i, 1), 3*uvw(i, 2), 0.0_rk]
                if (name == "derivative-surface") expected = [0.0_rk, 3.0_rk, 0.0_rk]
                call m%check(real(maxval(checked_abs(values(i, :) - expected)), real64))
            end do
        case ("evaluate-volume", "derivative-volume")
            call block%box(lengths=[2.0_rk, 3.0_rk, 4.0_rk], counts=[2, 2, 2])
            if (.not. block%err%ok) error stop block%err%get_message()
            if (name == "evaluate-volume") then
                call m%start()
                values = block%evaluate(uvw)
                call m%stop()
            else
                call m%start()
                values = block%evaluate(uvw, order=[0, 0, 1])
                call m%stop()
            end if
            do i = 1, n
                expected = [2.0_rk, 3.0_rk, 4.0_rk]*uvw(i, :)
                if (name == "derivative-volume") expected = 4*up
                call m%check(real(maxval(checked_abs(values(i, :) - expected)), real64))
            end do
        case default
            error stop "Unknown evaluation"
        end select
    end subroutine evaluation

    ! Translate and rotate the part with the camera used by benchmark-render.
    ! Changing the height translates all top controls by the same unit vector.
    subroutine annulus_height(m)
        type(measurement), intent(inout) :: m
        type(volume) :: part
        type(curve) :: rim
        type(surface) :: ring
        real(rk), parameter :: tilt(3) = [pi/2, 0.0_rk, 0.0_rk], shift(3) = [5, -4, 2]
        integer, parameter :: order(3) = [12, 4, 3]
        real(rk), allocatable :: basis(:, :), gradient(:, :, :), dv(:), dpoint(:, :, :), controls(:, :)
        integer, allocatable :: elements(:, :)
        logical, allocatable :: top(:)
        real(rk) :: result, axis(3), slope, amount
        integer :: e, pose

        call rim%circle(center=zero, radius=2.0_rk)
        call ring%ring(zero, 1.0_rk, 2.0_rk)
        call part%extrude(ring, 2.5_rk*up)
        call part%volume(result)
        if (.not. part%err%ok) error stop part%err%get_message()
        call m%check(real(result/(7.5_rk*pi) - 1, real64))
        call part%extrude(ring, 3*up)
        axis = up
        do pose = 1, 2
            if (pose == 2) then
                call rim%transform(angles=tilt, offset=shift)
                call ring%transform(angles=tilt, offset=shift)
                call part%transform(angles=tilt, offset=shift)
                axis = [0, -1, 0]
            end if
            call rim%length(result)
            if (.not. rim%err%ok) error stop rim%err%get_message()
            call m%check(real(result/(4*pi) - 1, real64))
            call ring%area(result)
            if (.not. ring%err%ok) error stop ring%err%get_message()
            call m%check(real(result/(3*pi) - 1, real64))
            call part%volume(result)
            if (.not. part%err%ok) error stop part%err%get_message()
            call m%check(real(result/(9*pi) - 1, real64))
            controls = part%control_points()
            top = matmul(controls, axis) > 1.5_rk + merge(0.0_rk, dot_product(shift, axis), pose == 1)
            elements = part%elements()
            slope = 0
            amount = 0
            call m%start()
            do e = 1, size(elements, 1)
                call part%ansatz_element(e, basis, gradient, dv, quadrature_order=order, dmeasure_dxc=dpoint)
                if (.not. part%err%ok) error stop part%err%get_message()
                amount = amount + sum(dv)
                slope = slope + sum(matmul(sum(dpoint, dim=3), axis), mask=top(elements(e, :)))
            end do
            call m%stop()
            call m%check(real(amount/(9*pi) - 1, real64))
            call m%check(real(slope/(3*pi) - 1, real64))
        end do
        m%work = 2*size(elements, 1)*product(order)
    end subroutine annulus_height

    subroutine measures(name, m)
        character(*), intent(in) :: name
        type(measurement), intent(inout) :: m
        type(curve) :: circle
        type(surface) :: ring
        type(volume) :: solid
        real(rk) :: result, expected

        select case (name)
        case ("annulus-height")
            call annulus_height(m)
            return
        case ("length")
            call circle%circle(center=zero, radius=2.0_rk)
            call m%start()
            call circle%length(result, quadrature_order=12)
            call m%stop()
            if (.not. circle%err%ok) error stop circle%err%get_message()
            expected = 4*pi
        case ("area")
            call ring%ring(center=zero, radius1=1.0_rk, radius2=2.0_rk)
            call m%start()
            call ring%area(result, quadrature_order=[12, 4])
            call m%stop()
            if (.not. ring%err%ok) error stop ring%err%get_message()
            expected = 3*pi
        case ("volume")
            call ring%ring(center=zero, radius1=1.0_rk, radius2=2.0_rk)
            call solid%extrude(ring, 3*up)
            call m%start()
            call solid%volume(result, quadrature_order=[12, 4, 3])
            call m%stop()
            if (.not. solid%err%ok) error stop solid%err%get_message()
            expected = 9*pi
        case default
            error stop "Unknown measure"
        end select
        call m%check(real(result/expected - 1, real64))
    end subroutine measures

    subroutine edit_patch(name, scale, m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(volume) :: block, left, right
        type(surface) :: section
        real(rk), allocatable :: values(:)
        real(rk) :: uvw(3), point(3)
        integer, allocatable :: copies(:), removed(:)
        integer :: i, d, reduced
        call block%box(lengths=[1.0_rk, 1.0_rk, 1.0_rk], counts=[3, 3, 3])
        values = [(real(i, rk)/(scale + 1), i=1, scale)]
        copies = [(1, i=1, scale)]
        if (name == "refine") then
            call m%start()
            do d = 1, 2
                call block%elevate_degree(direction=d, degree_steps=1)
                if (.not. block%err%ok) error stop "Elevation failed"
                call block%insert_knots(direction=d, knots=values, multiplicity=copies)
                if (.not. block%err%ok) error stop "Insertion failed"
            end do
            call m%stop()
        else if (name == "coarsen") then
            call block%elevate_degree(direction=1, degree_steps=1)
            call block%insert_knots(direction=1, knots=values, multiplicity=copies)
            call m%start()
            call block%remove_knots(direction=1, knots=values, multiplicity=copies, removed=removed)
            if (.not. block%err%ok .or. any(removed /= copies)) error stop "Removal failed"
            call block%reduce_degree(direction=1, degree_steps=1, tolerance=1.0e-9_rk, reduced=reduced)
            call m%stop()
            if (.not. block%err%ok .or. reduced /= 1) error stop "Reduction failed"
        else
            call m%start()
            call block%split(direction=1, parameter=0.4_rk, left=left, right=right)
            section = block%slice(direction=1, parameter=0.4_rk)
            call m%stop()
            if (.not. (left%err%ok .and. right%err%ok .and. section%err%ok)) error stop "Split or section failed"
        end if
        do i = 0, 20
            uvw = [real(i, rk)/20, real(mod(i, 7), rk)/6, real(mod(i, 9), rk)/8]
            if (name == "split-section") then
                uvw(1) = 0.4_rk
                point = left%evaluate(uvw)
                call m%check(real(maxval(checked_abs(point - right%evaluate(uvw))), real64))
                call m%check(real(maxval(checked_abs(point - section%evaluate(uvw(2:3)))), real64))
            else
                point = block%evaluate(uvw)
            end if
            call m%check(real(maxval(checked_abs(point - uvw)), real64))
        end do
    end subroutine edit_patch
    pure function fit_point(u, v, w, rational) result(point)
        real(rk), intent(in) :: u, v, w
        logical, intent(in) :: rational
        real(rk) :: point(3), x
        x = u
        if (rational) x = 1.2_rk*u/(1 + 0.2_rk*u)
        point = [x + 0.15_rk*v, v + 0.04_rk*x, w + 0.25_rk*x + 0.15_rk*x*v]
    end function fit_point

    subroutine fitting(name, scale, m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(curve) :: profile
        type(surface) :: sheet
        type(volume) :: body
        integer, parameter :: max_fit_iterations = 500
        integer :: dim, n, ny, nz, i, j, k, row
        logical :: rational
        real(rk), allocatable :: uvw(:, :), data(:, :)
        real(rk) :: u, v, w, point(3), ends(2, 3)
        rational = index(name, "nurbs") > 0
        dim = 1
        if (index(name, "surface") > 0) dim = 2
        if (index(name, "volume") > 0) dim = 3
        n = 4 + 2*scale
        ny = merge(n, 1, dim >= 2)
        nz = merge(n, 1, dim == 3)
        allocate (uvw(n*ny*nz, 3), data(n*ny*nz, 3))
        row = 0
        do k = 1, nz
            do j = 1, ny
                do i = 1, n
                    row = row + 1
                    uvw(row, :) = real([i - 1, j - 1, k - 1], rk)/(n - 1)
                    data(row, :) = fit_point(uvw(row, 1), uvw(row, 2), uvw(row, 3), rational)
                end do
            end do
        end do
        ends(1, :) = zero
        ends(2, :) = [1.0_rk, 0.0_rk, 0.0_rk]
        m%work = row
        m%tolerance = merge(2.0e-5_real64, 1.0e-10_real64, rational)
        select case (dim)
        case (1)
            call profile%define(points=ends)
            call m%start()
            if (rational) then
                call profile%fit_nurbs(uvw(:, 1), data, n, max_iterations=max_fit_iterations, tolerance=1.0e-11_rk)
            else
                call profile%fit_bspline(uvw(:, 1), data, n)
            end if
            call m%stop()
            if (.not. profile%err%ok) error stop "Curve fitting failed"
        case (2)
            call sheet%rectangle(lengths=[1.0_rk, 1.0_rk], counts=[2, 2])
            call m%start()
            if (rational) then
                call sheet%fit_nurbs(uvw(:, 1:2), data, [n, n], max_iterations=max_fit_iterations, tolerance=1.0e-11_rk)
            else
                call sheet%fit_bspline(uvw(:, 1:2), data, [n, n])
            end if
            call m%stop()
            if (.not. sheet%err%ok) error stop "Surface fitting failed"
        case (3)
            call body%box(lengths=[1.0_rk, 1.0_rk, 1.0_rk], counts=[2, 2, 2])
            call m%start()
            if (rational) then
                call body%fit_nurbs(uvw, data, [n, n, n], max_iterations=max_fit_iterations, tolerance=1.0e-11_rk)
            else
                call body%fit_bspline(uvw, data, [n, n, n])
            end if
            call m%stop()
            if (.not. body%err%ok) error stop "Volume fitting failed"
        case default
            error stop "Invalid fitting dimension"
        end select
        do i = 1, 31
            u = (i - 0.37_rk)/31
            v = merge((mod(11*i, 31) + 0.23_rk)/31, 0.0_rk, dim >= 2)
            w = merge((mod(17*i, 31) + 0.61_rk)/31, 0.0_rk, dim == 3)
            select case (dim)
            case (1)
                point = profile%evaluate(u)
            case (2)
                point = sheet%evaluate([u, v])
            case (3)
                point = body%evaluate([u, v, w])
            case default
                error stop "Invalid fitting dimension"
            end select
            call m%check(real(norm2(checked_abs(point - fit_point(u, v, w, rational))), real64))
        end do
    end subroutine fitting

    subroutine projection(name, scale, m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(surface) :: sheet
        type(volume) :: block
        integer :: id, i, n, j
        real(rk), allocatable :: query(:, :), result(:, :), expected(:, :)
        real(rk) :: uv(2), uvw(3), x, y
        real(rk) :: ends(2, 3), angle
        type(curve) :: edge
        real(rk), parameter :: parameter_tolerance = sqrt(epsilon(1.0_rk))/2
        integer :: intervals
        n = 16*scale**2
        intervals = 99
        select case (name)
        case ("nearest-grid")
            ! Reproducible query scaling on the same 100 by 100 grid at each size.
            n = merge(40000, 1000*scale**2, scale == 4)
            call sheet%rectangle(lengths=[1.0_rk, 1.0_rk], counts=[2, 2])
            call sheet%sample(counts=[intervals + 1, intervals + 1])
        case ("project-surface")
            m%tolerance = 2*sqrt(epsilon(1.0_rk))
            ends(1, :) = [2.0_rk, 0.0_rk, 0.0_rk]
            ends(2, :) = [2.0_rk, 0.0_rk, 1.0_rk]
            call edge%define(points=ends)
            call sheet%revolve(edge, zero, up, pi/2)
        case ("locate-volume")
            call block%box(lengths=[1.0_rk, 1.0_rk, 1.0_rk], counts=[2, 2, 2])
        case default
            error stop "Unknown projection"
        end select
        allocate (query(3, n), result(3, n), expected(3, n))
        do i = 1, n
            x = 1.2_rk*(i - 0.31_rk)/n - 0.1_rk
            y = 1.2_rk*(mod(7*i, n) + 0.23_rk)/n - 0.1_rk
            query(:, i) = [x, y, real(mod(i, 7), rk)/5]
            expected(:, i) = max(0.0_rk, min(1.0_rk, query(:, i)))
            if (name /= "locate-volume") expected(3, i) = 0
            if (name == "project-surface") then
                angle = (i - 0.31_rk)*pi/(2*n)
                expected(:, i) = [2*cos(angle), 2*sin(angle), min(1.0_rk, max(0.0_rk, y))]
                query(:, i) = [2.2_rk*cos(angle), 2.2_rk*sin(angle), y]
            end if
            if (name == "nearest-grid") expected(1:2, i) = real(nint(expected(1:2, i)*intervals), rk)/intervals
        end do
        m%work = n
        select case (name)
        case ("nearest-grid")
            call m%start()
            do j = 1, n
                call sheet%nearest_sample(query(:, j), result(:, j), uv, id)
            end do
        case ("project-surface")
            call m%start()
            do j = 1, n
                call sheet%closest_point(query(:, j), tolerance=parameter_tolerance, max_iterations=30, &
                                         position=result(:, j), parameters=uv)
            end do
        case ("locate-volume")
            call m%start()
            do j = 1, n
                call block%closest_point(query(:, j), tolerance=1.0e-12_rk, max_iterations=30, &
                                         position=result(:, j), parameters=uvw)
            end do
        case default
            error stop "Unknown projection"
        end select
        call m%stop()
        if (.not. (sheet%err%ok .and. block%err%ok)) error stop "Projection failed"
        do j = 1, n
            call m%check(real(norm2(checked_abs(result(:, j) - expected(:, j))), real64))
        end do
    end subroutine projection

    subroutine export_geometry(name, scale, m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(curve) :: circle
        type(volume) :: block
        character(:), allocatable :: path
        character(256) :: line
        integer :: unit, bytes, io
        logical :: marker
        if (name == "export-iges") then
            path = "forcad-benchmark.igs"
            call circle%circle(center=zero, radius=2.0_rk)
        else
            path = "forcad-benchmark.vtk"
            call block%box(lengths=[1.0_rk, 1.0_rk, 1.0_rk], counts=[2, 2, 2])
            call block%sample(counts=[8*scale + 1, 8*scale + 1, 8*scale + 1])
        end if
        open (newunit=unit, file=path, status="new", iostat=io)
        if (io /= 0) error stop "Cannot reserve benchmark export file in current directory"
        close (unit)
        call m%start()
        if (name == "export-iges") then
            call circle%export_iges(path)
        else
            call block%export_samples(path, encoding="ascii")
        end if
        call m%stop()
        open (newunit=unit, file=path, status="old", action="read")
        inquire (unit=unit, size=bytes)
        marker = .false.
        do
            read (unit, "(a)", iostat=io) line
            if (io /= 0) exit
            if (name == "export-iges") then
                if (line(73:73) == "T") marker = .true.
            else
                if (index(line, "UNSTRUCTURED_GRID") > 0) marker = .true.
            end if
        end do
        close (unit, status="delete")
        m%work = bytes
        call m%check(merge(0.0_real64, 1.0_real64, marker .and. bytes > 0))
    end subroutine export_geometry
end module benchmark_core_geometry
