!> Solve Poisson's equation on the unit square with zero boundary values and a sinusoidal load.
program example_poisson_surface
    use forcad_core, only: rk, surface, algebra, analysis_data
    implicit none(type, external)

    real(rk), parameter :: wave_number = 2.0_rk * acos(-1.0_rk)
    real(rk), parameter :: max_error = 1.0e-8_rk
    real(rk), parameter :: tolerance = 100.0_rk * epsilon(1.0_rk)
    integer, parameter :: resolution(2) = [50, 50]
    type(surface) :: square
    type(analysis_data) :: data
    real(rk), allocatable :: sampled(:, :)
    logical :: ok
    integer :: direction, e, q, i, j, n, nlocal
    integer, allocatable :: elements(:, :), ids(:), free(:)
    real(rk), allocatable :: basis(:, :), gradient(:, :, :), area(:), points(:, :), controls(:, :)
    real(rk), allocatable :: stiffness(:, :), local_stiffness(:, :), load(:, :), interior(:, :), coefficients(:, :)
    real(rk) :: exact, error_squared

    ! The rectangle lies in the XY plane. Split each axis of this degree-nine patch into eight spans.
    call square%rectangle(lengths=[1.0_rk, 1.0_rk], counts=[10, 10])
    if (.not. square%err%ok) error stop square%err%get_message()
    do direction = 1, 2
        call square%refine(direction, divisions=8)
        if (.not. square%err%ok) error stop square%err%get_message()
    end do
    elements = square%elements()
    controls = square%control_points()
    n = size(controls, 1)
    nlocal = size(elements, 2)
    allocate(ids(nlocal), local_stiffness(nlocal, nlocal))
    allocate(stiffness(n, n), load(n, 1), coefficients(n, 1), source=0.0_rk)

    ! Integrate grad(N_i) dot grad(N_j) and N_i f over each element before adding its contribution.
    do e = 1, size(elements, 1)
        ids(:) = elements(e, :)
        call square%ansatz_element(e, basis, gradient, area, xg=points)
        if (.not. square%err%ok) error stop square%err%get_message()
        local_stiffness = 0.0_rk
        do q = 1, size(area)
            do j = 1, nlocal
                local_stiffness(:, j) = local_stiffness(:, j) + area(q) * &
                    (gradient(:, 1, q) * gradient(j, 1, q) + gradient(:, 2, q) * gradient(j, 2, q))
            end do
        end do
        stiffness(ids, ids) = stiffness(ids, ids) + local_stiffness
        load(ids, 1) = load(ids, 1) + matmul(basis, area * product(sin(wave_number * points(:2, :)), dim=1))
    end do

    ! The clamped edge coefficients stay zero. Solve only for interior controls.
    free = pack([(i, i=1,n)], all(controls(:, :2) > tolerance .and. controls(:, :2) < 1.0_rk - tolerance, dim=2))
    call square%analysis(data)
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%add_set("Interior", "coefficient", free)
    if (.not. data%err%ok) error stop data%err%get_message()
    interior = algebra%solve(stiffness(free, free), load(free, :))
    if (size(interior) == 0) error stop "Surface solve failed"
    coefficients(free, 1) = interior(:, 1)

    ! For this sine mode the exact solution is the load divided by 8 pi squared.
    error_squared = 0.0_rk
    do e = 1, size(elements, 1)
        ids(:) = elements(e, :)
        call square%ansatz_element(e, basis, gradient, area, xg=points)
        if (.not. square%err%ok) error stop square%err%get_message()
        do q = 1, size(area)
            exact = product(sin(wave_number * points(:2, q))) / (2.0_rk * wave_number**2)
            error_squared = error_squared + (dot_product(basis(:, q), coefficients(ids, 1)) - exact)**2 * area(q)
        end do
    end do
    print "(a,i0,a,i0,a,i0)", "Elements = ", size(elements, 1), ", DOFs = ", n, ", free DOFs = ", size(free)
    print "(a,es11.4)", "L2 error norm = ", sqrt(error_squared)
    if (.not. (sqrt(error_squared) < max_error)) error stop "Check the mesh resolution or boundary values"

    ! The returned coefficients use the same numbering and basis as the original patch.
    call data%add_field("u", "coefficient", coefficients)
    if (.not. data%err%ok) error stop data%err%get_message()
    call square%export_controls("build/poisson_surface_coefficients.vtk", &
        point_data=coefficients, field_names=["u"])
    if (.not. square%err%ok) error stop square%err%get_message()
    call square%sample(counts=resolution)
    if (.not. square%err%ok) error stop square%err%get_message()
    allocate(sampled(product(resolution), 1))
    call square%sample_field(data, data%field_id("u"), resolution, sampled, ok)
    if (.not. ok) error stop "Could not sample the solution"
    call square%export_samples("build/poisson_surface_field.vtk", &
        point_data=sampled, field_names=["u"])
    if (.not. square%err%ok) error stop square%err%get_message()
end program example_poisson_surface
