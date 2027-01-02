!> Solve Poisson's equation on the unit cube and sample the solution as a scalar spline.
program example_poisson_volume
    use forcad_core, only: rk, volume, algebra, analysis_data
    implicit none(type, external)

    real(rk), parameter :: wave_number = 2.0_rk * acos(-1.0_rk)
    real(rk), parameter :: max_error = 1.0e-4_rk
    real(rk), parameter :: tolerance = 100.0_rk * epsilon(1.0_rk)
    integer, parameter :: resolution(3) = [50, 50, 50]
    type(volume) :: cube
    type(analysis_data) :: data
    real(rk), allocatable :: sampled(:, :)
    logical :: ok
    integer :: direction, e, q, i, n
    integer, allocatable :: elements(:, :), ids(:), free(:)
    real(rk), allocatable :: basis(:, :), gradient(:, :, :), dv(:), points(:, :), controls(:, :)
    real(rk), allocatable :: stiffness(:, :), load(:, :), interior(:, :), coefficients(:, :)
    real(rk) :: exact, error_squared

    ! Split the degree-five patch into three knot spans along each axis.
    call cube%box(lengths=[1.0_rk, 1.0_rk, 1.0_rk], counts=[6, 6, 6])
    if (.not. cube%err%ok) error stop cube%err%get_message()
    do direction = 1, 3
        call cube%refine(direction, divisions=3)
        if (.not. cube%err%ok) error stop cube%err%get_message()
    end do
    elements = cube%elements()
    controls = cube%control_points()
    n = size(controls, 1)
    allocate(ids(size(elements, 2)))
    allocate(stiffness(n, n), load(n, 1), coefficients(n, 1), source=0.0_rk)

    do e = 1, size(elements, 1)
        ids(:) = elements(e, :)
        call cube%ansatz_element(e, basis, gradient, dv, xg=points)
        if (.not. cube%err%ok) error stop cube%err%get_message()
        load(ids, 1) = load(ids, 1) + matmul(basis, dv * product(sin(wave_number * points), dim=1))

        ! Weight both gradients by sqrt(dV) so each matrix product sums over all quadrature points.
        do q = 1, size(dv)
            gradient(:, :, q) = gradient(:, :, q) * sqrt(dv(q))
        end do
        do direction = 1, 3
            stiffness(ids, ids) = stiffness(ids, ids) + &
                matmul(gradient(:, direction, :), transpose(gradient(:, direction, :)))
        end do
    end do

    ! All six faces have zero prescribed values. Solve only for the interior coefficients.
    free = pack([(i, i=1,n)], all(controls > tolerance .and. controls < 1.0_rk - tolerance, dim=2))
    call cube%analysis(data)
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%add_set("Interior", "coefficient", free)
    if (.not. data%err%ok) error stop data%err%get_message()
    interior = algebra%solve(stiffness(free, free), load(free, :))
    if (size(interior) == 0) error stop "Volume solve failed"
    coefficients(free, 1) = interior(:, 1)

    ! Compare the computed field with the sine mode at the physical quadrature points.
    error_squared = 0.0_rk
    do e = 1, size(elements, 1)
        ids(:) = elements(e, :)
        call cube%ansatz_element(e, basis, gradient, dv, xg=points)
        if (.not. cube%err%ok) error stop cube%err%get_message()
        do q = 1, size(dv)
            exact = product(sin(wave_number * points(:, q))) / (3.0_rk * wave_number**2)
            error_squared = error_squared + (dot_product(basis(:, q), coefficients(ids, 1)) - exact)**2 * dv(q)
        end do
    end do
    print "(a,i0,a,i0,a,i0)", "Elements = ", size(elements, 1), ", DOFs = ", n, ", free DOFs = ", size(free)
    print "(a,es11.4)", "L2 error norm = ", sqrt(error_squared)
    if (.not. (sqrt(error_squared) < max_error)) error stop "Check the mesh resolution or boundary values"

    ! The returned coefficients use the same numbering and basis as the original patch.
    call data%add_field("u", "coefficient", coefficients)
    if (.not. data%err%ok) error stop data%err%get_message()
    call cube%export_controls("build/poisson_volume_coefficients.vtk", &
        point_data=coefficients, field_names=["u"])
    if (.not. cube%err%ok) error stop cube%err%get_message()
    call cube%sample(counts=resolution)
    if (.not. cube%err%ok) error stop cube%err%get_message()
    allocate(sampled(product(resolution), 1))
    call cube%sample_field(data, data%field_id("u"), resolution, sampled, ok)
    if (.not. ok) error stop "Could not sample the solution"
    call cube%export_samples("build/poisson_volume_field.vtk", &
        point_data=sampled, field_names=["u"])
    if (.not. cube%err%ok) error stop cube%err%get_message()
end program example_poisson_volume
