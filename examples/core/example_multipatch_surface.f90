!> Mesh two curved roof panels with a smooth crown and one row of shared nodes.
program example_multipatch_surface
    use forcad_core, only: rk, surface, multipatch_surface, mesh, diagnostic
    implicit none(type, external)

    real(rk), parameter :: half_span = 3000, rise = 850, depth = 4800  ! mm
    integer, parameter :: nu = 12, nv = 20  ! Cells across each panel and along the crown.
    type(surface) :: panel
    type(multipatch_surface) :: roof
    type(mesh) :: grid
    type(diagnostic) :: issue
    real(rk) :: xyz(6, 3)
    integer :: side, j, last, first, counts(2, 2)
    logical :: ok

    ! Quadratic sections have identical first derivatives at the crown.
    xyz(:, 2) = [0, 0, 0, 1, 1, 1] * depth
    do side = 1, 2
        xyz(:, 1) = half_span * ([-2, -1, 0, -2, -1, 0] / 2.0_rk + (side - 1))
        xyz(:, 3) = merge([0, 1, 1, 0, 1, 1], [1, 1, 0, 1, 1, 0], side == 1) * rise
        call panel%define(counts=[3, 2], points=xyz)
        if (.not. panel%err%ok) error stop panel%err%get_message()
        call roof%add_patch(panel)
        if (.not. roof%err%ok) error stop roof%err%get_message()
    end do
    call roof%connect(1, "u_max", 2, "u_min", continuity=1)
    if (.not. roof%err%ok) error stop roof%err%get_message()

    ! Sample counts include both endpoints. Let Core reconcile the two requests along V.
    counts(:, 1) = [nu + 1, nv + 1]
    counts(:, 2) = [nu + 1, nv/2 + 1]
    call roof%sample(counts=counts, synchronize=.true.)
    if (.not. roof%err%ok) error stop roof%err%get_message()
    call grid%from_samples(roof, ok, issue)
    if (.not. ok) error stop issue%get_message()

    ! For each pair of adjacent quads, both endpoints must have the same global IDs.
    if (size(grid%points, 1) /= (2*nu + 1)*(nv + 1)) error stop "Duplicate crown nodes"
    if (size(grid%cells, 1) /= 2*nu*nv) error stop "Incomplete roof mesh"
    do j = 1, nv
        last = j*nu
        first = nu*nv + (j - 1)*nu + 1
        if (any(grid%cells(last, [2, 4]) /= grid%cells(first, [1, 3]))) error stop "Disconnected crown"
    end do
    print "(i0,a,i0,a)", size(grid%points, 1), " nodes and ", size(grid%cells, 1), " quadrilaterals"
    call grid%export("build/multipatch_surface.vtk", issue)
    if (.not. issue%ok) error stop issue%get_message()
end program example_multipatch_surface
