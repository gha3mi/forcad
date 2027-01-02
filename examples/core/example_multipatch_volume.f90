!> Join both seams of a split pipe and check every hexahedron in its conforming mesh.
program example_multipatch_volume
    use forcad_core, only: rk, volume, multipatch_volume, mesh, diagnostic
    implicit none(type, external)

    real(rk), parameter :: bore = 30, outer = 40, length = 100  ! mm
    integer, parameter :: nu = 24, nv = 4, nw = 20  ! Cells per half turn, through the wall and along the pipe.
    type(volume) :: shell
    type(multipatch_volume) :: pipe
    type(mesh) :: grid
    type(diagnostic) :: issue
    integer :: side, cell, counts(3, 2)
    real(rk) :: direction, jacobian, ratio, worst
    logical :: ok

    ! Reverse both radii to turn the second half by 180 degrees without reversing orientation.
    do side = 1, 2
        direction = 3 - 2*side
        call shell%half_ring([0.0_rk, 0.0_rk, 0.0_rk], direction*outer, direction*bore, length)
        if (.not. shell%err%ok) error stop shell%err%get_message()
        call pipe%add_patch(shell)
        if (.not. pipe%err%ok) error stop pipe%err%get_message()
    end do
    call pipe%connect(1, "u_max", 2, "u_min", continuity=0)
    if (.not. pipe%err%ok) error stop pipe%err%get_message()
    call pipe%connect(2, "u_max", 1, "u_min", continuity=0)
    if (.not. pipe%err%ok) error stop pipe%err%get_message()

    counts(:, 1) = [nu, nv, nw/2] + 1
    counts(:, 2) = [nu, nv/2, nw] + 1
    call pipe%sample(counts=counts, synchronize=.true.)
    if (.not. pipe%err%ok) error stop pipe%err%get_message()
    call grid%from_samples(pipe, ok, issue)
    if (.not. ok) error stop issue%get_message()

    ! The two shared faces remove two complete rows of duplicate radial and axial nodes.
    if (size(grid%points, 1) /= 2*nu*(nv + 1)*(nw + 1)) error stop "Unmerged pipe seams"
    if (size(grid%cells, 1) /= 2*nu*nv*nw) error stop "Incomplete pipe mesh"
    worst = 1
    do cell = 1, size(grid%cells, 1)
        call grid%quality(cell, jacobian, ratio, ok)
        if (.not. ok .or. jacobian <= 0) error stop "Invalid hex orientation"
        worst = min(worst, ratio)
    end do
    print "(i0,a,i0,a,f6.2)", size(grid%points, 1), " nodes and ", size(grid%cells, 1), " hexes. Min edge ratio ", worst
    call grid%export("build/multipatch_volume.vtk", issue)
    if (.not. issue%ok) error stop issue%get_message()
end program example_multipatch_volume
