!> Fill four boundary curves into a crowned section and six boundary faces into a solid.
program example_boundary_fill
    use forcad_core, only: rk, curve, surface, volume
    implicit none(type, external)

    real(rk), parameter :: span = 60.0_rk, height = 20.0_rk, rise = 9.0_rk, depth = 30.0_rk
    real(rk), parameter :: offset(3) = [0.0_rk, 0.0_rk, depth]
    type(curve) :: edges(4)
    type(surface) :: faces(6)
    type(volume) :: block
    real(rk) :: corners(4, 3), crown(3, 3), capacity, expected
    integer :: i

    ! Edges 1 and 2 run up the jambs. Edges 3 and 4 span the floor and the parabolic roof.
    corners(1, :) = [0.0_rk, 0.0_rk, 0.0_rk]
    corners(2, :) = [span, 0.0_rk, 0.0_rk]
    corners(3, :) = [0.0_rk, height, 0.0_rk]
    corners(4, :) = [span, height, 0.0_rk]
    call edges(1)%define(points=corners([1, 3], :))
    call edges(2)%define(points=corners([2, 4], :))
    call edges(3)%define(points=corners([1, 2], :))
    crown(1, :) = corners(3, :)
    crown(2, :) = [span / 2, height + 2 * rise, 0.0_rk]
    crown(3, :) = corners(4, :)
    call edges(4)%define(points=crown)
    do i = 1, 4
        if (.not. edges(i)%err%ok) error stop edges(i)%err%get_message()
    end do

    ! Fill one cap. Its opposite is translated along Z and each edge defines a side wall.
    call faces(5)%fill(edges, orient=.false.)
    if (.not. faces(5)%err%ok) error stop faces(5)%err%get_message()
    faces(6) = faces(5)
    call faces(6)%transform(offset=offset)
    if (.not. faces(6)%err%ok) error stop faces(6)%err%get_message()
    do i = 1, 4
        call faces(i)%extrude(edges(i), vector=offset)
        if (.not. faces(i)%err%ok) error stop faces(i)%err%get_message()
    end do

    ! The anchor fixes U-min. ForCAD matches the other boundaries and their spline spaces.
    call block%fill(faces, anchor=1)
    if (.not. block%err%ok) error stop block%err%get_message()
    call block%volume(capacity)
    if (.not. block%err%ok) error stop block%err%get_message()
    expected = span * (height + 2 * rise / 3) * depth
    print "(a,f12.4)", "Filled volume (mm^3) ", capacity
    if (abs(capacity - expected) > 1.0e-10_rk * expected) error stop "Boundary volume mismatch"

    call block%sample(counts=[25, 9, 11])
    if (.not. block%err%ok) error stop block%err%get_message()
    call block%export_samples("build/boundary_fill.vtk")
    if (.not. block%err%ok) error stop block%err%get_message()
end program example_boundary_fill
