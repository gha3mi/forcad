!> Map an existing hexahedral mesh into a NURBS block without changing shared node IDs.
program example_mesh_mapping
    use forcad_core, only: rk, volume, mesh, analysis_data
    implicit none(type, external)

    real(rk), parameter :: lengths(3) = [100.0_rk, 40.0_rk, 10.0_rk]  ! mm
    type(volume) :: block
    type(mesh) :: grid
    type(analysis_data) :: data
    logical :: ok
    real(rk) :: value(1)
    integer :: unit, i, status, hex_nodes(8)

    open(newunit=unit, file="examples/core/data/nodes.csv", status="old", action="read")
    allocate(grid%points(row_count(unit), 3))
    do i = 1, size(grid%points, 1)
        read (unit, *, iostat=status) grid%points(i, :)
        if (status /= 0) error stop "Expected three coordinates per node"
    end do
    close(unit)

    ! Convert the file's perimeter ordering to tensor-product ordering, with U varying fastest.
    open(newunit=unit, file="examples/core/data/hexes.csv", status="old", action="read")
    allocate(grid%cells(row_count(unit), 8))
    do i = 1, size(grid%cells, 1)
        read (unit, *, iostat=status) hex_nodes
        if (status /= 0) error stop "Expected eight node IDs per hexahedron"
        grid%cells(i, :) = hex_nodes([1, 2, 4, 3, 5, 6, 8, 7])
    end do
    close(unit)

    ! Prepare a named node set and attach a known linear temperature profile
    ! directly to the imported mesh, in the same order used by a solver.
    call grid%analysis(data)
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%add_set("Base", "node", pack([(i, i=1,size(grid%points, 1))], grid%points(:, 3) == 0.0_rk))
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%add_field("Temperature", "node", 300.0_rk + grid%points(:, 3), "K")
    if (.not. data%err%ok) error stop data%err%get_message()
    call grid%evaluate_field(data, data%field_id("Temperature"), 1, [0.5_rk, 0.5_rk, 0.5_rk], value, ok)
    if (.not. ok) error stop "Could not interpolate temperature"
    if (abs(value(1) - 300.0_rk - sum(grid%points(grid%cells(1, :), 3))/8) > 1e-10_rk) then
        error stop "A trilinear hex must give the mean nodal temperature at its center"
    end if
    print "(a,f8.2,a)", "First cell center temperature = ", value, " K"

    call block%box(lengths=lengths, counts=[2, 2, 2])
    if (.not. block%err%ok) error stop block%err%get_message()
    call block%to_nurbs(points=grid%points, cells=grid%cells)
    if (.not. block%err%ok) error stop block%err%get_message()
    call block%export_samples("build/mesh_mapping.vtk")
    if (.not. block%err%ok) error stop block%err%get_message()
    print "(i0,a,i0,a)", size(grid%points, 1), " nodes and ", size(grid%cells, 1), " hexahedra"

contains

    integer function row_count(file) result(count)
        integer, intent(in) :: file
        integer :: io

        count = 0
        do
            read (file, "(a)", iostat=io)
            if (is_iostat_end(io)) exit
            if (io /= 0) error stop "Cannot count mesh records"
            count = count + 1
        end do
        rewind(file)
    end function row_count
end program example_mesh_mapping
