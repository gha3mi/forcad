!> Lay out washers on a flange. A single thickness edit also moves every washer.
program example_parametric_project
    use forcad_core, only: rk, model, pattern, circular_pattern
    use forcad_studio, only: document_t => document, selection_t => selection, target
    implicit none(type, external)

    character(*), parameter :: path = "build/parametric-project.fcad"
    integer, parameter :: positions = 8
    real(rk), parameter :: axis(3) = [0, 0, 1]
    type(model) :: design
    type(document_t), target :: project
    type(selection_t) :: parts
    type(target) :: flange, mesh
    character(24) :: names(positions+1)
    integer, allocatable :: users(:)
    integer :: i, thickness
    logical :: exists, current

    inquire (file=path, exist=exists)
    if (exists) error stop "Move the existing " // path // " before regenerating it."

    ! Dimensions in mm. Keep a constant edge allowance when the outside radius changes.
    call design%set_parameter("Thickness", "12 mm")
    call design%set_parameter("OuterRadius", "80 mm")
    call design%set_parameter("PitchRadius", "OuterRadius - 16 mm")

    ! Loft inwards so U x V points along the positive extrusion axis.
    call design%circle("Rim", "OuterRadius")
    call design%circle("Bore", "30 mm")
    call design%loft("Profile", [character(4) :: "Rim", "Bore"], degree=1)
    call design%extrude("Flange", "Profile", "Thickness")
    call design%tube("Blank", "5 mm", "10 mm", "2 mm")
    call design%move("Washer", "Blank", [character(12) :: "PitchRadius", "0", "Thickness"])
    if (.not. design%err%ok) error stop design%err%get_message()
    thickness = design%id("Thickness")

    ! The seed counts as one position. Stop one step short of 360 degrees.
    call design%pattern("Circle", "Washer", pattern(mode=circular_pattern, copies=positions-1, &
        direction=axis), angle=2*acos(-1.0_rk)/positions)
    if (.not. design%err%ok) error stop design%err%get_message()
    names(1:2) = [character(24) :: "Flange", "Washer"]
    do i = 1, positions-1
        write (names(i+2), "(a,i0)") "Washer ", i+1
        call design%instance(trim(names(i+2)), "Circle", i)
        if (.not. design%err%ok) error stop design%err%get_message()
    end do

    ! Publish only the visible features. Their input definitions remain linked.
    call project%initialize()
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%set_units(model="mm")
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%add(design, names, parts)
    if (.not. project%err%ok) error stop project%err%get_message()
    flange = parts%at(1)
    call project%dependencies("Thickness", users=users)
    if (.not. project%err%ok) error stop project%err%get_message()
    print "(a,i0)", "Features driven directly by Thickness = ", size(users)
    call project%generate_mesh(flange, [64, 10, 3], mesh)
    if (.not. project%err%ok) error stop project%err%get_message()
    call inspect_height("Initial", 12.0_rk)

    call project%set_expression(thickness, "16 mm")
    if (.not. project%err%ok) error stop project%err%get_message()
    call inspect_height("Edited", 16.0_rk)
    call project%undo()
    if (.not. project%err%ok) error stop project%err%get_message()
    call inspect_height("Undo", 12.0_rk)
    call project%redo()
    if (.not. project%err%ok) error stop project%err%get_message()
    call inspect_height("Redo", 16.0_rk)

    call project%update_meshes()
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%mesh_sizing(mesh, current=current)
    if (.not. project%err%ok) error stop project%err%get_message()
    if (.not. current) error stop "The updated mesh is out of date"
    call project%save(path)
    if (.not. project%err%ok) error stop project%err%get_message()
    print "(a)", "Open " // path // " and choose Model > Parameters"

contains

    subroutine inspect_height(action, expected)
        character(*), intent(in) :: action
        real(rk), intent(in) :: expected
        real(rk) :: xyz(3)
        integer :: part

        call project%probe(flange, [0.0_rk, 0.0_rk, 1.0_rk], xyz)
        if (.not. project%err%ok) error stop project%err%get_message()
        if (abs(xyz(3)-expected) > 1e-8_rk) error stop "Incorrect flange thickness"
        do part = 2, parts%count()
            call project%probe(parts%at(part), [0.0_rk, 0.0_rk, 0.0_rk], xyz)
            if (.not. project%err%ok) error stop project%err%get_message()
            if (abs(xyz(3)-expected) > 1e-8_rk) error stop "Washer lost contact with the flange"
        end do
        print "(a,f6.2,a)", action // "  Washer seat = ", xyz(3), " mm"
    end subroutine inspect_height
end program example_parametric_project
