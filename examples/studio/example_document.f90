!> Read a plate mesh once and keep only the field and named region.
module example_document_callbacks
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk
    implicit none(type, external)
    private
    public :: sample_plate
    integer, parameter, public :: divisions(3) = [4, 8, 1]

    real(rk), allocatable, protected, public :: temperatures(:)
    integer, allocatable, protected, public :: fixed(:)
    integer(int64), protected, public :: revision

contains

    subroutine sample_plate(nodes, cells, node_offset, cell_offset, stamp)
        real(rk), intent(in) :: nodes(:,:)
        integer, intent(in) :: cells(:,:), node_offset, cell_offset
        integer(int64), intent(in) :: stamp
        integer :: i

        if (node_offset /= 0 .or. cell_offset /= 0) error stop "Expected a single plate"
        if (size(cells,1) /= product(divisions)) error stop "Unexpected plate mesh"
        if (size(nodes,1) /= product(divisions+1)) error stop "Unexpected node count"
        revision = stamp
        fixed = pack([(i, i=1,size(nodes,1))], abs(nodes(:,3)) < 1e-12_rk)
        temperatures = 300.0_rk + 2.0_rk*nodes(:,3)
    end subroutine sample_plate
end module example_document_callbacks

!> Build, mesh and save an editable plate without opening a window.
program example_document
    use example_document_callbacks, only: sample_plate, divisions, temperatures, fixed, revision
    use forcad_core, only: rk, surface
    use forcad_render, only: material
    use forcad_studio, only: document_t => document, target_t => target
    implicit none(type, external)

    character(*), parameter :: path = "build/document.fcad"
    character(*), parameter :: source = "build/document.f90"
    real(rk), parameter :: lengths(2) = [20.0_rk, 40.0_rk], thickness = 5.0_rk
    logical :: exists
    type(document_t), target :: project, reopened
    type(surface) :: base
    type(target_t) :: profile, plate, grid
    real(rk) :: capacity
    real(rk), allocatable :: probe(:)

    inquire (file=path, exist=exists)
    if (exists) error stop "Move the existing " // path // " before regenerating it."
    inquire (file=source, exist=exists)
    if (exists) error stop "Move the existing " // source // " before regenerating it."

    call project%initialize()
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%set_units(model="mm")
    if (.not. project%err%ok) error stop project%err%get_message()

    call base%rectangle(lengths=lengths, counts=[2, 2])
    if (.not. base%err%ok) error stop base%err%get_message()
    call project%add(base, profile, "Profile")
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%extrude(profile, [0.0_rk, 0.0_rk, thickness], plate, "Plate")
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%set_visibility(profile, .false.)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%set_material(plate, material(rgb=[65, 170, 210]), name="Blue")
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Studio takes cell counts. These three counts give 32 hexes.
    call project%generate_mesh(plate, divisions, grid)
    if (.not. project%err%ok) error stop project%err%get_message()

    ! An external solver can use these arrays directly. Here a linear
    ! temperature distribution supplies a known result for every row.
    call project%visit_mesh(grid, sample_plate)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%add_set(grid, "Base", "node", fixed, revision=revision)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%add_field(grid, "Temperature", "node", temperatures, "K", revision)
    if (.not. project%err%ok) error stop project%err%get_message()

    call project%measure(plate, capacity)
    if (.not. project%err%ok) error stop project%err%get_message()
    if (abs(capacity - product(lengths)*thickness) > 1e-8_rk) error stop "Unexpected plate volume"
    call project%save(path)
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Read back the field, then export a Core program that rebuilds the geometry and mesh.
    call reopened%open(path)
    if (.not. reopened%err%ok) error stop reopened%err%get_message()
    if (reopened%count(3) /= 1 .or. reopened%mesh_count() /= 1) error stop "Incomplete plate project"
    call grid%mesh(1)
    call reopened%probe_field(grid, "Temperature", fixed(1), probe)
    if (.not. reopened%err%ok) error stop reopened%err%get_message()
    if (abs(probe(1)-300.0_rk) > 1e-10_rk) error stop "Unexpected temperature at the base"
    call reopened%export_fortran(source)
    if (.not. reopened%err%ok) error stop reopened%err%get_message()
    print "(a,f9.2,a,i0)", "Plate volume ", capacity, " mm^3, mesh ID ", grid%id
    print "(a)", "Saved " // path, "Exported " // source
end program example_document
