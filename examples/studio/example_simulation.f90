!> Host callbacks for the analytical cantilever. The worker accesses the
!! prepared displacement buffers only while the host owns an active run.
module example_simulation_callbacks
    use, intrinsic :: iso_fortran_env, only: int64
    use fordebug, only: debug_error
    use forcad_core, only: analysis_data, feature, rk
    use forcad_studio, only: document_t => document, target_t => target
    implicit none(type, external)
    private
    public :: prepare, start, read_displacement, release_buffers

    character(*), parameter, public :: field = "Displacement"
    integer, parameter, public :: intervals = 40
    real(rk), allocatable :: peak(:,:), displacement(:,:)
    integer :: step
    logical :: prepared

contains

    ! Studio calls prepare on the document thread before each run. Borrow the
    ! current points only during visit_mesh. The worker needs only field values.
    subroutine prepare(doc, item, inputs)
        type(document_t), target, intent(inout) :: doc
        type(target_t), intent(in) :: item
        type(analysis_data), intent(inout) :: inputs
        type(feature) :: definition
        character(:), allocatable :: units

        ! Reacquire the owner on every edit. Reusing an old displacement
        ! by node index would be wrong even for an equal-size replacement.
        call doc%units(model=units)
        call doc%feature(doc%mesh_source(item), definition)
        if (.not. doc%err%ok) then
            inputs%err = doc%err
            return
        end if
        if (units /= "mm" .or. definition%operation() /= "box") then
            call inputs%err%set(severity=debug_error, code=1, category="example", location="prepare", &
                message="Incompatible beam model.", suggestion="Use the original parametric box in mm.")
            return
        end if
        prepared = .false.
        call doc%visit_mesh(item, sample_beam)
        if (.not. doc%err%ok) then
            inputs%err = doc%err
            return
        end if
        if (.not. prepared) then
            call inputs%err%set(severity=debug_error, code=1, category="example", location="prepare", &
                message="Beam axes must follow positive X, Y and Z.", &
                suggestion="Align the span, width and height with the world axes in mm.")
            return
        end if
        if (allocated(displacement)) then
            if (size(displacement,1) /= size(peak,1)) deallocate(displacement)
        end if
        if (.not. allocated(displacement)) allocate(displacement(size(peak,1),3))
        displacement(:,:) = 0.0_rk
        call inputs%add_field(field, "node", displacement, "mm")
    end subroutine prepare

    subroutine sample_beam(points, cells, node_offset, cell_offset, revision)
        real(rk), intent(in) :: points(:,:)
        integer, intent(in) :: cells(:,:), node_offset, cell_offset
        integer(int64), intent(in) :: revision
        real(rk), parameter :: force = 100.0_rk, young = 200000.0_rk
        real(rk) :: corner(3), extent(3), x, z, factor, tolerance, lower, upper
        integer :: i, axis, cell, vertex

        if (node_offset /= 0 .or. cell_offset /= 0 .or. revision < 0 .or. size(cells,2) /= 8) return
        if (size(points,2) /= 3 .or. size(points,1) == 0) return
        corner = minval(points,dim=1)
        extent = maxval(points,dim=1) - corner
        if (minval(extent) <= 0.0_rk .or. size(cells,1) == 0) return

        ! Bounding-box spans are meaningful only for an axis-aligned beam.
        ! In Core tensor order each bit of the local index selects a side.
        tolerance = 64 * epsilon(1.0_rk) * maxval(abs(corner) + extent)
        do cell = 1, size(cells,1)
            do axis = 1, 3
                lower = points(cells(cell,1),axis)
                upper = points(cells(cell,8),axis)
                if (upper <= lower) return
                do vertex = 2, 7
                    if (abs(points(cells(cell,vertex),axis) - &
                        merge(upper,lower,btest(vertex-1,axis-1))) > tolerance) return
                end do
            end do
        end do

        ! Euler–Bernoulli bending under a downward force in N. E is in N/mm².
        factor = force / (young * extent(2) * extent(3)**3 / 12)
        if (allocated(peak)) then
            if (size(peak,1) /= size(points,1)) deallocate(peak)
        end if
        if (.not. allocated(peak)) allocate(peak(size(points,1),3))
        do i = 1, size(points,1)
            x = points(i,1) - corner(1)
            z = points(i,3) - corner(3) - extent(3)/2
            peak(i,1) = factor * x * (2*extent(1)-x) * z / 2
            peak(i,2) = 0.0_rk
            peak(i,3) = -factor * x**2 * (3*extent(1)-x) / 6
        end do
        prepared = .true.
    end subroutine sample_beam

    subroutine start(fields)
        type(analysis_data), intent(inout) :: fields

        step = 0
        if (fields%entity_count("node") /= size(peak,1)) then
            call fields%err%set(severity=debug_error, code=2, category="example", location="start", &
                message="The prepared beam numbering has changed.", suggestion="Prepare the current mesh again.")
        end if
    end subroutine start

    subroutine read_displacement(fields, time, available, finished, progress)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time, progress
        logical, intent(out) :: available, finished

        progress = real(step,rk) / intervals
        time = progress
        displacement(:,:) = progress * peak
        call fields%update_field(field, displacement)
        available = .true.
        finished = step == intervals
        step = step + 1
    end subroutine read_displacement

    subroutine release_buffers()
        if (allocated(peak)) deallocate(peak)
        if (allocated(displacement)) deallocate(displacement)
    end subroutine release_buffers
end module example_simulation_callbacks

!> Ramp a tip load on a parametric cantilever. Closed-form beam theory supplies
!! the displacement field. Replace the three host callbacks to use a solver.
program example_simulation
    use, intrinsic :: iso_fortran_env, only: int64
    use example_simulation_callbacks, only: field, intervals, prepare, start, read_displacement, release_buffers
    use forcad_core, only: analysis_data, model, rk, simulation
    use forcad_studio, only: application, document_t => document, selection_t => selection, target
    implicit none(type, external)

    type(application) :: app
    type(document_t), target :: standalone
    type(document_t), pointer :: project
    type(target) :: grid
    type(simulation) :: solver
    character(64) :: platform
    integer :: height
    integer(int64) :: original

    call get_environment_variable("QT_QPA_PLATFORM", platform)
    if (platform == "offscreen") then
        project => standalone
        call project%initialize()
        if (.not. project%err%ok) error stop project%err%get_message()
    else
        call app%initialize()
        if (.not. app%err%ok) error stop app%err%get_message()
        call app%new_project()
        if (.not. app%err%ok) error stop app%err%get_message()
        project => app%document()
        if (.not. associated(project)) error stop app%err%get_message()
    end if

    call build_beam()
    call solver%connect(start, read_displacement, release=release_buffers)
    if (.not. solver%err%ok) error stop solver%err%get_message()
    if (platform == "offscreen") then
        ! A doubled height gives eight times the bending stiffness. The rebuilt
        ! mesh has the same number of nodes, but needs a fresh result.
        original = project%revision(grid)
        call check_tip(-0.8_rk)
        call project%set_expression(height, "20 mm")
        if (.not. project%err%ok) error stop project%err%get_message()
        call project%update_meshes()
        if (.not. project%err%ok) error stop project%err%get_message()
        if (project%revision(grid) == original) error stop "Expected a new mesh revision"
        call check_tip(-0.1_rk)
        call solver%disconnect()
    else
        call show_beam()
    end if

contains

    subroutine build_beam()
        type(model) :: design
        type(selection_t) :: parts

        call project%set_units(model="mm")
        if (.not. project%err%ok) error stop project%err%get_message()
        call design%set_parameter("Span", "200 mm")
        call design%set_parameter("Width", "20 mm")
        call design%set_parameter("Height", "10 mm")
        call design%box("Beam", "Span", "Width", "Height")
        if (.not. design%err%ok) error stop design%err%get_message()
        height = design%id("Height")
        call project%add(design, ["Beam"], parts)
        if (.not. project%err%ok) error stop project%err%get_message()
        call project%generate_mesh(parts%at(1), [40, 4, 2], grid)
        if (.not. project%err%ok) error stop project%err%get_message()
    end subroutine build_beam

    subroutine show_beam()
        type(analysis_data) :: data

        ! Start with the unloaded beam. Each worker sample updates this view.
        call project%analysis(grid, data)
        if (.not. project%err%ok) error stop project%err%get_message()
        block
            real(rk) :: unloaded(data%entity_count("node"),3)
            unloaded = 0.0_rk
            call project%add_field(grid, field, "node", unloaded, "mm")
        end block
        if (.not. project%err%ok) error stop project%err%get_message()
        nullify(project)
        call app%refresh()
        if (.not. app%err%ok) error stop app%err%get_message()
        call app%view%set_layers(geometry=.false., meshes=.true., render=.false.)
        if (.not. app%view%err%ok) error stop app%view%err%get_message()
        call app%view%set_camera(eye=[0.35_rk,-1.0_rk,0.5_rk], target=[0,0,0]*1.0_rk, up=[0,0,1]*1.0_rk)
        if (.not. app%view%err%ok) error stop app%view%err%get_message()
        ! Recompute the color range when an edited beam changes the peak displacement.
        call app%view%set_field_view(grid, field, 3, "viridis", deformation=field, scale=20.0_rk)
        if (.not. app%view%err%ok) error stop app%view%err%get_message()
        call app%view%fit()
        if (.not. app%view%err%ok) error stop app%view%err%get_message()
        call app%connect_simulation(grid, solver, prepare, policy="manual", capacity=intervals+1)
        if (.not. app%err%ok) error stop app%err%get_message()
        call app%simulation("run")
        if (.not. app%err%ok) error stop app%err%get_message()
        call app%run()
        if (.not. app%err%ok) error stop app%err%get_message()
    end subroutine show_beam

    subroutine check_tip(expected)
        real(rk), intent(in) :: expected
        type(analysis_data) :: data
        real(rk) :: time, progress, lower, upper
        logical :: available, finished
        integer :: step

        call project%analysis(grid, data)
        if (.not. project%err%ok) error stop project%err%get_message()
        call prepare(project, grid, data)
        if (.not. data%err%ok) error stop data%err%get_message()
        call solver%update(data)
        if (.not. solver%err%ok) error stop solver%err%get_message()
        step = 0
        do
            call solver%poll(data, time, available, finished, progress)
            if (.not. solver%err%ok) error stop solver%err%get_message()
            if (.not. available) error stop "Missing beam displacement"
            step = step + 1
            call data%range(1, 3, lower, upper)
            if (.not. data%err%ok) error stop data%err%get_message()
            if (abs(lower-expected*time) > 1e-10_rk .or. abs(upper) > 1e-10_rk) error stop "Incorrect displacement"
            if (finished) exit
        end do
        if (step /= intervals+1 .or. progress /= 1.0_rk) error stop "Incomplete loading history"
        print "(i0,a,f6.3,a)", step, " samples, final tip displacement ", lower, " mm"
    end subroutine check_tip
end program example_simulation
