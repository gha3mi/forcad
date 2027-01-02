!> Repeatable external results on one native plate. Only the result samples
!! cross the worker boundary. No document or mesh references escape a visitor.
module benchmark_studio_results
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, surface, analysis_data, simulation
    use forcad_studio, only: document, application, target
    implicit none(type, external)
    private

    integer, parameter :: counts(2) = [128, 64], nodes = product(counts + 1), steps = 4
    character(*), parameter :: field = "Temperature"
    ! Prepared before the worker starts. Read-only until it disconnects.
    real(rk) :: samples(nodes, 0:steps)
    logical :: geometry_seen, mesh_seen

    type, public :: results_case
        type(target) :: patch, grid
    contains
        procedure :: build
        procedure :: connect
        procedure :: execute
        procedure :: verify
    end type results_case

contains

    subroutine build(self, project)
        class(results_case), intent(inout) :: self
        type(document), target, intent(inout) :: project
        type(surface) :: plate

        call plate%rectangle([2.0_rk, 1.0_rk], [2, 2])
        if (plate%err%has_error()) error stop plate%err%get_message()
        call project%add(plate, self%patch, "Plate")
        if (project%err%ok) call project%generate_mesh(self%patch, counts, self%grid)
    end subroutine build

    subroutine inspect_geometry(owner, revision)
        class(*), intent(in) :: owner
        integer(int64), intent(in) :: revision

        select type (owner)
        type is (surface)
            geometry_seen = revision >= 0 .and. all(owner%control_count() == [2, 2])
        end select
    end subroutine inspect_geometry

    subroutine inspect_mesh(points, cells, node_offset, cell_offset, revision)
        real(rk), intent(in) :: points(:, :)
        integer, intent(in) :: cells(:, :), node_offset, cell_offset
        integer(int64), intent(in) :: revision

        mesh_seen = revision >= 0 .and. node_offset == 0 .and. cell_offset == 0 .and. &
            size(points, 1) == nodes .and. all(shape(cells) == [product(counts), 4])
    end subroutine inspect_mesh

    subroutine prepare_samples(points, cells, node_offset, cell_offset, revision)
        real(rk), intent(in) :: points(:, :)
        integer, intent(in) :: cells(:, :), node_offset, cell_offset
        integer(int64), intent(in) :: revision
        integer :: i

        call inspect_mesh(points, cells, node_offset, cell_offset, revision)
        if (.not. mesh_seen) return
        do i = 0, steps
            samples(:, i) = 300 + 50 * points(:, 1) + i
        end do
    end subroutine prepare_samples

    subroutine connect(self, app, project)
        class(results_case), intent(in) :: self
        type(application), intent(inout) :: app
        type(document), target, intent(inout) :: project
        type(simulation) :: solver

        geometry_seen = .false.
        mesh_seen = .false.
        call project%visit_mesh(self%grid, prepare_samples)
        if (project%err%has_error()) error stop project%err%get_message()
        if (.not. mesh_seen) error stop "Unexpected plate mesh"
        mesh_seen = .false.
        call solver%connect(start, publish)
        if (solver%err%has_error()) error stop solver%err%get_message()
        call app%connect_simulation(self%grid, solver, policy="manual", capacity=steps)
    end subroutine connect

    subroutine start(data)
        type(analysis_data), intent(inout) :: data

        call data%add_field(field, "node", samples(:, 0), "K")
    end subroutine start

    subroutine publish(data, time, available, finished, progress)
        type(analysis_data), intent(inout) :: data
        real(rk), intent(out) :: time, progress
        logical, intent(out) :: available, finished
        integer :: i

        ! The first node warms by exactly 1 K per sample.
        i = nint(data%value(data%field_id(field), 1, 1) - samples(1, 0)) + 1
        if (i < 1 .or. i > steps) error stop "Unexpected sample request"
        call data%update_field(field, samples(:, i))
        time = real(i, rk)
        progress = time / steps
        available = data%err%ok
        finished = i == steps
    end subroutine publish

    subroutine execute(self, name, app, project)
        class(results_case), intent(inout) :: self
        character(*), intent(in) :: name
        type(application), intent(inout) :: app
        type(document), target, intent(inout) :: project
        type(target) :: rebuilt

        select case (name)
        case ("visit-geometry")
            call project%visit_geometry(self%patch, inspect_geometry)
        case ("visit-mesh")
            call project%visit_mesh(self%grid, inspect_mesh)
        case ("publish")
            call app%simulation("run")
        case ("accept")
            call app%simulation("accept")
        case ("display")
            call app%view%set_field_view(self%grid, field, 1, "viridis", global_range=.true.)
        case ("step")
            call app%view%set_step(2)
        case ("interpolate")
            call app%view%set_time(2.5_rk, interpolate=.true.)
        case ("invalidate")
            call app%simulation("invalidate")
        case ("remesh")
            call project%generate_mesh(self%grid, counts, rebuilt)
            if (project%err%has_error()) return
            self%grid = rebuilt
            call app%refresh()
        case default
            error stop "Unknown results operation"
        end select
    end subroutine execute

    subroutine verify(self, name, app, project)
        class(results_case), intent(in) :: self
        character(*), intent(in) :: name
        type(application), intent(inout) :: app
        type(document), target, intent(inout) :: project
        real(rk), allocatable :: probe(:)
        real(rk) :: expected

        select case (name)
        case ("visit-geometry")
            if (.not. geometry_seen) error stop "Missing plate"
        case ("visit-mesh")
            if (.not. mesh_seen) error stop "Missing mesh"
        case ("accept", "step", "interpolate")
            if (name == "accept") then
                call project%probe_field(self%grid, field, nodes, probe, step=steps)
                expected = 400 + steps
            else
                call project%probe_field(self%grid, field, nodes, probe)
                expected = merge(402.0_rk, 402.5_rk, name == "step")
            end if
            if (project%err%has_error()) error stop project%err%get_message()
            if (size(probe) /= 1) error stop "Expected a scalar temperature"
            if (.not. (abs(probe(1) - expected) <= 1.0e-10_rk)) error stop "Wrong plate temperature"
        case ("invalidate")
            if (app%simulation_status() /= "Outdated") error stop "Result still current"
        case ("remesh")
            mesh_seen = .false.
            call project%visit_mesh(self%grid, inspect_mesh)
            if (.not. mesh_seen .or. project%mesh_count() /= 1) error stop "Plate mesh was not replaced"
        case default
            ! Publication and display are checked by the next probe.
            continue
        end select
    end subroutine verify
end module benchmark_studio_results
