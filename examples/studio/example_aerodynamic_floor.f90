!> Use a read-only callback on the Formula car's existing conforming mesh.
module example_aerodynamic_floor_callbacks
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, analysis_data
    implicit none(type, external)
    private
    public :: sample_floor, read_pressure, interval_ms, cp, suction
    real(rk), parameter :: pi = acos(-1.0_rk)
    ! Retain only normalized coordinates and a nodal result buffer, never a mesh reference.
    integer, parameter :: interval_ms = 50
    real(rk), parameter :: period = 4
    integer :: frame = 0
    character(*), parameter, public :: pressure_name = "Pressure coefficient"
    integer(int64), protected, public :: source_revision
    real(rk), allocatable :: cp(:), streamwise(:), profile(:)
    integer, allocatable :: suction(:)

contains

    subroutine sample_floor(points, cells, node_offset, cell_offset, revision)
        real(rk), intent(in) :: points(:,:)
        integer, intent(in) :: cells(:,:), node_offset, cell_offset
        integer(int64), intent(in) :: revision
        real(rk) :: inlet, length, half_width
        logical, allocatable :: selected(:)
        integer :: i

        if (node_offset /= 0 .or. cell_offset /= 0) error stop "Expected a conforming mesh"
        if (size(cells,2) /= 8) error stop "Expected a hex mesh"
        inlet = minval(points(:,1))
        length = maxval(points(:,1)) - inlet
        half_width = maxval(abs(points(:,2)))
        if (min(length, half_width) <= 0) error stop "Degenerate underfloor"
        source_revision = revision

        ! Prescribe two moving suction peaks to demonstrate a live producer.
        allocate(cp(size(points,1)), selected(size(cells,1)))
        streamwise = (points(:,1)-inlet)/length
        profile = exp(-((abs(points(:,2))/half_width-0.53_rk)/0.29_rk)**2)
        call pressure_at(0.0_rk)
        ! The named set identifies the strong-suction cells at t = 0 only.
        do i = 1, size(cells,1)
            selected(i) = sum(cp(cells(i,:)))/8 < -1
        end do
        if (all(selected) .or. .not. any(selected)) error stop "Expected a localized suction region"
        suction = pack([(i, i=1,size(cells,1))], selected)
        print "(i0,a,i0,a)", size(suction), " of ", size(cells,1), " cells have mean Cp below -1."
    end subroutine sample_floor

    subroutine pressure_at(time)
        real(rk), intent(in) :: time
        real(rk) :: center
        center = 0.60_rk + 0.18_rk*sin(2*pi*time/period)
        cp(:) = 0.15_rk - (0.25_rk + 1.6_rk*exp(-((streamwise-center)/0.19_rk)**2))*profile
    end subroutine pressure_at

    ! Supply one frame per poll without waiting on the UI thread.
    subroutine read_pressure(fields, time, available, finished)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time
        logical, intent(out) :: available, finished

        time = frame*(0.001_rk*interval_ms)
        call pressure_at(time)
        call fields%update_field(pressure_name, cp)
        available = .true.
        finished = time >= 4*period
        frame = frame + 1
    end subroutine read_pressure
end module example_aerodynamic_floor_callbacks

!> Stream a prescribed pressure coefficient on the existing Formula floor mesh.
program example_aerodynamic_floor
    use forcad_core, only: rk, analysis_data
    use example_aerodynamic_floor_callbacks, only: sample_floor, read_pressure, interval_ms, cp, suction, &
        source_revision, pressure_name
    use forcad_studio, only: application, document_t => document, target_t => target, selection_t => selection
    implicit none(type, external)

    character(*), parameter :: output = "build/aerodynamic-floor"
    real(rk), parameter :: eye(3) = [0.3_rk, -1.0_rk, 1.8_rk]
    real(rk), parameter :: z_axis(3) = [0, 0, 1]

    type(application) :: studio
    type(document_t), pointer :: project
    type(target_t) :: grid
    type(selection_t) :: focus
    character(64) :: platform
    logical :: exists
    real(rk) :: low, high
    type(target_t) :: candidate, assembly, member
    character(:), allocatable :: label
    integer :: i, j

    inquire (file=output // ".fcad", exist=exists)
    if (exists) error stop "Move the existing " // output // ".fcad before regenerating it."

    call studio%initialize()
    if (.not. studio%err%ok) error stop studio%err%get_message()
    call studio%open("examples/studio/formula.fcad")
    if (.not. studio%err%ok) error stop studio%err%get_message()
    project => studio%document()
    if (.not. associated(project)) error stop studio%err%get_message()

    ! Identify the assembly by a named part, independent of the mesh order.
    do i = 1, project%mesh_count()
        call candidate%mesh(i)
        assembly = project%mesh_source(candidate)
        if (.not. assembly%is_multipatch()) cycle
        do j = 1, project%member_count(assembly)
            call project%member(assembly, j, member)
            if (.not. project%err%ok) error stop project%err%get_message()
            call project%inspect(member, name=label)
            if (.not. project%err%ok) error stop project%err%get_message()
            if (label /= "Central keel") cycle
            if (grid%is_mesh()) error stop "More than one floor mesh"
            grid = candidate
        end do
    end do
    if (.not. grid%is_mesh()) error stop "Missing floor mesh in the Formula project"

    ! Isolate the floor in the view. Save only to a new file under build/.
    do i = 1, project%mesh_count()
        call candidate%mesh(i)
        call project%set_visibility(candidate, i == grid%id)
        if (.not. project%err%ok) error stop project%err%get_message()
    end do
    call project%visit_mesh(grid, sample_floor)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%add_set(grid, "Strong suction", "cell", suction, revision=source_revision)
    if (.not. project%err%ok) error stop project%err%get_message()
    deallocate(suction)
    call project%add_field(grid, pressure_name, "node", cp, "1", source_revision)
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Fit the result mesh and keep the field legend clear of the model.
    call studio%refresh()
    if (.not. studio%err%ok) error stop studio%err%get_message()
    associate (view => studio%view)
        call view%set_layers(geometry=.false., meshes=.true., render=.false.)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%set_guides(grid=.false., edges=.false.)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%set_camera(eye=eye, target=0*z_axis, up=z_axis)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%set_field_view(grid, pressure_name, 1, "viridis")
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%field_view(lower=low, upper=high)
        if (.not. view%err%ok) error stop view%err%get_message()
        if (high <= low) error stop "Expected a varying field"
        call focus%add(grid)
        call view%fit(selection=focus)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%zoom(-1.5_rk)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%capture(output // ".png", max_dimension=1200)
        if (.not. view%err%ok) error stop view%err%get_message()
    end associate

    call project%save(output // ".fcad")
    if (.not. project%err%ok) error stop project%err%get_message()
    print "(a,2f12.5)", "Saved " // output // ".fcad and " // output // ".png. Display range ", low, high

    call get_environment_variable("QT_QPA_PLATFORM", platform)
    if (platform == "offscreen") then
        ! Without the event loop, request two frames directly from the producer.
        block
            type(analysis_data) :: data
            real(rk) :: t
            logical :: available, finished

            call project%analysis(grid, data)
            if (.not. project%err%ok) error stop project%err%get_message()
            do i = 1, 2
                call read_pressure(data, t, available, finished)
                if (.not. data%err%ok) error stop data%err%get_message()
                if (.not. available .or. finished) error stop "Expected a new pressure sample"
            end do
            if (t <= 0) error stop "The producer did not advance"
        end block
        nullify(project)
        call studio%close()
    else
        nullify(project)
        call studio%connect_results(grid, read_pressure, source_revision, capacity=120, interval=interval_ms)
        if (.not. studio%err%ok) error stop studio%err%get_message()
        call studio%run()
    end if
    if (.not. studio%err%ok) error stop studio%err%get_message()
end program example_aerodynamic_floor
