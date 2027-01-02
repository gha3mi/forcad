!> Play a prescribed vibration on two rational panels with a shared crown.
program example_barrel_vault
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, surface, connection_t => connection, analysis_data
    use forcad_studio, only: application, document_t => document, target_t => target, selection_t => selection
    implicit none(type, external)

    character(*), parameter :: output = "build/barrel-vault"
    real(rk), parameter :: eye(3) = [0.7_rk, -1.0_rk, 0.6_rk]
    real(rk), parameter :: z_axis(3) = [0, 0, 1]
    real(rk), parameter :: peak = 25.0_rk, pi = acos(-1.0_rk)
    real(rk), parameter :: radius = 2400, length = 6000, half_angle = pi/6
    integer, parameter :: intervals = 32
    real(rk), parameter :: period = 2
    real(rk), parameter :: spring = cos(2*half_angle), rise = radius*(1-spring)

    type(application) :: studio
    type(document_t), pointer :: project
    type(target_t) :: grid
    type(selection_t) :: focus
    character(64) :: platform
    logical :: exists
    real(rk) :: low, high
    type(target_t) :: vault
    type(surface) :: panel
    type(target_t) :: item
    type(selection_t) :: members
    type(connection_t) :: seam(1)
    type(analysis_data) :: data
    integer(int64) :: revision
    real(rk) :: xyz(9,3), weights(9), angle, elevation(9,2), time
    real(rk), allocatable :: deflection(:,:)
    integer :: i, j, p, k, row, eaves(6)

    inquire (file=output // ".fcad", exist=exists)
    if (exists) error stop "Move the existing " // output // ".fcad before regenerating it."

    call studio%initialize()
    if (.not. studio%err%ok) error stop studio%err%get_message()
    call studio%new_project()
    if (.not. studio%err%ok) error stop studio%err%get_message()
    project => studio%document()
    if (.not. associated(project)) error stop studio%err%get_message()
    call project%set_units(model="mm")
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Each half is a rational quadratic arc extruded along Y.
    do p = 1, 2
        do j = 0, 2
            do i = 0, 2
                k = 1 + i + 3*j
                angle = (2*p-4+i)*half_angle
                weights(k) = merge(cos(half_angle), 1.0_rk, i == 1)
                xyz(k,:) = [radius*sin(angle)/weights(k), (j-1)*length/2, &
                            radius*(cos(angle)/weights(k)-spring)]
            end do
        end do
        elevation(:,p) = xyz(:,3)
        call panel%define(counts=[3,3], points=xyz, weights=weights)
        if (.not. panel%err%ok) error stop panel%err%get_message()
        call project%add(panel, item, merge("West panel", "East panel", p == 1))
        if (.not. project%err%ok) error stop project%err%get_message()
        call members%add(item)
    end do
    call seam(1)%define(1, 2, 2, 1, continuity=0)
    call project%join(members, vault, "Barrel vault", seam)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%generate_mesh(vault, [16,32], grid, conforming=.true.)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%analysis(vault, data, revision)
    if (.not. project%err%ok) error stop project%err%get_message()
    if (data%entity_count("coefficient") /= 15) error stop "The panels must share three coefficients"

    ! Uz = -peak * (Z/rise) * 4v(1-v). The middle quadratic basis is 2v(1-v).
    ! Store twice the peak there to recover the specified displacement at midspan.
    allocate(deflection(data%entity_count("coefficient"),3), source=0.0_rk)
    do j = 0, 2
        if (data%global_id("coefficient", 1, 3+3*j) /= data%global_id("coefficient", 2, 1+3*j)) then
            error stop "Inconsistent crown numbering"
        end if
        eaves(j+1) = data%global_id("coefficient", 1, 1+3*j)
        eaves(j+4) = data%global_id("coefficient", 2, 3+3*j)
    end do
    do p = 1, 2
        do k = 4, 6
            row = data%global_id("coefficient", p, k)
            deflection(row,3) = -2*peak*elevation(k,p)/rise
        end do
    end do
    call project%add_set(vault, "Eaves", "coefficient", eaves, revision=revision)
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Prescribe one period of motion, keeping the eaves and end edges fixed.
    call data%add_field("Deflection", "coefficient", deflection, "mm")
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%append_step(0.0_rk)
    if (.not. data%err%ok) error stop data%err%get_message()
    do i = 1, intervals
        time = period*i/intervals
        call data%update_field("Deflection", cos(2*pi*time/period)*deflection)
        if (.not. data%err%ok) error stop data%err%get_message()
        call data%append_step(time)
        if (.not. data%err%ok) error stop data%err%get_message()
    end do
    call project%set_series(vault, data, revision)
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
        call view%set_field_view(vault, "Deflection", 3, "viridis", deformation="Deflection", scale=12.0_rk, mesh=grid)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%field_view(lower=low, upper=high)
        if (.not. view%err%ok) error stop view%err%get_message()
        if (abs(low + peak) > 1e-8_rk) error stop "Incorrect crown interpolation"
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
    nullify(project)
    print "(a,2f12.5)", "Saved " // output // ".fcad and " // output // ".png. Display range ", low, high

    call get_environment_variable("QT_QPA_PLATFORM", platform)
    if (platform == "offscreen") then
        call studio%close()
    else
        call studio%view%set_time(0.0_rk, global_range=.true.)
        if (.not. studio%view%err%ok) error stop studio%view%err%get_message()
        call studio%view%play(loop=.true., interpolate=.true.)
        if (.not. studio%view%err%ok) error stop studio%view%err%get_message()
        call studio%run()
    end if
    if (.not. studio%err%ok) error stop studio%err%get_message()
end program example_barrel_vault
