!> Visualize quasi-steady conduction through five perfectly bonded layers.
program example_thermal_stack
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, volume, analysis_data
    use forcad_studio, only: application, document_t => document, target_t => target, selection_t => selection
    implicit none(type, external)

    character(*), parameter :: output = "build/thermal-stack"
    real(rk), parameter :: eye(3) = [0.42_rk, -1.0_rk, 0.38_rk]
    real(rk), parameter :: z_axis(3) = [0, 0, 1]
    real(rk), parameter :: thickness(*) = [3, 2, 10, 2, 3]*1.0_rk  ! mm
    real(rk), parameter :: conductivity(*) = [15, 1, 5, 1, 15]*1.0_rk  ! W/(m K)
    integer, parameter :: layers = size(thickness), controls = 4*(layers+1)
    real(rk), parameter :: hot = 364, cold = 300
    real(rk), parameter :: seconds(*) = [0.0_rk, 0.5_rk, 2.0_rk, 3.0_rk, 5.0_rk, 6.0_rk]
    real(rk), parameter :: loads(*) = [1.0_rk, 0.75_rk, 0.2_rk, 0.2_rk, 0.85_rk, 1.0_rk]

    type(application) :: studio
    type(document_t), pointer :: project
    type(target_t) :: grid
    type(selection_t) :: focus
    character(64) :: platform
    logical :: exists
    real(rk) :: low, high
    type(target_t) :: stack
    type(volume) :: block
    type(analysis_data) :: data
    integer(int64) :: revision
    real(rk) :: xyz(controls,3), temperature(controls), gradient(layers), flux, center(1)
    integer :: i, first
    logical :: ok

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

    ! Constant flux in W/m^2. The signed temperature gradient is in K/mm.
    flux = (hot-cold)/sum(0.001_rk*thickness/conductivity)
    gradient = -0.001_rk*flux/conductivity
    xyz(1:4,1) = [0,60,0,60]
    xyz(1:4,2) = [0,0,40,40]
    xyz(1:4,3) = 0
    temperature(1:4) = hot
    do i = 1, layers
        first = 4*i + 1
        xyz(first:first+3,1:2) = xyz(1:4,1:2)
        xyz(first:first+3,3) = xyz(first-1,3) + thickness(i)
        temperature(first:first+3) = temperature(first-1) + gradient(i)*thickness(i)
    end do
    if (abs(temperature(controls)-cold) > 1e-8_rk) error stop "Incorrect cold face temperature"

    ! One linear W span per material. Each interface has one temperature.
    call block%define(degree=[1,1,1], counts=[2,2,layers+1], points=xyz)
    if (.not. block%err%ok) error stop block%err%get_message()
    call project%add(block, stack, "Thermal stack")
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%generate_mesh(stack, [18,12,3*layers], grid)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%analysis(stack, data, revision)
    if (.not. project%err%ok) error stop project%err%get_message()
    if (data%entity_count("element") /= layers) error stop "Expected one spline element per layer"
    call project%add_set(stack, "Insulators", "element", [2,4], revision=revision)
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Vary the hot-side load at irregular times and keep the cold side fixed.
    ! These are steady solutions at each load, without thermal inertia.
    call data%add_field("Temperature", "coefficient", temperature, "K")
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%add_field("Z gradient", "element", gradient, "K/mm")
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%append_step(seconds(1))
    if (.not. data%err%ok) error stop data%err%get_message()
    do i = 2, size(seconds)
        call data%update_field("Temperature", cold + loads(i)*(temperature-cold))
        if (.not. data%err%ok) error stop data%err%get_message()
        call data%update_field("Z gradient", loads(i)*gradient)
        if (.not. data%err%ok) error stop data%err%get_message()
        call data%append_step(seconds(i))
        if (.not. data%err%ok) error stop data%err%get_message()
    end do

    ! Evaluate the last, full-load state on the original spline.
    call block%evaluate_field(data, data%field_id("Temperature"), [0.5_rk,0.5_rk,0.5_rk], center, ok)
    if (.not. ok .or. abs(center(1)-(hot+cold)/2) > 1e-8_rk) error stop "Incorrect midplane temperature"
    call project%set_series(stack, data, revision)
    if (.not. project%err%ok) error stop project%err%get_message()
    print "(a,f9.2,a,f7.2,a)", "Heat flux ", flux, " W/m^2, center temperature ", center(1), " K."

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
        call view%set_field_view(stack, "Z gradient", 1, "plasma", mesh=grid)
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
end program example_thermal_stack
