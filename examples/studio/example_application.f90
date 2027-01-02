!> Fit the bundled robot with both geometry and mesh visible in a native viewport.
program example_application
    use forcad_studio, only: application
    implicit none(type, external)

    character(*), parameter :: path = "examples/studio/robot.fcad"
    character(*), parameter :: image = "build/application.png"
    type(application) :: studio
    character(64) :: platform

    call studio%initialize()
    if (.not. studio%err%ok) error stop studio%err%get_message()
    call studio%open(path)
    if (.not. studio%err%ok) error stop studio%err%get_message()

    associate (view => studio%view)
        call view%set_layers(geometry=.true., meshes=.true., render=.false.)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%fit()
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%capture(image, max_dimension=960)
        if (.not. view%err%ok) error stop view%err%get_message()
    end associate
    print "(a)", "Captured " // image

    ! Offscreen Qt has no window to close. On a desktop, explore the same view.
    call get_environment_variable("QT_QPA_PLATFORM", platform)
    if (platform == "offscreen") then
        call studio%close()
    else
        call studio%run()
    end if
    if (.not. studio%err%ok) error stop studio%err%get_message()
end program example_application
