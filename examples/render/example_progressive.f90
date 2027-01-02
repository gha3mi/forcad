!> Render a hollow tube in bounded packets and transfer the completed image without a copy.
program example_progressive
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use forcad_core, only: rk, volume, mesh, diagnostic
    use forcad_render, only: camera_t => camera, image, material, render_settings, renderer, scene
    implicit none(type, external)

    integer, parameter :: width = 320, height = 240
    integer(int64), parameter :: budget = 64_int64 * 1024**2
    type(volume) :: tube
    type(mesh) :: grid
    type(scene), target :: model
    type(camera_t) :: lens
    type(renderer) :: job
    type(render_settings) :: settings
    type(image) :: output
    type(diagnostic) :: issue
    integer(int64) :: start, now, rate
    logical :: ok

    call tube%ring(center=[0.0_rk, 0.0_rk, -0.5_rk], radius1=0.6_rk, radius2=1.0_rk, length=1.0_rk)
    if (.not. tube%err%ok) error stop tube%err%get_message()
    call grid%generate(tube, [65, 2, 2], ok, issue)
    if (.not. ok) error stop issue%get_message()
    call model%build(grid, material(rgb=[224, 167, 93]), ok, issue)
    if (.not. ok) error stop issue%get_message()

    lens%screen = [width, height] / 2
    lens%scale = 95
    call lens%look_at([3.0_dp, -4.0_dp, 4.0_dp], [0.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 1.0_dp], ok, issue)
    if (.not. ok) error stop issue%get_message()
    settings = render_settings(samples=8, bounces=1, seed=192)

    ! Simulate a camera edit after the first packet. Cancel the previous
    ! view before accumulating samples for the new camera.
    call job%begin(model, lens, settings, width, height, budget, ok, issue)
    if (.not. ok) error stop issue%get_message()
    call job%advance(model, packet=width * height, threads=1, elapsed=0.0_dp, ok=ok, diagnostic=issue)
    if (.not. ok) error stop issue%get_message()
    call job%cancel()
    call lens%orbit_about([1.0_dp, 0.0_dp, 0.0_dp], 0.2_dp, ok)
    if (.not. ok) error stop "Could not orbit the camera"
    call job%begin(model, lens, settings, width, height, budget, ok, issue)
    if (.not. ok) error stop issue%get_message()

    ! Keep the scene unchanged between packets. A GUI could handle input at each progress update.
    call system_clock(start, rate)
    do while (.not. job%is_finished())
        call system_clock(now)
        call job%advance(model, packet=width * height, threads=1, elapsed=real(now - start, dp) / real(rate, dp), &
                         ok=ok, diagnostic=issue)
        if (.not. ok) error stop issue%get_message()
        print "(f6.1,a)", 100.0_dp * job%progress(), "% complete"
    end do

    call job%handoff(output, ok, issue)
    if (.not. ok) error stop issue%get_message()
    if (allocated(job%image%rgb)) error stop "The job still owns the transferred pixels"
    call output%save("build/progressive.hdr", ok, issue)
    if (.not. ok) error stop issue%get_message()
    call output%save("build/progressive.png", ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(a)", "Saved build/progressive.hdr and build/progressive.png"
end program example_progressive
