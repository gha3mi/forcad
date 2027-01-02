!> Light an upright torus, cast its shadow and reflect it in the floor.
program example_lighting
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use forcad_core, only: rk, frame_t => frame, mesh, surface, curve, diagnostic
    use forcad_render, only: camera_t => camera, environment_t => environment, image, light_t => light, light_disk, material, &
        renderer, render_settings, scene
    implicit none(type, external)

    integer, parameter :: width = 360, height = 280
    integer(int64), parameter :: budget = 64_int64 * 1024**2
    real(rk), parameter :: center(3) = [0, 0, 1], axis(3) = [0, 1, 0]
    real(dp), parameter :: eye(3) = [3, -6, 3], target(3) = [0.0_dp, 0.0_dp, 0.65_dp]
    type(curve) :: profile
    type(frame_t) :: floor_frame
    type(surface) :: torus, floor
    type(mesh) :: parts(2)
    type(material) :: finishes(2)
    type(scene), target :: model
    type(camera_t) :: lens
    type(light_t) :: lamp
    type(renderer) :: engine
    type(image) :: output
    type(render_settings) :: settings
    type(diagnostic) :: issue
    logical :: ok

    ! Revolve a circle about Y. The torus touches the floor at z = 0.
    call profile%circle(center + [0.73_rk, 0.0_rk, 0.0_rk], radius=0.27_rk)
    if (.not. profile%err%ok) error stop profile%err%get_message()
    call torus%revolve(profile, pivot=center, axis=axis, angle=2 * acos(-1.0_rk))
    if (.not. torus%err%ok) error stop torus%err%get_message()
    floor_frame%origin = [-100.0_rk, -100.0_rk, 0.0_rk]
    call floor%rectangle([200.0_rk, 200.0_rk], counts=[2, 2], frame=floor_frame)
    if (.not. floor%err%ok) error stop floor%err%get_message()
    call parts(1)%generate(torus, [97, 193], ok, issue)
    if (.not. ok) error stop issue%get_message()
    call parts(2)%generate(floor, [2, 2], ok, issue)
    if (.not. ok) error stop issue%get_message()
    finishes(1) = material(rgb=[224, 96, 46], roughness=0.38_dp)
    finishes(2) = material(rgb=[103, 134, 168], reflection=0.35_dp)
    call model%build(parts, finishes, ok, issue)
    if (.not. ok) error stop issue%get_message()

    lens%screen = 0.5_dp * [width, height]
    call lens%look_at(eye, target, [0.0_dp, 0.0_dp, 1.0_dp], ok, issue)
    if (.not. ok) error stop issue%get_message()
    ! A 58 mm lens on a 36 mm sensor. Eye-to-target distance is in scene units.
    call lens%perspective(norm2(eye - target), real(width, dp), sensor=36.0_dp, focal=58.0_dp, valid=ok, diagnostic=issue)
    if (.not. ok) error stop issue%get_message()

    ! Use the same sky for indirect lighting, specular highlights and the background.
    call model%set_environment(environment_t(enabled=.true., diffuse=.true., specular=.true., background=.true., &
        horizon=[0.45_dp, 0.52_dp, 0.60_dp], zenith=[0.12_dp, 0.23_dp, 0.5_dp], intensity=0.35_dp), ok, diagnostic=issue)
    if (.not. ok) error stop issue%get_message()
    ! Ignore intersections within one micrometre of the surface to avoid self-shadowing artifacts.
    lamp = light_t(kind=light_disk, position=[-2, -3, 4], direction=[2, 3, -3], width=1.0_dp, &
        intensity=240.0_dp, samples=8, shadows=.true., tolerance=1.0e-6_dp)
    call model%set_lights([lamp], lens, metres_per_unit=1.0_dp, ok=ok, diagnostic=issue)
    if (.not. ok) error stop issue%get_message()

    ! Reduce the built-in key so that the disk supplies most of the direct light.
    settings = render_settings(samples=4, bounces=0, intensity=0.15_dp)
    call engine%render(model, lens, output, settings, width, height, budget, threads=1, ok=ok, diagnostic=issue)
    if (.not. ok) error stop issue%get_message()
    call output%save("build/lighting.hdr", ok, issue)
    if (.not. ok) error stop issue%get_message()

    ! Keep the linear HDR radiance and lower the display exposure by one stop for the PNG preview.
    settings%exposure = -1.0_dp
    settings%compression = 0.5_dp
    call output%save("build/lighting.png", ok, issue, display=settings)
    if (.not. ok) error stop issue%get_message()
    print "(a,f9.4,a,f4.1)", "Peak linear channel ", maxval(output%rgb), " PNG exposure in stops ", settings%exposure
end program example_lighting
