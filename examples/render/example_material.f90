!> Compare matte, metallic and translucent finishes on three identical spheres.
program example_material
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use forcad_core, only: rk, curve, surface, mesh, frame_t => frame, plane_yz, world_frame, diagnostic
    use forcad_render, only: camera_t => camera, image, material, renderer, render_settings, scene
    implicit none(type, external)

    integer, parameter :: counts(2) = [81, 161], width = 480, height = 180
    integer(int64), parameter :: budget = 64_int64 * 1024**2
    real(rk), parameter :: turn = 2 * acos(-1.0_rk), axis(3) = [0, 1, 0], origin(3) = 0.0_rk
    type(frame_t) :: meridian, backdrop
    type(surface) :: stripe
    type(curve) :: profile
    type(surface) :: sphere
    type(mesh) :: parts(4)
    type(material) :: finishes(4)
    type(scene), target :: model
    type(camera_t) :: lens
    type(renderer) :: engine
    type(image) :: output
    type(diagnostic) :: issue
    integer :: i
    logical :: ok

    ! Revolve the same semicircle at three positions along X.
    meridian = world_frame%on_plane(plane_yz)
    do i = 1, 3
        meridian%origin(1) = 2.2_rk * (i - 2)
        call profile%half_circle(origin, radius=0.9_rk, frame=meridian)
        if (.not. profile%err%ok) error stop profile%err%get_message()
        call sphere%revolve(profile, pivot=meridian%origin, axis=axis, angle=turn)
        if (.not. sphere%err%ok) error stop sphere%err%get_message()
        call parts(i)%generate(sphere, counts, ok, issue)
        if (.not. ok) error stop issue%get_message()
    end do

    ! A stripe behind the spheres makes the effect of opacity visible.
    backdrop%origin = [-3.3_rk, -0.12_rk, -1.0_rk]
    call stripe%rectangle([6.6_rk, 0.24_rk], [2, 2], frame=backdrop)
    if (.not. stripe%err%ok) error stop stripe%err%get_message()
    call parts(4)%generate(stripe, [2, 2], ok, issue)
    if (.not. ok) error stop issue%get_message()

    finishes(1) = material(rgb=[233, 139, 66], roughness=0.9_dp)
    finishes(2) = material(rgb=[233, 139, 66], metallic=1.0_dp, roughness=0.35_dp)
    finishes(3) = material(rgb=[233, 139, 66], opacity=0.35_dp, roughness=0.2_dp)
    finishes(4) = material(rgb=[50, 180, 207])
    call model%build(parts, finishes, ok, issue)
    if (.not. ok) error stop issue%get_message()

    lens%scale = 70.0_dp
    lens%screen = 0.5_dp * [width, height]
    call engine%render(model, lens, output, render_settings(samples=4, bounces=0), width, height, &
        budget, threads=1, ok=ok, diagnostic=issue)
    if (.not. ok) error stop issue%get_message()
    call output%save("build/material.png", ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(a)", "Saved matte, metallic and translucent surfaces in build/material.png"
end program example_material
