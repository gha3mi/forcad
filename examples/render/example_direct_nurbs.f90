!> Render a rational barrel roof and check two vertical rays against its circular section.
program example_direct_nurbs
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use forcad_core, only: rk, curve, surface, world_frame, plane_xz, surface_workspace, diagnostic
    use forcad_render, only: camera_t => camera, image, material, ray_hit, render_settings, renderer, scene
    implicit none(type, external)

    real(rk), parameter :: radius = 1.0_rk, length = 2.8_rk  ! Metres
    integer, parameter :: width = 360, height = 240
    integer(int64), parameter :: budget = 64_int64 * 1024**2
    type(curve) :: arch
    type(surface) :: roof
    type(scene), target :: model
    type(surface_workspace) :: work
    type(ray_hit) :: hit
    type(camera_t) :: lens
    type(renderer) :: engine
    type(image) :: output
    type(diagnostic) :: issue
    real(dp), parameter :: offsets(2) = [sqrt(0.5_dp), 0.99_dp]
    real(dp) :: x, z
    integer :: i
    logical :: ok

    ! The local Z axis of the XZ working plane points along world -Y.
    call arch%half_circle([0.0_rk, 0.0_rk, -length/2], radius, frame=world_frame%on_plane(plane_xz))
    if (.not. arch%err%ok) error stop arch%err%get_message()
    call roof%extrude(arch, [0.0_rk, -length, 0.0_rk])
    if (.not. roof%err%ok) error stop roof%err%get_message()

    ! Pass the surface itself. Each span retains the original CAD parameters.
    call model%build(roof, material(rgb=[52, 158, 177], roughness=0.36_dp), ok, issue)
    if (.not. ok) error stop issue%get_message()

    ! Reuse one workspace for sequential picks, including one near the silhouette.
    call model%reserve(work, ok)
    if (.not. ok) error stop "Could not reserve pick workspace"
    do i = 1, size(offsets)
        x = radius * offsets(i)
        z = sqrt(radius**2 - x**2)
        call model%pick([x, 0.0_dp, 2.0_dp*radius], [0.0_dp, 0.0_dp, -1.0_dp], 3.0_dp*radius, 0.0_dp, hit, work)
        if (.not. hit%direct .or. hit%unresolved) error stop "Expected a direct surface hit"
        if (abs(hit%point(3) - z) > 1e-8_dp * radius) error stop "Hit outside the circular section"
        print "(a,2f9.5,a,f9.5,a)", "Roof UV ", hit%uv, " at height ", hit%point(3), " m"
    end do

    call lens%look_at([3.0_dp, -4.0_dp, 2.4_dp], [0.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 1.0_dp], ok, issue)
    if (.not. ok) error stop issue%get_message()
    call lens%fit(real([-radius, -length/2, 0.0_rk], dp), real([radius, length/2, radius], dp), &
                  [16, 16, width-16, height-16] * 1.0_dp, ok)
    if (.not. ok) error stop "Could not fit the roof"
    call engine%render(model, lens, output, render_settings(samples=2, bounces=0), width, height, &
                       budget, threads=1, ok=ok, diagnostic=issue)
    if (.not. ok) error stop issue%get_message()
    call output%save("build/direct-nurbs.png", ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(a,i0,a)", "Saved build/direct-nurbs.png from ", model%direct_count(), " NURBS spans."
end program example_direct_nurbs
