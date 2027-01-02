!> Pick and render one warped bilinear quad directly from a Core surface.
program example_render
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use forcad_core, only: rk, surface, mesh, diagnostic
    use forcad_render, only: camera_t => camera, image, material, ray_hit, render_settings, renderer, scene
    implicit none(type, external)

    integer, parameter :: width = 320, height = 240
    integer(int64), parameter :: budget = 64_int64 * 1024**2
    type(surface) :: patch
    type(mesh) :: grid
    type(scene), target :: model
    type(camera_t) :: lens
    type(ray_hit) :: hit
    type(renderer) :: engine
    type(image) :: output
    type(diagnostic) :: issue
    real(rk) :: points(4, 3)
    logical :: ok

    ! U varies fastest. The four corners have different heights.
    points(:, 1) = [-1, 1, -1, 1]
    points(:, 2) = [-0.75_rk, -0.75_rk, 0.75_rk, 0.75_rk]
    points(:, 3) = [0.0_rk, -0.6_rk, -0.2_rk, 0.4_rk]
    call patch%define(counts=[2, 2], points=points)
    if (.not. patch%err%ok) error stop patch%err%get_message()
    call grid%generate(patch, [2, 2], ok, issue)
    if (.not. ok) error stop issue%get_message()
    call model%build(grid, material(rgb=[65, 170, 210]), ok, issue)
    if (.not. ok) error stop issue%get_message()

    ! The vertical ray meets the quad at its parametric center.
    call model%pick([0.0_dp, 0.0_dp, 2.0_dp], [0.0_dp, 0.0_dp, -1.0_dp], 4.0_dp, 1.0e-10_dp, hit)
    if (hit%cell /= 1 .or. maxval(abs(hit%uv - 0.5_dp)) > 1e-10_dp) error stop "Unexpected cell or UV"
    print "(a,i0,a,2f7.3)", "Hit cell ", hit%cell, " at UV ", hit%uv

    call lens%look_at([1.5_dp, -2.0_dp, 3.0_dp], [0.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 1.0_dp], ok, issue)
    if (.not. ok) error stop issue%get_message()
    call lens%fit(real(minval(points, dim=1), dp), real(maxval(points, dim=1), dp), &
                  [12, 12, width-12, height-12] * 1.0_dp, ok)
    if (.not. ok) error stop "Could not fit the quad"
    call engine%render(model, lens, output, render_settings(samples=4, bounces=0, seed=192), &
                       width, height, budget, threads=1, ok=ok, diagnostic=issue)
    if (.not. ok) error stop issue%get_message()

    call output%save("build/quad.hdr", ok, issue)
    if (.not. ok) error stop issue%get_message()
    call output%save("build/quad.png", ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(a)", "Saved build/quad.hdr and build/quad.png"
end program example_render
