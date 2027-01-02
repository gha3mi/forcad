!> Compare normalized UV and world-space mapping on two equal rectangular panels.
program example_texture
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use forcad_core, only: rk, surface, mesh, frame_t => frame, diagnostic
    use forcad_render, only: camera_t => camera, image, material, renderer, render_settings, scene, surface_sample, &
        texture, texture_mapping, projection_planar
    implicit none(type, external)

    integer, parameter :: counts(2) = [2, 2], width = 600, height = 240
    integer(int64), parameter :: budget = 64_int64 * 1024**2
    real(rk), parameter :: panel_size(2) = [1.5_rk, 1.0_rk], gap = 0.1_rk  ! Metres
    real(dp), parameter :: tile = 0.25_dp, angle = acos(-1.0_dp)/6
    type(frame_t) :: placement
    type(surface) :: panel
    type(mesh) :: parts(2)
    type(material) :: finishes(2)
    type(texture) :: tiles(1)
    type(surface_sample) :: samples(2)
    type(scene), target :: model
    type(camera_t) :: lens
    type(renderer) :: engine
    type(image) :: output
    type(diagnostic) :: issue
    integer :: i, status
    logical :: ok

    ! Generate a repeatable two-color tile in packed 0xRRGGBB format.
    allocate(tiles(1)%pixels(16, 16), source=int(z"179895"))
    tiles(1)%pixels(:8, :8) = int(z"FFF1CF")
    tiles(1)%pixels(9:, 9:) = int(z"FFF1CF")
    call tiles(1)%prepare(status, issue)
    if (status /= 0) error stop issue%get_message()

    ! Left panel has four repeats on each axis. Right panel keeps a constant
    ! tile length in metres and rotates the pattern by 30 degrees.
    call samples(1)%binding%bind(1, texture_mapping(scale=[0.25_dp, 0.25_dp]), counts)
    call samples(2)%binding%bind(1, texture_mapping(projection=projection_planar, scale=[tile, tile], angle=angle), counts)
    do i = 1, size(parts)
        if (samples(i)%binding%image /= 1) error stop "Invalid panel mapping"
        placement%origin(1) = (i - 1) * (panel_size(1) + gap)
        call panel%rectangle(panel_size, counts, frame=placement)
        if (.not. panel%err%ok) error stop panel%err%get_message()
        call parts(i)%generate(panel, counts, ok, issue)
        if (.not. ok) error stop issue%get_message()
        finishes(i) = material(binding=i, width=counts(1), roughness=0.8_dp)
    end do

    ! Both bindings refer to the same image, supplied once at render time.
    call model%build(parts, finishes, ok, issue, bindings=samples%binding)
    if (.not. ok) error stop issue%get_message()
    call lens%fit([0.0_dp, 0.0_dp, 0.0_dp], real([2*panel_size(1)+gap, panel_size(2), 0.0_rk], dp), &
                  [16, 16, width-16, height-16] * 1.0_dp, ok)
    if (.not. ok) error stop "Could not fit the panels"
    call engine%render(model, lens, output, render_settings(samples=4, bounces=0), width, height, &
                       budget, threads=1, ok=ok, diagnostic=issue, images=tiles)
    if (.not. ok) error stop issue%get_message()
    call output%save("build/texture.png", ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(a)", "Saved UV and planar mappings in build/texture.png"
end program example_texture
