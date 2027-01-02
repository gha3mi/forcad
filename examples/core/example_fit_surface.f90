!> Recover a bowed panel from a rectangular survey with a small deterministic measurement error.
program example_fit_surface
    use forcad_core, only: rk, surface, grid
    implicit none(type, external)

    type(surface) :: wall
    integer, parameter :: n(2) = [25, 5]
    real(rk), parameter :: width = 300, height = 120, rise = 18, uncertainty = 0.05_rk  ! mm
    real(rk), parameter :: bounds(2) = [0.0_rk, 1.0_rk]
    integer, parameter :: ends(2) = [-1, -1]
    real(rk) :: u(n(1)), v(n(2)), points(product(n), 3)
    real(rk) :: residual(product(n), 1)
    real(rk), allocatable :: center(:), uv(:, :)

    ! U varies fastest in each row. Use a known shape to quantify the fit independently of survey noise.
    call grid%fill_uniform(0.0_rk, 1.0_rk, u)
    call grid%fill_uniform(0.0_rk, 1.0_rk, v)
    call grid%ndgrid(u, v, uv)
    points(:, 1) = width * uv(:, 1)
    points(:, 2) = height * uv(:, 2)
    points(:, 3) = 4 * rise * uv(:, 1) * (1 - uv(:, 1)) + uncertainty * sin(37 * uv(:, 1) + 13 * uv(:, 2))

    call wall%define(degree=[2, 1], breaks_u=bounds, breaks_v=bounds, continuity_u=ends, continuity_v=ends)
    if (.not. wall%err%ok) error stop wall%err%get_message()

    call wall%fit_bspline(uv, points, n)
    if (.not. wall%err%ok) error stop wall%err%get_message()
    call wall%sample(u=u, v=v)
    if (.not. wall%err%ok) error stop wall%err%get_message()
    residual(:, 1) = norm2(wall%samples() - points, dim=2)
    print "(a,f8.5,a)", "RMS survey residual = ", norm2(residual) / sqrt(real(product(n), rk)), " mm"
    center = wall%evaluate([0.5_rk, 0.5_rk])
    if (.not. wall%err%ok) error stop wall%err%get_message()
    if (abs(center(3) - rise) > uncertainty) error stop "Check panel rise"
    call wall%export_samples("build/fit_surface.vtk", point_data=residual, field_names=["residual_mm"])
    if (.not. wall%err%ok) error stop wall%err%get_message()
end program example_fit_surface
