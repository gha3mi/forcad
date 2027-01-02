!> Isolate preparation and repeated geometric queries from Render traversal.
module benchmark_core_rays
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: surface, surface_query, surface_workspace, surface_hit, ray_found, ray_miss
    use benchmark_core_timing, only: measurement
    use benchmark_geometry, only: canopy
    implicit none(type, external)
    private
    public :: rays
contains

    subroutine rays(name, scale, m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(surface) :: panel
        type(surface_query) :: prepared
        type(surface_workspace) :: work
        type(surface_hit), allocatable :: hits(:)
        real(dp), allocatable :: uv(:, :), origins(:, :)
        real(dp), parameter :: down(3) = [0, 0, -1]
        real(dp) :: expected, box(3, 2)
        integer :: i, n
        logical :: ok, any_hit

        call canopy(panel, 1.0_dp)
        if (name == "prepare-spans") call m%start()
        call prepared%prepare(panel, ok)
        if (name == "prepare-spans") call m%stop()
        if (.not. ok .or. prepared%count() /= 1) error stop "Invalid rational span"
        m%geometry_bytes = prepared%bytes()
        if (name == "prepare-spans") then
            box = prepared%bounds(1)
            call m%check(max(0.0_dp, maxval(box(:, 1) - [-sqrt(0.5_dp), -0.8_dp, sqrt(0.5_dp) - 0.5_dp]), &
                             maxval([sqrt(0.5_dp), 0.8_dp, 0.5_dp] - box(:, 2))))
            return
        end if
        call prepared%reserve(work, ok)
        if (.not. ok) error stop "Insufficient surface workspace"
        m%scratch_bytes = work%bytes()
        n = 256*scale**2
        m%work = n
        allocate (hits(n), uv(2, n), origins(3, n))
        do i = 1, n
            uv(:, i) = (mod(i*[1, 43], n) + 0.5_dp)/n
            origins(:, i) = [2*uv(1, i) - 1, 1.6_dp*uv(2, i) - 0.8_dp, 2.0_dp]
        end do
        select case (name)
        case ("evaluate-reference", "evaluate-prepared")
            call m%start()
            if (name == "evaluate-reference") then
                do i = 1, n
                    hits(i)%xyz = panel%evaluate(uv(:, i))
                    hits(i)%du = panel%evaluate(uv(:, i), [1, 0])
                    hits(i)%dv = panel%evaluate(uv(:, i), [0, 1])
                end do
            else
                do i = 1, n
                    call prepared%evaluate(1, uv(:, i), work, hits(i))
                end do
            end if
            call m%stop()
            do i = 1, n
                associate (h => hits(i))
                    call m%check(h%xyz(1)**2 + (h%xyz(3) + 0.5_dp)**2 - 1)
                    call m%check(h%xyz(1)*h%du(1) + (h%xyz(3) + 0.5_dp)*h%du(3))
                    call m%check(h%dv(2) - 1.6_dp)
                end associate
            end do
        case default
            any_hit = name == "ray-any"
            if (name == "ray-miss") origins(1, :) = 1.0_dp + uv(1, :)
            call m%start()
            do i = 1, n
                call prepared%intersect(1, origins(:, i), down, 0.0_dp, 3.0_dp, work, hits(i), any_hit=any_hit)
            end do
            call m%stop()
            do i = 1, n
                associate (h => hits(i), x => origins(1, i))
                    m%iterations = m%iterations + h%iterations
                    m%subdivisions = m%subdivisions + h%subdivisions
                    if (abs(x) > sqrt(0.5_dp)) then
                        call m%check(real(h%status - ray_miss, dp))
                    else
                        if (h%status /= ray_found) error stop "Missed a known ray crossing"
                        expected = 2.5_dp - sqrt(1 - x*x)
                        call m%check(h%distance - expected)
                    end if
                end associate
            end do
        end select
    end subroutine rays
end module benchmark_core_rays
