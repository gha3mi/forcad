!> Integrate the rim, base and material of a hollow tube and its longitudinal half.
program example_measure
    use forcad_core, only: rk, curve, surface, volume
    implicit none(type, external)

    real(rk), parameter :: center(3) = 0.0_rk, pi = acos(-1.0_rk)
    real(rk), parameter :: outer = 20.0_rk, inner = 15.0_rk, height = 30.0_rk
    real(rk), parameter :: circumference = 2 * pi * outer, section = pi * (outer**2 - inner**2)
    character(*), parameter :: extent(2) = ["full", "half"]
    type(curve) :: rim(2)
    type(surface) :: base(2)
    type(volume) :: tube(2)
    real(rk) :: length, area, material, expected(3), relative_error
    integer :: i

    ! U follows the outer rim, V runs inward and W follows the tube axis.
    call rim(1)%circle(center, outer)
    call base(1)%ring(center, outer, inner)
    call tube(1)%ring(center, outer, inner, length=height)
    call rim(2)%half_circle(center, outer)
    call base(2)%half_ring(center, outer, inner)
    call tube(2)%half_ring(center, outer, inner, length=height)

    print "(a)", "         Rim (mm)     Area (mm^2)   Volume (mm^3)   Max relative error"
    do i = 1, 2
        if (.not. rim(i)%err%ok) error stop rim(i)%err%get_message()
        if (.not. base(i)%err%ok) error stop base(i)%err%get_message()
        if (.not. tube(i)%err%ok) error stop tube(i)%err%get_message()

        ! Integrate each spline directly, using more quadrature points along its circular spans.
        call rim(i)%length(length, quadrature_order=14)
        if (.not. rim(i)%err%ok) error stop rim(i)%err%get_message()
        call base(i)%area(area, quadrature_order=[14, 2])
        if (.not. base(i)%err%ok) error stop base(i)%err%get_message()
        call tube(i)%volume(material, quadrature_order=[14, 2, 2])
        if (.not. tube(i)%err%ok) error stop tube(i)%err%get_message()
        expected = [circumference, section, section * height] / i
        relative_error = maxval(abs([length, area, material] / expected - 1))
        print "(a,3f15.5,es18.4)", extent(i), length, area, material, relative_error
        if (relative_error > 1.0e-9_rk) error stop "Tube dimensions disagree with the analytical values"
    end do
end program example_measure
