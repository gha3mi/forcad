!> Sweep one plate dimension and compute its effect on volume at the original design.
program example_parametric_design
    use forcad_core, only: rk, model
    implicit none(type, external)

    type(model) :: design
    real(rk), parameter :: widths(*) = [10.0_rk, 20.0_rk, 30.0_rk]
    real(rk), allocatable :: volumes(:)
    real(rk) :: slope, width, thickness
    integer, allocatable :: inputs(:)
    integer :: i

    call design%set_parameter("Width", "20 mm")
    if (.not. design%err%ok) error stop design%err%get_message()
    call design%set_parameter("Thickness", "5 mm")
    if (.not. design%err%ok) error stop design%err%get_message()
    call design%rectangle("Profile", "Width", "2 * Width")
    if (.not. design%err%ok) error stop design%err%get_message()
    call design%extrude("Plate", "Profile", "Thickness")
    if (.not. design%err%ok) error stop design%err%get_message()

    call design%dependencies("Profile", inputs=inputs)
    if (.not. design%err%ok) error stop design%err%get_message()
    if (.not. any(inputs == design%id("Width"))) error stop "Missing width dependency"

    ! A volume target returns cubic model units. The sweep leaves the original dimensions unchanged.
    call design%design_sweep("Width", widths, "Plate", volumes)
    if (.not. design%err%ok) error stop design%err%get_message()
    do i = 1, size(widths)
        print "(a,f5.1,a,f8.1,a)", "Width ", widths(i), " mm gives ", volumes(i), " mm^3"
    end do

    ! Read the nominal dimensions in model units. V = 2 t W^2 so dV/dW = 4 t W.
    call design%parameter("Width", width)
    if (.not. design%err%ok) error stop design%err%get_message()
    call design%parameter("Thickness", thickness)
    if (.not. design%err%ok) error stop design%err%get_message()
    if (any(abs(volumes / (2 * thickness * widths**2) - 1) > 1.0e-10_rk)) error stop "Plate volume mismatch"
    call design%sensitivity("Width", "Plate", slope)
    if (.not. design%err%ok) error stop design%err%get_message()
    print "(a,f5.1,a,f8.3,a)", "Volume sensitivity at ", width, " mm = ", slope, " mm^2"
    if (abs(slope / (4 * thickness * width) - 1) > 1.0e-8_rk) error stop "Unexpected volume sensitivity"
end program example_parametric_design
