!> Solve a right-angle bracket sketch and compare its rounded and beveled corners.
program example_constrained_profile
    use forcad_core, only: rk, curve_t => curve, model, sketch_constraint
    implicit none(type, external)

    real(rk), parameter :: base = 40.0_rk, height = 25.0_rk, setback = 5.0_rk
    type(model) :: design
    type(curve_t) :: profile, rounded, beveled
    real(rk) :: seed(3, 2), rounded_length, beveled_length
    real(rk), allocatable :: vertices(:, :)
    integer :: free

    ! Fix the first point. Two directional constraints and two dimensions determine the other points.
    seed(:, 1) = [0.0_rk, base, 0.9_rk * base]
    seed(:, 2) = [0.0_rk, 0.1_rk * height, height]
    call design%sketch("Bracket", seed, [sketch_constraint("fix", 1), &
        sketch_constraint("horizontal", 1, 2), sketch_constraint("vertical", 2, 3), &
        sketch_constraint("dx", 1, 2, driver=1), sketch_constraint("dy", 2, 3, driver=2)], [base, height])
    if (.not. design%err%ok) error stop design%err%get_message()
    call design%sketch_data("Bracket", vertices, free)
    if (.not. design%err%ok) error stop design%err%get_message()
    if (free /= 0) error stop "The bracket is underconstrained"
    print "(a,2f9.3)", "Constrained endpoint (mm) ", vertices(3, :)

    ! Use the same solved profile for both alternatives. A 90-degree fillet has setback equal to its radius.
    call design%curve("Bracket", profile)
    if (.not. design%err%ok) error stop design%err%get_message()
    call rounded%fillet(profile, corners=[2], radius=setback)
    if (.not. rounded%err%ok) error stop rounded%err%get_message()
    call beveled%chamfer(profile, corners=[2], distance=setback)
    if (.not. beveled%err%ok) error stop beveled%err%get_message()
    call rounded%length(rounded_length, quadrature_order=12)
    if (.not. rounded%err%ok) error stop rounded%err%get_message()
    call beveled%length(beveled_length)
    if (.not. beveled%err%ok) error stop beveled%err%get_message()
    print "(a,2f10.4)", "Rounded and beveled lengths (mm) ", rounded_length, beveled_length
    if (abs(rounded_length - (base + height - 2 * setback + acos(-1.0_rk) * setback / 2)) > 1.0e-9_rk) then
        error stop "Fillet length mismatch"
    end if
    if (abs(beveled_length - (base + height - 2 * setback + sqrt(2.0_rk) * setback)) > 1.0e-9_rk) then
        error stop "Chamfer length mismatch"
    end if

    call rounded%sample(counts=61)
    if (.not. rounded%err%ok) error stop rounded%err%get_message()
    call rounded%export_samples("build/bracket_fillet.vtk")
    if (.not. rounded%err%ok) error stop rounded%err%get_message()
    call beveled%sample(counts=4)
    if (.not. beveled%err%ok) error stop beveled%err%get_message()
    call beveled%export_samples("build/bracket_chamfer.vtk")
    if (.not. beveled%err%ok) error stop beveled%err%get_message()
end program example_constrained_profile
