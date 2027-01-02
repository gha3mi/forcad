module test_core_construction

    use forcad_core, only: diagnostic, minimum_twist, rk, curve_t => curve, surface_t => surface, volume_t => volume
    use forunittest, only: unit_tests

    implicit none(type, external)

    private
    integer, parameter, public :: construction_checks = 103
    public :: run_construction_tests

    real(rk), parameter :: geometry_tol = 1.0e3_rk * epsilon(1.0_rk)
    real(rk), parameter :: geometry_pi = acos(-1.0_rk)
    real(rk), parameter :: profile_knots(7) = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: profile_points(4,2) = reshape( &
        [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 0.0_rk, 1.0_rk, -0.5_rk, 0.0_rk], [4,2])
    real(rk), parameter :: profile_weights(4) = [1.0_rk, 0.7_rk, 1.3_rk, 1.0_rk]
    real(rk), parameter :: linear_knots(4) = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: axis_points(2,3) = reshape([2, 2, 0, 0, -1, 1], [2,3])
    real(rk), parameter :: origin(3) = 0.0_rk, z_axis(3) = [0, 0, 1]

contains

    subroutine check_rational_extrusion(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        type(surface_t) :: surface, invalid_surface
        type(volume_t) :: volume
        real(rk), allocatable :: curve_point(:), surface_point(:), volume_point(:)

        call curve%define(knots_u=profile_knots, points=profile_points, weights=profile_weights, degree=2)
        call surface%extrude(curve, [0.0_rk, 0.0_rk, 2.0_rk])
        call ut%test(ti)%check(name="curve extrusion diagnostic", group="core_construction", &
            res=surface%err%ok, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="curve extrusion degree", group="core_construction", &
            res=surface%degree(), expected=[2, 1])
        ti = ti + 1
        call ut%test(ti)%check(name="curve extrusion control shape", group="core_construction", &
            res=surface%control_count(), expected=[4, 2])
        ti = ti + 1
        call ut%test(ti)%check(name="curve extrusion knot", group="core_construction", &
            res=surface%knots(1), expected=profile_knots, tol=geometry_tol)
        ti = ti + 1
        call ut%test(ti)%check(name="curve extrusion weights", group="core_construction", &
            res=surface%stored_weights(), expected=[profile_weights, profile_weights], tol=geometry_tol)
        ti = ti + 1

        curve_point = curve%evaluate(0.37_rk)
        surface_point = surface%evaluate([0.37_rk, 0.40_rk])
        call ut%test(ti)%check(name="curve extrusion geometry", group="core_construction", &
            res=surface_point, expected=[curve_point, 0.8_rk], tol=geometry_tol)
        ti = ti + 1

        call volume%extrude(surface, [0.5_rk, -0.25_rk, 1.0_rk])
        call ut%test(ti)%check(name="surface extrusion degree", group="core_construction", &
            res=volume%degree(), expected=[2, 1, 1])
        ti = ti + 1
        call ut%test(ti)%check(name="surface extrusion rationality", group="core_construction", &
            res=volume%is_rational(), expected=.true.)
        ti = ti + 1

        surface_point = surface%evaluate([0.63_rk, 0.25_rk])
        volume_point = volume%evaluate([0.63_rk, 0.25_rk, 0.60_rk])
        call ut%test(ti)%check(name="surface extrusion geometry", group="core_construction", &
            res=volume_point, expected=surface_point + 0.60_rk*[0.5_rk, -0.25_rk, 1.0_rk], tol=geometry_tol)
        ti = ti + 1

        call invalid_surface%extrude(curve, origin)
        call ut%test(ti)%check(name="zero extrusion diagnostic", group="core_construction", &
            res=invalid_surface%err%get_code(), expected=1206)
        ti = ti + 1
    end subroutine check_rational_extrusion

    subroutine check_revolution(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: axis_curve
        type(surface_t) :: radial_surface, revolved_surface, invalid_surface
        type(volume_t) :: revolved_volume
        real(rk), allocatable :: surface_point(:), volume_point(:)

        call axis_curve%define(knots_u=linear_knots, points=axis_points, degree=1)
        call revolved_surface%revolve(profile=axis_curve, pivot=origin, axis=z_axis, angle=2.0_rk*geometry_pi)
        call ut%test(ti)%check(name="curve revolution diagnostic", group="core_construction", &
            res=revolved_surface%err%ok, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="curve revolution degree", group="core_construction", &
            res=revolved_surface%degree(), expected=[1, 2])
        ti = ti + 1
        call ut%test(ti)%check(name="full revolution control shape", group="core_construction", &
            res=revolved_surface%control_count(), expected=[2, 9])
        ti = ti + 1
        call ut%test(ti)%check(name="full revolution rationality", group="core_construction", &
            res=revolved_surface%is_rational(), expected=.true.)
        ti = ti + 1

        surface_point = revolved_surface%evaluate([0.25_rk, 0.25_rk])
        call ut%test(ti)%check(name="quarter revolution geometry", group="core_construction", &
            res=surface_point, expected=[0.0_rk, 2.0_rk, -0.5_rk], tol=geometry_tol)
        ti = ti + 1

        surface_point = revolved_surface%evaluate([0.25_rk, 0.125_rk])
        call ut%test(ti)%check(name="mid-arc revolution geometry", group="core_construction", &
            res=surface_point, expected=[sqrt(2.0_rk), sqrt(2.0_rk), -0.5_rk], tol=geometry_tol)
        ti = ti + 1

        call radial_surface%extrude(axis_curve, [1.0_rk, 0.0_rk, 0.0_rk])
        call revolved_volume%revolve(profile=radial_surface, pivot=origin, axis=z_axis, angle=geometry_pi)
        volume_point = revolved_volume%evaluate([0.25_rk, 0.40_rk, 0.50_rk])
        call ut%test(ti)%check(name="surface revolution geometry", group="core_construction", &
            res=volume_point, expected=[0.0_rk, 2.4_rk, -0.5_rk], tol=geometry_tol)
        ti = ti + 1

        call invalid_surface%revolve(profile=axis_curve, pivot=origin, axis=origin, angle=geometry_pi)
        call ut%test(ti)%check(name="zero revolution axis diagnostic", group="core_construction", &
            res=invalid_surface%err%get_code(), expected=1208)
        ti = ti + 1

        call revolved_surface%revolve(profile=axis_curve, pivot=origin, &
            axis=[0.0_rk, 0.0_rk, huge(1.0_rk)], angle=0.5_rk*geometry_pi)
        surface_point = revolved_surface%evaluate([0.25_rk, 1.0_rk])
        call ut%test(ti)%check(name="scaled revolution axis", group="core_construction", &
            res=surface_point, expected=[0.0_rk, 2.0_rk, -0.5_rk], tol=geometry_tol)
        ti = ti + 1
    end subroutine check_revolution

    subroutine check_rational_sweep(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: spine_points(4, 3) = reshape([&
            0.0_rk, 0.4_rk, 1.0_rk, 1.5_rk, 0.0_rk, -0.5_rk, 0.5_rk, 0.0_rk,&
            0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk], [4, 3])
        real(rk), parameter :: spine_weights(4) = [1.0_rk, 1.2_rk, 0.8_rk, 1.0_rk]
        type(curve_t) :: curve, spine
        type(surface_t) :: surface, swept_surface, invalid_surface
        type(volume_t) :: swept_volume
        real(rk), allocatable :: curve_point(:), spine_point(:), surface_point(:), volume_point(:)

        call curve%define(knots_u=profile_knots, points=profile_points, weights=profile_weights, degree=2)
        call spine%define(knots_u=profile_knots, points=spine_points, weights=spine_weights, degree=2)
        call swept_surface%sweep(profile=curve, path=spine, origin=origin)
        call ut%test(ti)%check(name="curve sweep diagnostic", group="core_construction", &
            res=swept_surface%err%ok, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="curve sweep degree", group="core_construction", &
            res=swept_surface%degree(), expected=[2, 2])
        ti = ti + 1
        call ut%test(ti)%check(name="curve sweep control shape", group="core_construction", &
            res=swept_surface%control_count(), expected=[4, 4])
        ti = ti + 1
        call ut%test(ti)%check(name="curve sweep rationality", group="core_construction", &
            res=swept_surface%is_rational(), expected=.true.)
        ti = ti + 1

        curve_point = curve%evaluate(0.31_rk)
        spine_point = spine%evaluate(0.67_rk)
        surface_point = swept_surface%evaluate([0.31_rk, 0.67_rk])
        call ut%test(ti)%check(name="curve sweep exact geometry", group="core_construction", &
            res=surface_point, expected=[curve_point, 0.0_rk] + spine_point, tol=geometry_tol)
        ti = ti + 1

        call surface%extrude(curve, [0.0_rk, 0.0_rk, 2.0_rk])
        call swept_volume%sweep(profile=surface, path=spine, origin=origin)
        call ut%test(ti)%check(name="surface sweep degree", group="core_construction", &
            res=swept_volume%degree(), expected=[2, 1, 2])
        ti = ti + 1

        surface_point = surface%evaluate([0.42_rk, 0.36_rk])
        spine_point = spine%evaluate(0.58_rk)
        volume_point = swept_volume%evaluate([0.42_rk, 0.36_rk, 0.58_rk])
        call ut%test(ti)%check(name="surface sweep exact geometry", group="core_construction", &
            res=volume_point, expected=surface_point + spine_point, tol=geometry_tol)
        ti = ti + 1

        call invalid_surface%sweep(profile=curve, path=spine, origin=[real(rk) ::])
        call ut%test(ti)%check(name="sweep origin diagnostic", group="core_construction", &
            res=invalid_surface%err%get_code(), expected=1212)
        ti = ti + 1
    end subroutine check_rational_sweep

    subroutine check_loft_interpolation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: curve_parameters(4) = [0.0_rk, 0.18_rk, 0.64_rk, 1.0_rk]
        real(rk), parameter :: surface_parameters(3) = [0.0_rk, 0.40_rk, 1.0_rk]
        type(curve_t) :: axis_curve, curve_sections(4)
        type(surface_t) :: invalid_surface, lofted_surface, surface_sections(3)
        type(volume_t) :: lofted_volume
        real(rk), allocatable :: curve_point(:), surface_point(:), volume_point(:)
        real(rk) :: section_points(4, 3), loft_error, xi
        integer :: section, sample

        do section = 1, size(curve_sections)
            xi = real(section-1, rk)/real(size(curve_sections)-1, rk)
            section_points(:, 1) = (1.0_rk+0.12_rk*xi)*profile_points(:, 1) + 0.20_rk*xi
            section_points(:, 2) = profile_points(:, 2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk, 1.0_rk, 1.0_rk, 0.0_rk]
            section_points(:, 3) = 3.0_rk*xi + 0.15_rk*xi*profile_points(:, 1)
            call curve_sections(section)%define(knots_u=profile_knots, points=section_points, &
                weights=profile_weights, degree=2)
        end do
        call lofted_surface%loft(sections=curve_sections, parameters=curve_parameters, degree=3)
        call ut%test(ti)%check(name="curve loft diagnostic", group="core_construction", &
            res=lofted_surface%err%ok, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="curve loft degree", group="core_construction", &
            res=lofted_surface%degree(), expected=[2, 3])
        ti = ti + 1
        call ut%test(ti)%check(name="curve loft control shape", group="core_construction", &
            res=lofted_surface%control_count(), expected=[4, 4])
        ti = ti + 1
        call ut%test(ti)%check(name="curve loft rationality", group="core_construction", &
            res=lofted_surface%is_rational(), expected=.true.)
        ti = ti + 1

        loft_error = 0.0_rk
        do section = 1, size(curve_sections)
            do sample = 1, 3
                xi = real(2*sample-1, rk)/6.0_rk
                curve_point = curve_sections(section)%evaluate(xi)
                surface_point = lofted_surface%evaluate([xi, curve_parameters(section)])
                loft_error = max(loft_error, maxval(abs(surface_point-curve_point)))
            end do
        end do
        call ut%test(ti)%check(name="curve loft section interpolation", group="core_construction", &
            res=loft_error, expected=0.0_rk, tol=geometry_tol)
        ti = ti + 1

        do section = 1, size(surface_sections)
            call surface_sections(section)%extrude(profile=curve_sections(section), &
                vector=[0.10_rk*real(section-2, rk), 0.15_rk, 0.75_rk+0.10_rk*real(section, rk)])
        end do
        call lofted_volume%loft(sections=surface_sections, parameters=surface_parameters, degree=2)
        call ut%test(ti)%check(name="surface loft diagnostic", group="core_construction", &
            res=lofted_volume%err%ok, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="surface loft degree", group="core_construction", &
            res=lofted_volume%degree(), expected=[2, 1, 2])
        ti = ti + 1

        loft_error = 0.0_rk
        do section = 1, size(surface_sections)
            do sample = 1, 3
                xi = real(2*sample-1, rk)/6.0_rk
                surface_point = surface_sections(section)%evaluate([xi, 1.0_rk-xi])
                volume_point = lofted_volume%evaluate([xi, 1.0_rk-xi, surface_parameters(section)])
                loft_error = max(loft_error, maxval(abs(volume_point-surface_point)))
            end do
        end do
        call ut%test(ti)%check(name="surface loft section interpolation", group="core_construction", &
            res=loft_error, expected=0.0_rk, tol=geometry_tol)
        ti = ti + 1

        call axis_curve%define(knots_u=linear_knots, points=axis_points, degree=1)
        call invalid_surface%loft(sections=[curve_sections(1), axis_curve], degree=1)
        call ut%test(ti)%check(name="incompatible loft section diagnostic", group="core_construction", &
            res=invalid_surface%err%get_code(), expected=1237)
        ti = ti + 1

        call invalid_surface%loft(sections=curve_sections, parameters=[0.0_rk, 0.5_rk, 0.4_rk, 1.0_rk], degree=2)
        call ut%test(ti)%check(name="loft parameter diagnostic", group="core_construction", &
            res=invalid_surface%err%get_code(), expected=1233)
        ti = ti + 1
    end subroutine check_loft_interpolation

    subroutine check_periodic_directions(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: periodic_curve
        type(surface_t) :: periodic_surface
        type(volume_t) :: periodic_volume
        real(rk) :: periodic_knot(9), periodic_points(6, 3), periodic_weights(6)
        integer :: d

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        periodic_points(1, :) = [ 1.0_rk, 0.0_rk, 0.0_rk]
        periodic_points(2, :) = [ 0.0_rk, 1.0_rk, 0.0_rk]
        periodic_points(3, :) = [-1.0_rk, 0.0_rk, 0.0_rk]
        periodic_points(4, :) = [ 0.0_rk, -1.0_rk, 0.0_rk]
        periodic_points(5, :) = periodic_points(1, :)
        periodic_points(6, :) = periodic_points(2, :)
        periodic_weights = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        call periodic_curve%define(knots_u=periodic_knot, points=periodic_points, &
            weights=periodic_weights, degree=2, wrap_parameters=.true.)
        call periodic_surface%extrude(periodic_curve, z_axis)
        call ut%test(ti)%check(name="curve extrusion periodic directions", group="core_construction", &
            res=[(periodic_surface%parameter_wrapping(d), d=1,2)], expected=[.true., .false.])
        ti = ti + 1

        call periodic_volume%extrude(periodic_surface, z_axis)
        call ut%test(ti)%check(name="surface extrusion periodic directions", group="core_construction", &
            res=[(periodic_volume%parameter_wrapping(d), d=1,3)], expected=[.true., .false., .false.])
        ti = ti + 1

        call periodic_surface%revolve(profile=periodic_curve, pivot=origin, axis=z_axis, angle=0.5_rk*geometry_pi)
        call ut%test(ti)%check(name="curve revolution periodic directions", group="core_construction", &
            res=[(periodic_surface%parameter_wrapping(d), d=1,2)], expected=[.true., .false.])
        ti = ti + 1

        call periodic_surface%sweep(periodic_curve, periodic_curve)
        call ut%test(ti)%check(name="curve sweep periodic directions", group="core_construction", &
            res=[(periodic_surface%parameter_wrapping(d), d=1,2)], expected=[.true., .true.])
        ti = ti + 1

        call periodic_surface%loft([periodic_curve, periodic_curve], degree=1)
        call ut%test(ti)%check(name="curve loft periodic directions", group="core_construction", &
            res=[(periodic_surface%parameter_wrapping(d), d=1,2)], expected=[.true., .false.])
        ti = ti + 1
    end subroutine check_periodic_directions

    subroutine check_polynomial_profiles(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: axis_curve
        type(surface_t) :: polynomial_surface, result_surface
        type(volume_t) :: result_volume

        call axis_curve%define(knots_u=linear_knots, points=axis_points, degree=1)
        call polynomial_surface%rectangle([1.0_rk, 1.0_rk], [2, 2])

        call result_surface%extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        call ut%test(ti)%check(name="polynomial curve extrusion", group="core_construction", &
            res=result_surface%err%ok .and. .not. result_surface%is_rational(), expected=.true.)
        ti = ti + 1

        call result_volume%extrude(polynomial_surface, z_axis)
        call ut%test(ti)%check(name="polynomial surface extrusion", group="core_construction", &
            res=result_volume%err%ok .and. .not. result_volume%is_rational(), expected=.true.)
        ti = ti + 1

        call result_surface%revolve(profile=axis_curve, pivot=origin, axis=z_axis, angle=0.5_rk*geometry_pi)
        call ut%test(ti)%check(name="polynomial curve revolution", group="core_construction", &
            res=result_surface%err%ok .and. result_surface%is_rational(), expected=.true.)
        ti = ti + 1

        call result_volume%revolve(profile=polynomial_surface, pivot=origin, axis=z_axis, angle=0.5_rk*geometry_pi)
        call ut%test(ti)%check(name="polynomial surface revolution", group="core_construction", &
            res=result_volume%err%ok .and. result_volume%is_rational(), expected=.true.)
        ti = ti + 1

        call result_surface%sweep(axis_curve, axis_curve)
        call ut%test(ti)%check(name="polynomial curve sweep", group="core_construction", &
            res=result_surface%err%ok .and. .not. result_surface%is_rational(), expected=.true.)
        ti = ti + 1

        call result_volume%sweep(polynomial_surface, axis_curve)
        call ut%test(ti)%check(name="polynomial surface sweep", group="core_construction", &
            res=result_volume%err%ok .and. .not. result_volume%is_rational(), expected=.true.)
        ti = ti + 1

        call result_surface%loft([axis_curve, axis_curve], degree=1)
        call ut%test(ti)%check(name="polynomial curve loft", group="core_construction", &
            res=result_surface%err%ok .and. .not. result_surface%is_rational(), expected=.true.)
        ti = ti + 1

        call result_volume%loft([polynomial_surface, polynomial_surface], degree=1)
        call ut%test(ti)%check(name="polynomial surface loft", group="core_construction", &
            res=result_volume%err%ok .and. .not. result_volume%is_rational(), expected=.true.)
        ti = ti + 1

        call result_volume%sweep(profile=polynomial_surface, path=axis_curve, origin=[real(rk) ::])
        call ut%test(ti)%check(name="surface sweep origin diagnostic", group="core_construction", &
            res=result_volume%err%get_code(), expected=1212)
        ti = ti + 1
    end subroutine check_polynomial_profiles

    subroutine check_rejected_profiles(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: axis_curve, invalid_curve
        type(surface_t) :: invalid_surface, result_surface
        type(volume_t) :: result_volume

        call axis_curve%define(knots_u=linear_knots, points=axis_points, degree=1)
        call invalid_curve%define(knots_u=linear_knots, points=axis_points, weights=[1.0_rk, 0.0_rk], degree=1)
        call invalid_surface%extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        call ut%test(ti)%check(name="invalid curve extrusion source", group="core_construction", &
            res=invalid_surface%err%get_code(), expected=1003)
        ti = ti + 1

        call result_volume%extrude(invalid_surface, z_axis)
        call ut%test(ti)%check(name="invalid surface extrusion source", group="core_construction", &
            res=result_volume%err%get_code(), expected=1003)
        ti = ti + 1

        call result_surface%revolve(profile=invalid_curve, pivot=origin, axis=z_axis, angle=geometry_pi)
        call ut%test(ti)%check(name="invalid curve revolution source", group="core_construction", &
            res=result_surface%err%get_code(), expected=1003)
        ti = ti + 1

        call result_volume%revolve(profile=invalid_surface, pivot=origin, axis=z_axis, angle=geometry_pi)
        call ut%test(ti)%check(name="invalid surface revolution source", group="core_construction", &
            res=result_volume%err%get_code(), expected=1003)
        ti = ti + 1

        call result_surface%sweep(invalid_curve, axis_curve)
        call ut%test(ti)%check(name="invalid curve sweep source", group="core_construction", &
            res=result_surface%err%get_code(), expected=1003)
        ti = ti + 1

        call result_volume%sweep(invalid_surface, axis_curve)
        call ut%test(ti)%check(name="invalid surface sweep source", group="core_construction", &
            res=result_volume%err%get_code(), expected=1003)
        ti = ti + 1
    end subroutine check_rejected_profiles

    subroutine check_loft_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve_sections(3)
        type(surface_t) :: surface_sections(3), result_surface
        type(volume_t) :: result_volume

        call curve_sections(1)%define(points=axis_points)
        call surface_sections(1)%rectangle([1.0_rk, 1.0_rk], [2, 2])
        curve_sections(2:) = curve_sections(1)
        surface_sections(2:) = surface_sections(1)

        call result_surface%loft(curve_sections(:1), degree=1)
        call ut%test(ti)%check(name="curve loft section count", group="core_construction", &
            res=result_surface%err%get_code(), expected=1230)
        ti = ti + 1

        call result_surface%loft(sections=curve_sections, parameters=[0.0_rk, 1.0_rk], degree=1)
        call ut%test(ti)%check(name="curve loft parameter count", group="core_construction", &
            res=result_surface%err%get_code(), expected=1232)
        ti = ti + 1

        call result_surface%loft(curve_sections, degree=size(curve_sections))
        call ut%test(ti)%check(name="curve loft degree range", group="core_construction", &
            res=result_surface%err%get_code(), expected=1231)
        ti = ti + 1

        call result_volume%loft(surface_sections(:1), degree=1)
        call ut%test(ti)%check(name="surface loft section count", group="core_construction", &
            res=result_volume%err%get_code(), expected=1230)
        ti = ti + 1

        call result_volume%loft(sections=surface_sections, parameters=[0.0_rk, 1.0_rk], degree=1)
        call ut%test(ti)%check(name="surface loft parameter count", group="core_construction", &
            res=result_volume%err%get_code(), expected=1232)
        ti = ti + 1

        call result_volume%loft(surface_sections, degree=size(surface_sections))
        call ut%test(ti)%check(name="surface loft degree range", group="core_construction", &
            res=result_volume%err%get_code(), expected=1231)
        ti = ti + 1
    end subroutine check_loft_validation

    subroutine check_small_domain_loft_knot(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: domain = 1.0e-14_rk
        real(rk), parameter :: knot_a(4) = [0.0_rk,0.0_rk,domain,domain]
        real(rk), parameter :: knot_b(4) = [0.0_rk, 0.0_rk, domain+1.0e-15_rk, domain+1.0e-15_rk]
        real(rk), parameter :: points_a(2,2) = reshape([0, 1, 0, 0], [2,2])
        real(rk), parameter :: points_b(2,2) = reshape([0, 1, 1, 1], [2,2])
        type(curve_t) :: sections(2)
        type(surface_t) :: surface

        call sections(1)%define(knots_u=knot_a, points=points_a, degree=1)
        call sections(2)%define(knots_u=knot_b, points=points_b, degree=1)
        call surface%loft(sections, degree=1)
        call ut%test(ti)%check(name="small-domain loft knot mismatch", group="core_construction", &
            res=surface%err%get_code(), expected=1237)
        ti = ti + 1
    end subroutine check_small_domain_loft_knot

    subroutine check_profile_errors(ut, ti)
        use fordebug, only: debug_error
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: line,upper,path,bad
        type(surface_t) :: face,ruled
        type(volume_t) :: solid
        real(rk),parameter :: zero(3)=0,up(3)=[0,0,1],pi=acos(-1.0_rk)
        real(rk),parameter :: x(2,3)=reshape([1,2,0,0,0,0],[2,3])
        character(:),allocatable :: detail
        logical :: ok

        call line%define(points=x)
        call face%extrude(line,[0.0_rk,1.0_rk,0.0_rk])
        call ruled%extrude(line,zero)
        call solid%extrude(face,zero)
        ok=ruled%err%get_code()==1206.and.solid%err%get_code()==1206.and.solid%err%get_severity()==debug_error
        ok=ok.and.solid%err%get_location()=='extrude'.and.solid%err%get_category()=='construction'
        ok=ok.and.solid%err%get_suggestion()==ruled%err%get_suggestion().and.all(line%control_points()==x)
        call ut%test(ti)%check(name='profile displacement',res=ok,expected=.true., &
            msg='Curve and surface extrusion should give the same cause.',group='core_construction')
        ti = ti + 1

        call solid%revolve(face,zero,up,0.0_rk)
        ok=solid%err%get_code()==1209
        call ruled%revolve(line,zero,up,3*pi,single_turn=.true.)
        call solid%revolve(face,zero,up,3*pi)
        ok=ok.and.ruled%err%get_code()==1210.and.solid%err%ok
        call ruled%revolve(line,zero,up,-pi/2)
        if (ruled%err%ok) ok=ok.and.norm2(ruled%evaluate([1.0_rk,1.0_rk])-[0,-2,0])<100*epsilon(pi)
        call ut%test(ti)%check(name='signed profile revolution',res=ok.and.ruled%err%ok,expected=.true., &
            msg='Angle, signed direction or optional single-turn limit was lost.',group='core_construction')
        ti = ti + 1

        call bad%define(points=x,weights=[1.0_rk,-1.0_rk])
        call ruled%sweep(line,bad)
        call solid%sweep(face,bad,transport=minimum_twist, &
            tolerance=0.1_rk)
        ok=.not.bad%err%ok.and.ruled%err%get_code()==bad%err%get_code().and.solid%err%get_code()==bad%err%get_code()
        call ruled%loft([line,bad],detail=detail,match=.true.)
        ok=ok.and.ruled%err%get_message()==bad%err%get_message().and.ruled%err%get_location()==bad%err%get_location()
        ok=ok.and.index(detail,trim(bad%err%get_message()))>0.and.index(detail,'Section 2')>0
        call ruled%extrude(bad,up)
        ok=ok.and.ruled%err%get_code()==bad%err%get_code()
        call ut%test(ti)%check(name='original construction cause',res=ok,expected=.true., &
            msg='Construction replaced the rejected input diagnostic.',group='core_construction')
        ti = ti + 1

        call ruled%sweep(line,line,tolerance=0.1_rk)
        ok=ruled%err%get_code()==1297
        call ruled%sweep(line,line,transport=minimum_twist)
        ok=ok.and.ruled%err%get_code()==1214
        call solid%sweep(face,line,transport=-1)
        ok=ok.and.solid%err%get_code()==1298
        call path%define(points=0*x)
        call ruled%sweep(line,path,transport=minimum_twist, &
            tolerance=0.01_rk)
        call solid%sweep(face,line,transport=minimum_twist, &
            tolerance=0.0_rk)
        ok=ok.and.ruled%err%get_code()==1215.and.solid%err%get_code()==1214
        call ruled%sweep(line,line,transport=minimum_twist, &
            tolerance=0.01_rk,reference=[1.0_rk,0.0_rk,0.0_rk])
        call ut%test(ti)%check(name='sweep tangent and reference',res=ok.and.ruled%err%get_code()==1216,expected=.true., &
            msg='Path, tolerance and reference failures need different corrections.',group='core_construction')
        ti = ti + 1

        upper=line
        call upper%transform(offset=up)
        call upper%insert_knots([0.25_rk],[1])
        call ruled%loft([line,upper])
        ok=ruled%err%get_code()==1237
        call ruled%loft([line,upper],[1.0_rk,1.0_rk],detail=detail,match=.true.)
        ok=ok.and.ruled%err%get_code()==1233.and.detail==ruled%err%get_message()
        call ruled%loft([line,upper],axes=[1,2],detail=detail,match=.true.)
        ok=ok.and.ruled%err%get_code()==1147.and.ruled%err%get_location()=='reparameterize'
        call ruled%loft([line,upper],detail=detail,match=.true.)
        ok=ok.and.len(detail)==0.and.ruled%err%ok.and.line%control_count()==2.and.upper%control_count()==3
        call ut%test(ti)%check(name='loft section retry',res=ok,expected=.true., &
            msg='Check section order before matching and preserve the original sections.',group='core_construction')
        ti = ti + 1
    end subroutine check_profile_errors

    subroutine check_general_construction(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: line,upper,path,profile,fillet,chamfer,bad
        type(surface_t) :: face,ruled,follow
        type(surface_t),target :: top
        type(volume_t) :: solid
        real(rk),parameter :: tol=500.0_rk*epsilon(1.0_rk)
        real(rk),parameter :: k(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk),parameter :: x(2,3)=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3])
        real(rk),parameter :: right_angle(3,2)=reshape([0.0_rk,2.0_rk,2.0_rk,0.0_rk,0.0_rk,2.0_rk],[3,2])
        real(rk) :: expected(3),t,phi
        real(rk),allocatable :: point(:)
        integer :: i
        logical :: ok

        call line%define(k,x,degree=1)
        upper=line%reverse()
        call upper%transform(offset=[0.0_rk,1.0_rk,0.0_rk])
        call ruled%loft([line,upper],axes=[1,-1],match=.false.)
        ok=ruled%err%ok
        if(ok)ok=norm2(ruled%evaluate([0.2_rk,1.0_rk])-[0.2_rk,1.0_rk,0.0_rk])<tol
        call upper%elevate_degree(1)
        call upper%insert_knots([0.375_rk],[1])
        upper=upper%reparameterize(-1.0_rk,3.0_rk)
        call ruled%loft([line,upper],axes=[1,-1],match=.true.)
        ok=ok.and.ruled%err%ok.and.line%control_count()==2
        if(ok)ok=norm2(ruled%evaluate([0.2_rk,1.0_rk])-[0.2_rk,1.0_rk,0.0_rk])<tol
        call ut%test(ti)%check(name='matched curve sections',res=ok,expected=.true., &
            msg='Section orientation, domain, degree or knot matching changed a loft boundary.',group='core_construction')
        ti = ti + 1

        call face%extrude(line,[0.0_rk,1.0_rk,0.0_rk])
        top=face%reparameterize([-2,1])
        call top%transform(offset=[0.0_rk,0.0_rk,1.0_rk])
        call top%elevate_degree(2,1)
        call top%insert_knots(1,[0.6_rk],[1])
        call solid%loft([face,top],axes=reshape([1,2,2,-1],[2,2]),match=.true.)
        ok=solid%err%ok
        if(ok)ok=norm2(solid%evaluate([0.2_rk,0.7_rk,0.5_rk])-[0.2_rk,0.7_rk,0.5_rk])<tol
        call ut%test(ti)%check(name='matched surface sections',res=ok,expected=.true., &
            msg='Signed section axis correspondence failed in a volume loft.',group='core_construction')
        ti = ti + 1

        call path%define(points=reshape([2.0_rk,2.0_rk,0.0_rk,0.0_rk,2.0_rk,2.0_rk],[3,2]), &
            weights=[1.0_rk,sqrt(0.5_rk),1.0_rk])
        call line%define(k,reshape([2.0_rk,3.0_rk,0.0_rk,0.0_rk],[2,2]),degree=1)
        call follow%sweep(line,path,transport=minimum_twist, &
            tolerance=0.002_rk)
        ok=follow%err%ok
        if(ok)then
            do i=0,30
                t=real(i,rk)/30.0_rk
                point=path%evaluate(t)
                expected=[1.5_rk*point,0.0_rk]
                ok=ok.and.norm2(follow%evaluate([1.0_rk,t])-expected)<=0.002_rk+tol
            end do
        end if
        call ut%test(ti)%check(name='curved following sweep',res=ok,expected=.true., &
            msg='Swept radial section missed its known circular trajectory.',group='core_construction')
        ti = ti + 1

        call face%extrude(line,[0.0_rk,0.0_rk,1.0_rk])
        call solid%sweep(face,path,transport=minimum_twist, &
            tolerance=0.004_rk)
        ok=solid%err%ok
        if(ok)ok=norm2(solid%evaluate([1.0_rk,1.0_rk,1.0_rk])-[0.0_rk,3.0_rk,1.0_rk])<tol
        call ut%test(ti)%check(name='follow-path volume',res=ok,expected=.true., &
            msg='Swept surface end face lost its position or orientation.',group='core_construction')
        ti = ti + 1

        call profile%define([0.0_rk,0.0_rk,0.25_rk,1.0_rk,1.0_rk],right_angle,[1.0_rk,3.0_rk,2.0_rk],degree=1)
        call fillet%fillet(profile,[2],1.0_rk)
        call chamfer%chamfer(profile,[2],0.5_rk)
        ok=fillet%err%ok.and.chamfer%err%ok
        if(ok)then
            point=fillet%evaluate(0.5_rk)
            phi=acos(-1.0_rk)/4.0_rk
            ok=norm2(point-[1.0_rk+cos(phi),1.0_rk-sin(phi)])<tol
            ok=ok.and.norm2(chamfer%evaluate(0.5_rk)-[1.75_rk,0.25_rk])<tol
        end if
        call ut%test(ti)%check(name='planar profile corners',res=ok,expected=.true., &
            msg='Fillet arc radius or chamfer offsets are incorrect.',group='core_construction')
        ti = ti + 1

        call bad%fillet(profile,[2],3.0_rk)
        ok=.not.bad%err%ok.and.profile%control_count()==3
        call follow%sweep(line,path,transport=minimum_twist, &
            tolerance=0.001_rk,reference=[0.0_rk,1.0_rk,0.0_rk])
        ok=ok.and..not.follow%err%ok
        call ut%test(ti)%check(name='invalid construction geometry',res=ok,expected=.true., &
            msg='An oversized fillet or singular sweep reference was accepted.',group='core_construction')
        ti = ti + 1

        call follow%sweep(line,profile,transport=minimum_twist, &
            tolerance=0.002_rk)
        ok=.not.follow%err%ok
        call path%circle([0.0_rk,0.0_rk,0.0_rk],2.0_rk)
        call follow%sweep(line,path,transport=minimum_twist, &
            tolerance=0.002_rk)
        ok=ok.and.follow%err%ok
        if(ok)ok=norm2(follow%evaluate([1.0_rk,0.0_rk])-follow%evaluate([1.0_rk,1.0_rk]))<tol
        call ut%test(ti)%check(name='following sweep path joins',res=ok,expected=.true., &
            msg='A corner path was accepted or a smooth closed circular sweep developed a seam gap.',group='core_construction')
        ti = ti + 1

        call line%define(k,x,degree=1,wrap_parameters=.true.)
        upper=line
        call upper%insert_knots([0.5_rk],[1])
        call ruled%loft([line,upper])
        ok=.not.ruled%err%ok
        call ut%test(ti)%check(name='strict wrapped loft validation',res=ok,expected=.true., &
            msg='Wrapped loft sections with different control counts must fail safely.',group='core_construction')
        ti = ti + 1
    end subroutine check_general_construction

    subroutine check_profile_frames(ut, ti)
        use forcad_core, only: frame_t => frame
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: profile,rail,inclined,placed_rail
        type(surface_t) :: flat,placed,reference,result
        type(frame_t) :: frame
        real(rk),parameter :: k(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: c,s,uv(2),difference
        integer :: i,j
        logical :: ok
        c=cos(0.61_rk)
        s=sin(0.61_rk)
        frame%axes=reshape([1.0_rk,0.0_rk,0.0_rk,0.0_rk,c,s,0.0_rk,-s,c],[3,3])
        frame%origin=[4.0_rk,-3.0_rk,7.0_rk]
        call profile%define(k,reshape([2.0_rk,3.0_rk,0.0_rk,0.0_rk],[2,2]),degree=1)
        call rail%define(points=reshape([2.0_rk,2.0_rk,0.0_rk,0.0_rk,2.0_rk,2.0_rk],[3,2]), &
            weights=[1.0_rk,sqrt(0.5_rk),1.0_rk])
        inclined=profile%placed(frame)
        placed_rail=rail%placed(frame)
        call reference%sweep(profile,rail,transport=minimum_twist, &
            tolerance=0.0001_rk)
        call result%sweep(inclined,placed_rail,transport=minimum_twist, &
            tolerance=0.0001_rk)
        ok=reference%err%ok.and.result%err%ok
        difference=0.0_rk
        if (ok) then
            do i=0,30
                do j=0,10
                    uv=[j/10.0_rk,i/30.0_rk]
                    difference=max(difference,norm2(result%evaluate(uv)-frame%point_to_world(reference%evaluate(uv))))
                end do
            end do
        end if
        call ut%test(ti)%check(name='rotated minimum-twist quarter circle',res=ok.and.difference<500*epsilon(c),expected=.true., &
            msg='Changing the rail and profile placement changed sweep twist.',group='core_construction')
        ti = ti + 1
        call flat%extrude(profile,[0.0_rk,1.0_rk])
        placed=flat%placed(frame)
        ok=placed%err%ok.and.all(placed%degree()==flat%degree()).and.size(placed_rail%stored_weights())==3
        if (ok) ok=norm2(placed%evaluate([0.3_rk,0.7_rk])-frame%point_to_world([2.3_rk,0.7_rk,0.0_rk]))<100*epsilon(c)
        call ut%test(ti)%check(name='tilted planar profiles',res=ok,expected=.true., &
            msg='Planar placement lost geometry or spline data.',group='core_construction')
        ti = ti + 1
        call result%revolve(inclined,frame%origin,frame%axes(:,2),huge(c))
        call ut%test(ti)%check(name='unrepresentable revolution',res=result%err%ok,expected=.false., &
            msg='An unrepresentable revolution should return a diagnostic.',group='core_construction')
        ti = ti + 1
    end subroutine check_profile_frames

    subroutine check_sweep_coordinates(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: profile, path
        type(surface_t) :: surface
        type(volume_t) :: volume
        real(rk), parameter :: knots(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: point(:)

        call profile%define(knots_u=knots,points=reshape([0.0_rk,1.0_rk],[2,1]),degree=1)
        call path%define(knots_u=knots,points=reshape([0.0_rk,0.0_rk,0.0_rk,2.0_rk],[2,2]),degree=1)
        call surface%sweep(profile,path,origin=[0.0_rk,0.0_rk,4.0_rk])
        point = surface%evaluate([1.0_rk,1.0_rk])
        call ut%test(ti)%check(name='Sweep with a spatial attachment and planar path', &
            res=point, expected=[1.0_rk,2.0_rk,-4.0_rk], tol=epsilon(1.0_rk), group='core_construction')
        ti = ti + 1
        call path%define(knots_u=knots,points=reshape([0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,3.0_rk],[2,3]),degree=1)
        call volume%sweep(surface,path,origin=[1.0_rk])
        point = volume%evaluate([1.0_rk,1.0_rk,1.0_rk])
        call ut%test(ti)%check(name='Volume sweep pads trailing attachment coordinates', &
            res=point, expected=[0.0_rk,2.0_rk,-1.0_rk], tol=epsilon(1.0_rk), group='core_construction')
        ti = ti + 1
    end subroutine check_sweep_coordinates

    subroutine check_spatial_corners(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: profile,rounded,beveled,repeated,rejected
        real(rk),parameter :: tol=500.0_rk*epsilon(1.0_rk)
        real(rk),parameter :: k(6)=[0.0_rk,0.0_rk,0.2_rk,0.7_rk,1.0_rk,1.0_rk]
        real(rk),parameter :: points(4,3)=reshape([0,2,2,2, 0,0,2,2, 0,0,0,2],[4,3])
        real(rk),allocatable :: ends(:,:,:)
        real(rk) :: t,center(3),factor,scaled(4,3)
        real(rk),parameter :: mixed(7,2)=reshape([0,1,2,2,2,3,4, 0,1,0,1,2,2,2],[7,2])
        integer,allocatable :: choices(:)
        character(:),allocatable :: detail
        integer :: i
        logical :: ok

        call profile%define(k,points,degree=1)
        choices=profile%corners()
        ok=size(choices)==2
        if(ok)ok=all(choices==[2,3])
        call rounded%fillet(profile,[3,2],0.5_rk,detail,ends)
        ok=ok.and.rounded%err%ok.and.allocated(ends)
        if(ok)then
            ok=norm2(ends(:,1,1)-[2.0_rk,1.5_rk,0.0_rk])<tol.and. &
               norm2(ends(:,2,2)-[2.0_rk,0.5_rk,0.0_rk])<tol
            center=[2.0_rk,1.5_rk,0.5_rk]
            do i=0,10
                t=(3.0_rk+real(i,rk)/10)/5
                ok=ok.and.abs(norm2(rounded%evaluate(t)-center)-0.5_rk)<tol
            end do
        end if
        call ut%test(ti)%check(name='fillets in different turn planes',res=ok,expected=.true., &
            msg='Spatial turns lost their input order, tangent endpoints or constant radius.',group='core_construction')
        ti = ti + 1

        call beveled%chamfer(profile,[2,3],0.25_rk,detail,0.5_rk,ends)
        ok=beveled%err%ok.and.allocated(ends)
        if(ok)ok=norm2(ends(:,1,2)-[2.0_rk,1.75_rk,0.0_rk])<tol.and. &
            norm2(ends(:,2,2)-[2.0_rk,2.0_rk,0.5_rk])<tol.and. &
            norm2(beveled%evaluate(0.7_rk)-[2.0_rk,1.875_rk,0.25_rk])<tol
        call ut%test(ti)%check(name='asymmetric spatial chamfers',res=ok,expected=.true., &
            msg='Incoming or outgoing setback was measured in the wrong direction.',group='core_construction')
        ti = ti + 1

        call rounded%fillet(profile,[2],0.5_rk)
        choices=rounded%corners()
        ok=size(choices)==1
        if(ok)ok=choices(1)==7
        call repeated%fillet(rounded,[7],0.25_rk,detail)
        ok=ok.and.repeated%err%ok
        if(ok)then
            do i=0,10
                t=1.0_rk+real(i,rk)/10
                ok=ok.and.norm2(rounded%evaluate(t/4)-repeated%evaluate(t/5))<tol
            end do
        end if
        call ut%test(ti)%check(name='successive exact fillets',res=ok,expected=.true., &
            msg='Editing a second vertex changed the previously rounded span.',group='core_construction')
        ti = ti + 1

        call rejected%chamfer(profile,[2,3],0.8_rk,detail,1.3_rk,ends)
        ok=rejected%err%get_code()==1252.and.index(detail,'span 2')>0.and..not.allocated(ends)
        call rejected%fillet(profile,[3,2],1.0_rk,detail)
        ok=ok.and.rejected%err%get_code()==1252.and.index(detail,'combined')>0
        call ut%test(ti)%check(name='shared span trim budget',res=ok,expected=.true., &
            msg='Adjacent modifications consumed their shared span without a diagnostic.',group='core_construction')
        ti = ti + 1

        call rejected%fillet(profile,[2],0.0_rk,detail,ends)
        ok=rejected%err%get_code()==1243.and.rejected%err%get_location()=='fillet_corner'.and..not.allocated(ends)
        call rejected%chamfer(profile,[2],0.5_rk,detail,-1.0_rk)
        ok=ok.and.rejected%err%get_code()==1243.and.rejected%err%get_location()=='chamfer_corner'
        call rejected%fillet(profile,[integer ::],0.5_rk,detail)
        ok=ok.and.rejected%err%get_code()==1242.and.rejected%err%get_category()=='construction'
        call repeated%chamfer(rejected,[2],0.5_rk,detail)
        ok=ok.and.repeated%err%get_code()==1242.and.repeated%err%get_location()=='fillet_corner'
        call ut%test(ti)%check(name='Corner sizes, missing selection and original error',res=ok,expected=.true., &
            group='core_construction')
        ti = ti + 1

        call rejected%fillet(rounded,[3],0.25_rk,detail)
        ok=.not.rejected%err%ok.and.index(detail,'straight')>0
        call rejected%fillet(rounded,[4],0.25_rk,detail)
        ok=ok.and..not.rejected%err%ok.and.index(detail,'endpoint')>0
        call rejected%chamfer(profile,[2,2],0.25_rk,detail)
        ok=ok.and.rejected%err%get_code()==1247.and.index(detail,'twice')>0
        call ut%test(ti)%check(name='invalid corner selections',res=ok,expected=.true., &
            msg='Curved incident spans, interior Bezier handles or repeated controls were accepted.',group='core_construction')
        ti = ti + 1

        call profile%elevate_degree(2)
        choices=profile%corners()
        ok=size(choices)==2
        if(ok)ok=all(choices==[4,7])
        call repeated%fillet(profile,[4,7],0.5_rk,detail)
        ok=ok.and.repeated%err%ok
        if(ok)then
            center=[2.0_rk,1.5_rk,0.5_rk]
            do i=0,10
                t=(3.0_rk+real(i,rk)/10)/5
                ok=ok.and.abs(norm2(repeated%evaluate(t)-center)-0.5_rk)<tol
            end do
        end if
        call ut%test(ti)%check(name='degree-elevated spatial fillets',res=ok,expected=.true., &
            msg='Higher-degree straight incident spans did not retain an exact circular turn.',group='core_construction')
        ti = ti + 1

        call profile%define([0.0_rk,0.0_rk,0.0_rk,0.2_rk,0.2_rk,0.7_rk,0.7_rk,1.0_rk,1.0_rk,1.0_rk], &
            mixed,[2.0_rk,0.8_rk,1.5_rk,2.0_rk,0.6_rk,1.0_rk,3.0_rk],degree=2)
        call repeated%fillet(profile,[5],0.5_rk,detail)
        ok=repeated%err%ok
        if(ok)then
            do i=0,10
                t=real(i,rk)/10
                ok=ok.and.norm2(repeated%evaluate(t/4)-profile%evaluate(t*0.2_rk))<tol
            end do
        end if
        call ut%test(ti)%check(name='preserved rational span',res=ok,expected=.true., &
            msg='An untouched rational span changed when another corner was rounded.',group='core_construction')
        ti = ti + 1

        ok=.true.
        do i=-1,1,2
            factor=scale(1.0_rk,i*maxexponent(1.0_rk)/4)
            scaled=points*factor
            call profile%define(k,scaled,degree=1)
            call rounded%fillet(profile,[2,3],0.5_rk*factor,detail,ends)
            ok=ok.and.rounded%err%ok
            if(rounded%err%ok)ok=ok.and.norm2(ends(:,1,1)/factor-[1.5_rk,0.0_rk,0.0_rk])<tol
        end do
        scaled=points+64.0_rk
        call profile%define(k,scaled,degree=1)
        call rejected%chamfer(profile,[2],epsilon(1.0_rk),detail)
        ok=ok.and..not.rejected%err%ok.and.index(detail,'precision')>0
        call ut%test(ti)%check(name='corner size and coordinate scales',res=ok,expected=.true., &
            msg='A resolvable corner failed or coincident trim points were accepted.',group='core_construction')
        ti = ti + 1
    end subroutine check_spatial_corners


    subroutine check_spatial_patterns(ut, ti)
        use forcad_core, only: pattern_t => pattern, transform, mirror_copy, linear_pattern, circular_pattern, pattern_step, &
            pattern_extent, pattern_full
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(pattern_t) :: p
        type(curve_t) :: seed,copy
        type(volume_t) :: solid,reflected
        real(rk),parameter :: tol=100*epsilon(1.0_rk),pi=acos(-1.0_rk),unit2(2,2)=reshape([1,0,0,1],[2,2])
        real(rk) :: t(3),step,theta,angle,v(3),want(3),size_measure
        real(rk) :: derivatives(4),jet(2,3,3,2),projective(2,3,3),before(2,3),values(3,7)
        integer :: i,j,sa,sb,signum
        type(transform) :: placement
        logical :: ready
        logical :: ok

        call seed%define(points=reshape([0.0_rk,2.0_rk,0.0_rk,1.0_rk],[2,2]),weights=[1.0_rk,2.0_rk])
        call seed%sample(5)
        p=pattern_t(mode=linear_pattern,copies=4,direction=[4.0_rk,8.0_rk,0.0_rk],spacing=pattern_extent)
        p%origin=scale(1.0_rk,digits(1.0_rk)+1)
        call p%placement(1,placement,ready,step)
        t=placement%offset
        ok=ready.and.all(t==[1,2,0]).and.step==0
        copy=seed
        call p%placement(4,placement,ready)
        call copy%transform(placement)
        ready=ready.and.copy%err%ok
        ok=ok.and.ready.and.copy%coordinate_count()==2
        if(ok)ok=all(copy%control_points(2)==[6,9]).and.all(copy%samples(1)==[4,8]).and. &
            all(copy%stored_weights()==seed%stored_weights())
        copy=seed
        call copy%transform(unit2,t(:2),p%origin(:2))
        if(ok)ok=all(copy%control_points(1)==[1,2])
        call ut%test(ti)%check(name='linear extent and distant frame origin',res=ok,expected=.true., &
            msg='A linear copy lost its translation, weights or planar samples.',group='core_construction')
        ti = ti + 1

        p=pattern_t(mode=mirror_copy,direction=[1.0_rk,0.0_rk,1.0_rk],origin=[2.0_rk,0.0_rk,1.0_rk])
        copy=seed
        call p%placement(1,placement,ready)
        call copy%transform(placement)
        ready=ready.and.copy%err%ok
        ok=ready.and.copy%coordinate_count()==3.and.size(copy%samples(1))==3
        if(ok)ok=norm2(copy%control_points(2)-[3,1,1])<tol.and.norm2(copy%samples(1)-[3,0,3])<tol
        call ut%test(ti)%check(name='tilted plane reflects and embeds planar curves',res=ok,expected=.true., &
            msg='The reflected control net or cached samples missed the mirror plane.',group='core_construction')
        ti = ti + 1

        call solid%box([2.0_rk,3.0_rk,4.0_rk],[2,2,2])
        reflected=solid
        call p%placement(1,placement,ready)
        call reflected%transform(placement)
        ready=ready.and.reflected%err%ok
        ok=ready
        if(ok)then
            v=solid%evaluate([0.7_rk,0.4_rk,0.8_rk])
            want=[3-v(3),v(2),3-v(1)]
            ok=norm2(reflected%evaluate([0.3_rk,0.6_rk,0.2_rk])-want)<tol
            call reflected%volume(size_measure,strict=.true.)
            ok=ok.and.abs(size_measure-24)<100*tol
        end if
        call ut%test(ti)%check(name='tilted volume mirror preserves volume orientation',res=ok,expected=.true., &
            msg='The reflected volume has changed shape or inverted orientation.',group='core_construction')
        ti = ti + 1

        sa=1
        sb=6
        derivatives=[1,2,3,4]
        before=reshape([1,2,3,4,5,6],[2,3])
        jet=0
        jet(:,:,2,2)=before
        projective(:,:,1)=before
        projective(:,:,2)=2*before
        projective(:,:,3)=3*before
        call p%join(3,sa,sb,derivatives,jet,projective)
        ok=sa==2.and.sb==5.and.all(derivatives==[1,-2,3,-4]).and.all(jet(:,:,2,2)==-before(2:1:-1,3:1:-1))
        ok=ok.and.all(projective(:,:,1)==before(2:1:-1,3:1:-1)).and.all(projective(:,:,2)==-2*before(2:1:-1,3:1:-1))
        ok=ok.and.all(projective(:,:,3)==3*before(2:1:-1,3:1:-1))
        call ut%test(ti)%check(name='reflected volume interface derivatives',res=ok,expected=.true., &
            msg='Reflected boundary sides or interface derivative coefficients are inconsistent.',group='core_construction')
        ti = ti + 1

        p=pattern_t(mode=circular_pattern,copies=7,direction=[1.0_rk,1.0_rk,0.0_rk], &
            origin=[2.0_rk,3.0_rk,5.0_rk],spacing=pattern_full)
        ok=.true.
        do signum=-1,1,2
            p%rotation=real(signum,rk)
            do i=1,p%copies
                call p%placement(i,placement,ready,step)
                theta=signum*i*pi/4
                v=placement%pivot+placement%linear(:,3)+placement%offset
                want=p%origin+[sin(theta)/sqrt(2.0_rk),-sin(theta)/sqrt(2.0_rk),cos(theta)]
                ok=ok.and.ready.and.abs(step-signum*pi/4)<tol.and.norm2(v-want)<tol
                ok=ok.and.norm2(v-(p%origin+[0,0,1]))>0.5_rk
                do j=1,i-1
                    ok=ok.and.norm2(v-values(:,j))>0.5_rk
                end do
                values(:,i)=v
            end do
        end do
        call ut%test(ti)%check(name='signed full circles on an inclined axis',res=ok,expected=.true., &
            msg='Full-circle spacing changed orientation or repeated a position.',group='core_construction')
        ti = ti + 1

        p%copies=3
        p%spacing=pattern_extent
        p%rotation=-pi/2
        call p%placement(3,placement,ready,step)
        ok=ready.and.step==-pi/6.and.abs(placement%linear(1,3)+1/sqrt(2.0_rk))<tol
        p%spacing=pattern_step
        p%direction=[0,0,1]
        p%rotation=-epsilon(1.0_rk)
        call p%placement(1,placement,ready)
        angle=p%rotation
        ok=ok.and.ready.and.abs(placement%linear(2,1)/angle-1)<tol
        p%direction=[1,1,0]
        call p%placement(1,placement,ready)
        ok=ok.and.ready.and.abs(4*(placement%linear(1,2)/angle)/angle-1)<tol
        p%rotation=2*pi/3
        call p%placement(3,placement,ready)
        ok=ok.and..not.ready
        call ut%test(ti)%check(name='angle precision, extent and coincident copies',res=ok,expected=.true., &
            msg='The requested angle lost precision or a coincident endpoint was accepted.',group='core_construction')
        ti = ti + 1
    end subroutine check_spatial_patterns

    subroutine check_pattern_diagnostics(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
        use forcad_core, only: pattern_t => pattern, transform, mirror_copy, linear_pattern, circular_pattern, pattern_full
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(pattern_t) :: p
        type(diagnostic) :: issue
        type(curve_t) :: line
        type(volume_t) :: solid
        type(surface_t) :: face
        real(rk),parameter :: big=huge(1.0_rk),tol=100*epsilon(1.0_rk)
        real(rk) :: nan
        real(rk),allocatable :: original(:,:)
        type(transform) :: placement
        logical :: ready
        logical :: ok

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        p=pattern_t(mode=mirror_copy,direction=[0,0,0])
        call p%placement(1,placement,ready,diagnostic=issue)
        ok=issue%has_error().and.issue%get_code()==1285.and.issue%get_category()=='construction'.and. &
            issue%get_location()=='pattern_placement'.and.len_trim(issue%get_message())>0.and.len_trim(issue%get_suggestion())>0
        call line%transform(placement)
        issue=line%err
        ok=ok.and.issue%get_code()==1293
        call line%err%reset()
        p%direction=[1,0,0]
        p%origin(1)=nan
        call p%placement(1,placement,ready,diagnostic=issue)
        ok=ok.and.issue%get_code()==1018.and.issue%get_location()=='transform'
        call ut%test(ti)%check(name='Mirror rejects missing normals and nonfinite pivots',res=ok,expected=.true., &
            msg='A mirror lost its diagnostic or reused a failed placement.',group='core_construction')
        ti = ti + 1

        p=pattern_t(mode=circular_pattern,copies=4,direction=[0,0,0],rotation=-2*acos(-1.0_rk)/3)
        call p%placement(1,placement,ready,diagnostic=issue)
        ok=issue%get_code()==1025.and.issue%get_location()=='axis_rotation'
        p%direction=[1,-1,2]
        call p%placement(3,placement,ready,diagnostic=issue)
        ok=ok.and.issue%get_code()==1291
        p%spacing=pattern_full
        call p%placement(3,placement,ready,diagnostic=issue)
        ok=ok.and.issue%ok.and.ready
        p%rotation=nan
        call p%placement(3,placement,ready,diagnostic=issue)
        ok=ok.and.issue%get_code()==1019
        call ut%test(ti)%check(name='Correct a repeated circular copy using full spacing',res=ok,expected=.true., &
            msg='A failed circular request lost its cause or prevented retry.',group='core_construction')
        ti = ti + 1

        p=pattern_t(mode=linear_pattern,copies=3,direction=[big,0.0_rk,0.0_rk])
        call p%placement(2,placement,ready,diagnostic=issue)
        ok=issue%get_code()==1288
        p%direction=p%displacement([big,0.0_rk,big],-sqrt(2.0_rk))
        call p%placement(2,placement,ready,diagnostic=issue)
        ok=ok.and.issue%ok.and.norm2(placement%offset+[2,0,2])<tol
        call ut%test(ti)%check(name='Signed displacement along a large axis',res=ok,expected=.true., &
            msg='A representable direction overflowed or the step overflow was missed.',group='core_construction')
        ti = ti + 1

        call solid%box([2.0_rk,3.0_rk,4.0_rk],[2,2,2])
        face=solid%slice(3,0.0_rk)
        call line%define(points=reshape([0.0_rk,2.0_rk,0.0_rk,1.0_rk],[2,2]))
        call line%sample(5)
        p%direction=[1,2,0]
        call p%placement(2,placement,ready,diagnostic=issue)
        call line%transform(placement)
        issue=line%err
        ok=issue%ok.and.size(line%samples(1))==2.and.all(line%samples(1)==[2,4])
        call solid%transform(placement)
        issue=solid%err
        ok=ok.and.issue%ok.and.all(solid%control_points(1)==[2,4,0])
        call face%transform(placement)
        issue=face%err
        ok=ok.and.issue%ok.and.all(face%control_points(1)==[2,4,0])
        call line%transform(placement)
        issue=line%err
        ok=ok.and.issue%ok.and.all(line%control_points(1)==[4,8])
        call ut%test(ti)%check(name='Reuse one placement across embedded curves, solids and surfaces',res=ok,expected=.true., &
            msg='A previous member changed the next embedding or cached samples.',group='core_construction')
        ti = ti + 1

        call solid%transform(offset=[-big/2,0.0_rk,0.0_rk])
        original=solid%control_points()
        p=pattern_t(mode=mirror_copy,origin=[big*0.375_rk,0.0_rk,0.0_rk])
        call p%placement(1,placement,ready)
        call solid%transform(placement)
        issue=solid%err
        ok=issue%get_code()==1021.and.len_trim(issue%get_message())>0.and..not.solid%err%ok.and. &
            all(solid%control_points()==original)
        call ut%test(ti)%check(name='Overflow does not reverse a mirrored volume',res=ok,expected=.true., &
            msg='A failed placement changed the source control ordering.',group='core_construction')
        ti = ti + 1

        call line%define(points=reshape([0.0_rk,2.0_rk,0.0_rk,1.0_rk],[2,2]),weights=[0.0_rk,2.0_rk])
        call p%placement(1,placement,ready)
        call line%transform(placement)
        issue=line%err
        ok=issue%get_code()==1003.and.issue%get_location()==line%err%get_location().and.len_trim(line%err%get_message())>0
        call ut%test(ti)%check(name='Pattern preserves the original control weight failure',res=ok,expected=.true., &
            msg='A generic pattern failure replaced the source diagnostic.',group='core_construction')
        ti = ti + 1
    end subroutine check_pattern_diagnostics

    subroutine run_construction_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_sweep_coordinates(ut, ti)
        call check_rational_extrusion(ut, ti)
        call check_revolution(ut, ti)
        call check_rational_sweep(ut, ti)
        call check_loft_interpolation(ut, ti)
        call check_periodic_directions(ut, ti)
        call check_polynomial_profiles(ut, ti)
        call check_rejected_profiles(ut, ti)
        call check_loft_validation(ut, ti)
        call check_small_domain_loft_knot(ut, ti)
        call check_general_construction(ut, ti)
        call check_profile_errors(ut, ti)
        call check_spatial_corners(ut, ti)
        call check_spatial_patterns(ut, ti)
        call check_pattern_diagnostics(ut, ti)
        call check_profile_frames(ut, ti)

    end subroutine run_construction_tests

end module test_core_construction
