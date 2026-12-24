module forcad_test_nurbs_construction

    use forcad_nurbs_construction, only: extrude, revolve, sweep, loft, loft_matched, sweep_follow, fillet_corner, chamfer_corner
    use forcad_nurbs_construction, only: fillet_corners_checked, chamfer_corners_checked, corner_candidates
    use forcad_kinds, only: rk
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume
    use forunittest, only: unit_tests

    implicit none

    private
    public :: run_nurbs_construction_tests

contains

    subroutine forcad_nurbs_construction_0001(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        call curve%err%print()
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve extrusion diagnostic",&
            res      = surface%err%ok,&
            expected = .true.,&
            msg      = "Valid curve extrusion returned an error.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0001


    subroutine forcad_nurbs_construction_0002(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        call curve%err%print()
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve extrusion degree",&
            res      = surface%get_degree(),&
            expected = [2,1],&
            msg      = "Curve extrusion did not preserve the source degree.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0002


    subroutine forcad_nurbs_construction_0003(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call curve%err%print()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve extrusion control shape",&
            res      = surface%get_nc(),&
            expected = [4,2],&
            msg      = "Curve extrusion produced the wrong control-net shape.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0003


    subroutine forcad_nurbs_construction_0004(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call curve%err%print()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve extrusion knot",&
            res      = surface%get_knot(1),&
            expected = geometry_knot,&
            tol      = geometry_tol,&
            msg      = "Curve extrusion changed the source knot vector.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0004


    subroutine forcad_nurbs_construction_0005(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call curve%err%print()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve extrusion weights",&
            res      = surface%get_Wc(),&
            expected = [geometry_Wc,geometry_Wc],&
            tol      = geometry_tol,&
            msg      = "Curve extrusion did not preserve rational weights.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0005


    subroutine forcad_nurbs_construction_0006(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        real(rk), allocatable :: curve_point(:)
        real(rk), allocatable :: surface_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])

        curve_point = curve%cmp_Xg(0.37_rk)
        surface_point = surface%cmp_Xg([0.37_rk,0.40_rk])
        call curve%err%print()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve extrusion geometry",&
            res      = surface_point,&
            expected = [curve_point,0.8_rk],&
            tol      = geometry_tol,&
            msg      = "Extruded surface does not equal curve plus the linear extrusion.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0006


    subroutine forcad_nurbs_construction_0007(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        real(rk), allocatable :: curve_point(:)
        real(rk), allocatable :: surface_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])

        curve_point = curve%cmp_Xg(0.37_rk)
        surface_point = surface%cmp_Xg([0.37_rk,0.40_rk])

        volume = extrude(surface, [0.5_rk,-0.25_rk,1.0_rk])
        call curve%err%print()
        call surface%err%print()
        call volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface extrusion degree",&
            res      = volume%get_degree(),&
            expected = [2,1,1],&
            msg      = "Surface extrusion did not preserve source degrees.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0007


    subroutine forcad_nurbs_construction_0008(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        real(rk), allocatable :: curve_point(:)
        real(rk), allocatable :: surface_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])

        curve_point = curve%cmp_Xg(0.37_rk)
        surface_point = surface%cmp_Xg([0.37_rk,0.40_rk])

        volume = extrude(surface, [0.5_rk,-0.25_rk,1.0_rk])
        call curve%err%print()
        call surface%err%print()
        call volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface extrusion rationality",&
            res      = volume%is_rational(),&
            expected = .true.,&
            msg      = "Surface extrusion lost rational weights.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0008


    subroutine forcad_nurbs_construction_0009(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        real(rk), allocatable :: curve_point(:), surface_point(:), volume_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])

        curve_point = curve%cmp_Xg(0.37_rk)
        surface_point = surface%cmp_Xg([0.37_rk,0.40_rk])

        volume = extrude(surface, [0.5_rk,-0.25_rk,1.0_rk])
        surface_point = surface%cmp_Xg([0.63_rk,0.25_rk])
        volume_point = volume%cmp_Xg([0.63_rk,0.25_rk,0.60_rk])
        call curve%err%print()
        call surface%err%print()
        call volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface extrusion geometry",&
            res      = volume_point,&
            expected = surface_point + 0.60_rk*[0.5_rk,-0.25_rk,1.0_rk],&
            tol      = geometry_tol,&
            msg      = "Surface extrusion geometry is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0009


    subroutine forcad_nurbs_construction_0010(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface, invalid_surface
        type(nurbs_volume) :: volume
        real(rk), allocatable :: curve_point(:), surface_point(:), volume_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])

        curve_point = curve%cmp_Xg(0.37_rk)
        surface_point = surface%cmp_Xg([0.37_rk,0.40_rk])

        volume = extrude(surface, [0.5_rk,-0.25_rk,1.0_rk])
        surface_point = surface%cmp_Xg([0.63_rk,0.25_rk])
        volume_point = volume%cmp_Xg([0.63_rk,0.25_rk,0.60_rk])

        invalid_surface = extrude(curve, [0.0_rk,0.0_rk,0.0_rk])
        call curve%err%print()
        call surface%err%print()
        call invalid_surface%err%print()
        call volume%err%print()

        call ut%test(ti)%check(&
            name     = "zero extrusion diagnostic",&
            res      = invalid_surface%err%ok,&
            expected = .false.,&
            msg      = "A zero extrusion vector must return a recoverable diagnostic.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0010


    subroutine forcad_nurbs_construction_0011(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: revolved_surface

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        call axis_curve%err%print()
        call revolved_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve revolution diagnostic",&
            res      = revolved_surface%err%ok,&
            expected = .true.,&
            msg      = "Valid curve revolution returned an error.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0011


    subroutine forcad_nurbs_construction_0012(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: revolved_surface

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        call axis_curve%err%print()
        call revolved_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve revolution degree",&
            res      = revolved_surface%get_degree(),&
            expected = [1,2],&
            msg      = "Curve revolution did not preserve the profile degree.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0012


    subroutine forcad_nurbs_construction_0013(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: revolved_surface

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        call axis_curve%err%print()
        call revolved_surface%err%print()

        call ut%test(ti)%check(&
            name     = "full revolution control shape",&
            res      = revolved_surface%get_nc(),&
            expected = [2,9],&
            msg      = "Full revolution must use four exact quadratic arc segments.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0013


    subroutine forcad_nurbs_construction_0014(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: revolved_surface

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        call axis_curve%err%print()
        call revolved_surface%err%print()

        call ut%test(ti)%check(&
            name     = "full revolution rationality",&
            res      = revolved_surface%is_rational(),&
            expected = .true.,&
            msg      = "Exact circular revolution must retain rational arc weights.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0014


    subroutine forcad_nurbs_construction_0015(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: revolved_surface
        real(rk), allocatable :: surface_point(:)

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.25_rk])
        call axis_curve%err%print()
        call revolved_surface%err%print()

        call ut%test(ti)%check(&
            name     = "quarter revolution geometry",&
            res      = surface_point,&
            expected = [0.0_rk,2.0_rk,-0.5_rk],&
            tol      = geometry_tol,&
            msg      = "A quarter revolution did not produce the exact circular point.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0015


    subroutine forcad_nurbs_construction_0016(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: revolved_surface
        real(rk), allocatable :: surface_point(:)

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.25_rk])
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.125_rk])
        call axis_curve%err%print()
        call revolved_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mid-arc revolution geometry",&
            res      = surface_point,&
            expected = [sqrt(2.0_rk),sqrt(2.0_rk),-0.5_rk],&
            tol      = geometry_tol,&
            msg      = "The rational quadratic arc is not exact at 45 degrees.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0016


    subroutine forcad_nurbs_construction_0017(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: radial_surface
        type(nurbs_surface) :: revolved_surface
        type(nurbs_volume) :: revolved_volume
        real(rk), allocatable :: surface_point(:), volume_point(:)

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.25_rk])
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.125_rk])

        radial_surface = extrude(axis_curve, [1.0_rk,0.0_rk,0.0_rk])
        revolved_volume = revolve(&
            surface        = radial_surface,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = geometry_pi)
        volume_point = revolved_volume%cmp_Xg([0.25_rk,0.40_rk,0.50_rk])
        call axis_curve%err%print()
        call radial_surface%err%print()
        call revolved_surface%err%print()
        call revolved_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface revolution geometry",&
            res      = volume_point,&
            expected = [0.0_rk,2.4_rk,-0.5_rk],&
            tol      = geometry_tol,&
            msg      = "Surface revolution geometry is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0017


    subroutine forcad_nurbs_construction_0018(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: radial_surface, revolved_surface, invalid_surface
        type(nurbs_volume) :: revolved_volume
        real(rk), allocatable :: surface_point(:), volume_point(:)

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.25_rk])
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.125_rk])

        radial_surface = extrude(axis_curve, [1.0_rk,0.0_rk,0.0_rk])
        revolved_volume = revolve(&
            surface        = radial_surface,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = geometry_pi)
        volume_point = revolved_volume%cmp_Xg([0.25_rk,0.40_rk,0.50_rk])

        invalid_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,0.0_rk],&
            angle          = geometry_pi)
        call axis_curve%err%print()
        call radial_surface%err%print()
        call revolved_surface%err%print()
        call invalid_surface%err%print()
        call revolved_volume%err%print()

        call ut%test(ti)%check(&
            name     = "zero revolution axis diagnostic",&
            res      = invalid_surface%err%ok,&
            expected = .false.,&
            msg      = "A zero revolution axis must return a recoverable diagnostic.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0018


    subroutine forcad_nurbs_construction_0019(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve
        type(nurbs_surface) :: radial_surface, revolved_surface, invalid_surface
        type(nurbs_volume) :: revolved_volume
        real(rk), allocatable :: surface_point(:), volume_point(:)

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 2.0_rk*geometry_pi)
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.25_rk])
        surface_point = revolved_surface%cmp_Xg([0.25_rk,0.125_rk])

        radial_surface = extrude(axis_curve, [1.0_rk,0.0_rk,0.0_rk])
        revolved_volume = revolve(&
            surface        = radial_surface,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = geometry_pi)
        volume_point = revolved_volume%cmp_Xg([0.25_rk,0.40_rk,0.50_rk])

        invalid_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,0.0_rk],&
            angle          = geometry_pi)

        revolved_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,huge(1.0_rk)],&
            angle          = 0.5_rk*geometry_pi)
        surface_point = revolved_surface%cmp_Xg([0.25_rk,1.0_rk])
        call axis_curve%err%print()
        call radial_surface%err%print()
        call revolved_surface%err%print()
        call invalid_surface%err%print()
        call revolved_volume%err%print()

        call ut%test(ti)%check(&
            name     = "scaled revolution axis",&
            res      = surface_point,&
            expected = [0.0_rk,2.0_rk,-0.5_rk],&
            tol      = geometry_tol,&
            msg      = "Scaled revolution axis is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0019


    subroutine forcad_nurbs_construction_0020(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_spine_Xc(4,3) = reshape([&
            0.0_rk,0.4_rk,1.0_rk,1.5_rk,0.0_rk,-0.5_rk,0.5_rk,0.0_rk,&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,3])
        real(rk), parameter :: geometry_spine_Wc(4) = [1.0_rk,1.2_rk,0.8_rk,1.0_rk]
        type(nurbs_curve) :: curve, spine
        type(nurbs_surface) :: surface
        type(nurbs_surface) :: swept_surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call spine%set(&
            knot   = geometry_knot,&
            Xc     = geometry_spine_Xc,&
            Wc     = geometry_spine_Wc,&
            degree = 2)
        swept_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        call curve%err%print()
        call spine%err%print()
        call surface%err%print()
        call swept_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve sweep diagnostic",&
            res      = swept_surface%err%ok,&
            expected = .true.,&
            msg      = "Valid curve sweep returned an error.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0020


    subroutine forcad_nurbs_construction_0021(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_spine_Xc(4,3) = reshape([&
            0.0_rk,0.4_rk,1.0_rk,1.5_rk,0.0_rk,-0.5_rk,0.5_rk,0.0_rk,&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,3])
        real(rk), parameter :: geometry_spine_Wc(4) = [1.0_rk,1.2_rk,0.8_rk,1.0_rk]
        type(nurbs_curve) :: curve, spine
        type(nurbs_surface) :: surface
        type(nurbs_surface) :: swept_surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call spine%set(&
            knot   = geometry_knot,&
            Xc     = geometry_spine_Xc,&
            Wc     = geometry_spine_Wc,&
            degree = 2)
        swept_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        call curve%err%print()
        call spine%err%print()
        call surface%err%print()
        call swept_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve sweep degree",&
            res      = swept_surface%get_degree(),&
            expected = [2,2],&
            msg      = "Curve sweep did not preserve profile and spine degrees.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0021


    subroutine forcad_nurbs_construction_0022(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_spine_Xc(4,3) = reshape([&
            0.0_rk,0.4_rk,1.0_rk,1.5_rk,0.0_rk,-0.5_rk,0.5_rk,0.0_rk,&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,3])
        real(rk), parameter :: geometry_spine_Wc(4) = [1.0_rk,1.2_rk,0.8_rk,1.0_rk]
        type(nurbs_curve) :: curve, spine
        type(nurbs_surface) :: surface
        type(nurbs_surface) :: swept_surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call spine%set(&
            knot   = geometry_knot,&
            Xc     = geometry_spine_Xc,&
            Wc     = geometry_spine_Wc,&
            degree = 2)
        swept_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        call curve%err%print()
        call spine%err%print()
        call surface%err%print()
        call swept_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve sweep control shape",&
            res      = swept_surface%get_nc(),&
            expected = [4,4],&
            msg      = "Curve sweep produced the wrong tensor-product control shape.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0022


    subroutine forcad_nurbs_construction_0023(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_spine_Xc(4,3) = reshape([&
            0.0_rk,0.4_rk,1.0_rk,1.5_rk,0.0_rk,-0.5_rk,0.5_rk,0.0_rk,&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,3])
        real(rk), parameter :: geometry_spine_Wc(4) = [1.0_rk,1.2_rk,0.8_rk,1.0_rk]
        type(nurbs_curve) :: curve, spine
        type(nurbs_surface) :: surface
        type(nurbs_surface) :: swept_surface

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call spine%set(&
            knot   = geometry_knot,&
            Xc     = geometry_spine_Xc,&
            Wc     = geometry_spine_Wc,&
            degree = 2)
        swept_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        call curve%err%print()
        call spine%err%print()
        call surface%err%print()
        call swept_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve sweep rationality",&
            res      = swept_surface%is_rational(),&
            expected = .true.,&
            msg      = "Curve sweep lost the rational product weights.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0023


    subroutine forcad_nurbs_construction_0024(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_spine_Xc(4,3) = reshape([&
            0.0_rk,0.4_rk,1.0_rk,1.5_rk,0.0_rk,-0.5_rk,0.5_rk,0.0_rk,&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,3])
        real(rk), parameter :: geometry_spine_Wc(4) = [1.0_rk,1.2_rk,0.8_rk,1.0_rk]
        type(nurbs_curve) :: curve, spine
        type(nurbs_surface) :: surface
        type(nurbs_surface) :: swept_surface
        real(rk), allocatable :: curve_point(:)
        real(rk), allocatable :: spine_point(:)
        real(rk), allocatable :: surface_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call spine%set(&
            knot   = geometry_knot,&
            Xc     = geometry_spine_Xc,&
            Wc     = geometry_spine_Wc,&
            degree = 2)
        swept_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        curve_point = curve%cmp_Xg(0.31_rk)
        spine_point = spine%cmp_Xg(0.67_rk)
        surface_point = swept_surface%cmp_Xg([0.31_rk,0.67_rk])
        call curve%err%print()
        call spine%err%print()
        call surface%err%print()
        call swept_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve sweep exact geometry",&
            res      = surface_point,&
            expected = [curve_point(1)+spine_point(1),curve_point(2)+spine_point(2),spine_point(3)],&
            tol      = geometry_tol,&
            msg      = "Curve sweep exact geometry is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0024


    subroutine forcad_nurbs_construction_0025(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_spine_Xc(4,3) = reshape([&
            0.0_rk,0.4_rk,1.0_rk,1.5_rk,0.0_rk,-0.5_rk,0.5_rk,0.0_rk,&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,3])
        real(rk), parameter :: geometry_spine_Wc(4) = [1.0_rk,1.2_rk,0.8_rk,1.0_rk]
        type(nurbs_curve) :: curve, spine
        type(nurbs_surface) :: surface
        type(nurbs_surface) :: swept_surface
        type(nurbs_volume) :: swept_volume
        real(rk), allocatable :: curve_point(:)
        real(rk), allocatable :: spine_point(:)
        real(rk), allocatable :: surface_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call spine%set(&
            knot   = geometry_knot,&
            Xc     = geometry_spine_Xc,&
            Wc     = geometry_spine_Wc,&
            degree = 2)
        swept_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        curve_point = curve%cmp_Xg(0.31_rk)
        spine_point = spine%cmp_Xg(0.67_rk)
        surface_point = swept_surface%cmp_Xg([0.31_rk,0.67_rk])

        swept_volume = sweep(&
            profile = surface,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        call curve%err%print()
        call spine%err%print()
        call surface%err%print()
        call swept_surface%err%print()
        call swept_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface sweep degree",&
            res      = swept_volume%get_degree(),&
            expected = [2,1,2],&
            msg      = "Surface sweep did not preserve profile and spine degrees.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0025


    subroutine forcad_nurbs_construction_0026(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_spine_Xc(4,3) = reshape([&
            0.0_rk,0.4_rk,1.0_rk,1.5_rk,0.0_rk,-0.5_rk,0.5_rk,0.0_rk,&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,3])
        real(rk), parameter :: geometry_spine_Wc(4) = [1.0_rk,1.2_rk,0.8_rk,1.0_rk]
        type(nurbs_curve) :: curve, spine
        type(nurbs_surface) :: surface
        type(nurbs_surface) :: swept_surface
        type(nurbs_volume) :: swept_volume
        real(rk), allocatable :: curve_point(:), spine_point(:), surface_point(:), volume_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call spine%set(&
            knot   = geometry_knot,&
            Xc     = geometry_spine_Xc,&
            Wc     = geometry_spine_Wc,&
            degree = 2)
        swept_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        curve_point = curve%cmp_Xg(0.31_rk)
        spine_point = spine%cmp_Xg(0.67_rk)
        surface_point = swept_surface%cmp_Xg([0.31_rk,0.67_rk])

        swept_volume = sweep(&
            profile = surface,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        surface_point = surface%cmp_Xg([0.42_rk,0.36_rk])
        spine_point = spine%cmp_Xg(0.58_rk)
        volume_point = swept_volume%cmp_Xg([0.42_rk,0.36_rk,0.58_rk])
        call curve%err%print()
        call spine%err%print()
        call surface%err%print()
        call swept_surface%err%print()
        call swept_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface sweep exact geometry",&
            res      = volume_point,&
            expected = surface_point + spine_point,&
            tol      = geometry_tol,&
            msg      = "Surface sweep exact geometry is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0026


    subroutine forcad_nurbs_construction_0027(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_spine_Xc(4,3) = reshape([&
            0.0_rk,0.4_rk,1.0_rk,1.5_rk,0.0_rk,-0.5_rk,0.5_rk,0.0_rk,&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,3])
        real(rk), parameter :: geometry_spine_Wc(4) = [1.0_rk,1.2_rk,0.8_rk,1.0_rk]
        type(nurbs_curve) :: curve, spine
        type(nurbs_surface) :: surface, swept_surface, invalid_surface
        type(nurbs_volume) :: swept_volume
        real(rk), allocatable :: curve_point(:), spine_point(:), surface_point(:), volume_point(:)

        call curve%set(&
            knot   = geometry_knot,&
            Xc     = geometry_Xc,&
            Wc     = geometry_Wc,&
            degree = 2)
        surface = extrude(curve, [0.0_rk,0.0_rk,2.0_rk])
        call spine%set(&
            knot   = geometry_knot,&
            Xc     = geometry_spine_Xc,&
            Wc     = geometry_spine_Wc,&
            degree = 2)
        swept_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        curve_point = curve%cmp_Xg(0.31_rk)
        spine_point = spine%cmp_Xg(0.67_rk)
        surface_point = swept_surface%cmp_Xg([0.31_rk,0.67_rk])

        swept_volume = sweep(&
            profile = surface,&
            spine   = spine,&
            origin  = [0.0_rk,0.0_rk,0.0_rk])
        surface_point = surface%cmp_Xg([0.42_rk,0.36_rk])
        spine_point = spine%cmp_Xg(0.58_rk)
        volume_point = swept_volume%cmp_Xg([0.42_rk,0.36_rk,0.58_rk])

        invalid_surface = sweep(&
            profile = curve,&
            spine   = spine,&
            origin  = [real(rk) ::])
        call curve%err%print()
        call spine%err%print()
        call surface%err%print()
        call swept_surface%err%print()
        call invalid_surface%err%print()
        call swept_volume%err%print()

        call ut%test(ti)%check(&
            name     = "sweep origin diagnostic",&
            res      = invalid_surface%err%ok,&
            expected = .false.,&
            msg      = "An empty sweep origin must return a recoverable diagnostic.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0027


    subroutine forcad_nurbs_construction_0028(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: lofted_surface
        real(rk) :: section_Xc(4,3)
        real(rk) :: xi
        integer :: section

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call lofted_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft diagnostic",&
            res      = lofted_surface%err%ok,&
            expected = .true.,&
            msg      = "Valid compatible curve loft returned an error.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0028


    subroutine forcad_nurbs_construction_0029(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: lofted_surface
        real(rk) :: section_Xc(4,3)
        real(rk) :: xi
        integer :: section

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call lofted_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft degree",&
            res      = lofted_surface%get_degree(),&
            expected = [2,3],&
            msg      = "Curve loft degree is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0029


    subroutine forcad_nurbs_construction_0030(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: lofted_surface
        real(rk) :: section_Xc(4,3)
        real(rk) :: xi
        integer :: section

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call lofted_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft control shape",&
            res      = lofted_surface%get_nc(),&
            expected = [4,4],&
            msg      = "Curve loft produced the wrong tensor-product control shape.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0030


    subroutine forcad_nurbs_construction_0031(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: lofted_surface
        real(rk) :: section_Xc(4,3)
        real(rk) :: xi
        integer :: section

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call lofted_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft rationality",&
            res      = lofted_surface%is_rational(),&
            expected = .true.,&
            msg      = "Curve loft lost rational section weights.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0031


    subroutine forcad_nurbs_construction_0032(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: lofted_surface
        real(rk), allocatable :: curve_point(:)
        real(rk), allocatable :: surface_point(:)
        real(rk) :: section_Xc(4,3), loft_error, xi
        integer :: section, sample

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        loft_error = 0.0_rk
        do section = 1, size(curve_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                curve_point = curve_sections(section)%cmp_Xg(xi)
                surface_point = lofted_surface%cmp_Xg([xi,geometry_loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(surface_point-curve_point)))
            end do
        end do
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call lofted_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft section interpolation",&
            res      = loft_error,&
            expected = 0.0_rk,&
            tol      = geometry_tol,&
            msg      = "Curve loft does not interpolate every supplied rational section.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0032


    subroutine forcad_nurbs_construction_0033(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        real(rk), parameter :: loft_parameters(3) = [0.0_rk,0.40_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: lofted_surface
        type(nurbs_surface) :: surface_sections(3)
        type(nurbs_volume) :: lofted_volume
        real(rk), allocatable :: curve_point(:)
        real(rk), allocatable :: surface_point(:)
        real(rk) :: section_Xc(4,3), loft_error, xi
        integer :: section, sample

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        loft_error = 0.0_rk
        do section = 1, size(curve_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                curve_point = curve_sections(section)%cmp_Xg(xi)
                surface_point = lofted_surface%cmp_Xg([xi,geometry_loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(surface_point-curve_point)))
            end do
        end do

        do section = 1, size(surface_sections)
            surface_sections(section) = extrude(&
                curve  = curve_sections(section),&
                vector = [0.10_rk*real(section-2,rk),0.15_rk,0.75_rk+0.10_rk*real(section,rk)])
        end do
        lofted_volume = loft(&
            sections   = surface_sections,&
            parameters = loft_parameters,&
            degree     = 2)
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call lofted_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call lofted_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface loft diagnostic",&
            res      = lofted_volume%err%ok,&
            expected = .true.,&
            msg      = "Valid compatible surface loft returned an error.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0033


    subroutine forcad_nurbs_construction_0034(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        real(rk), parameter :: loft_parameters(3) = [0.0_rk,0.40_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: lofted_surface
        type(nurbs_surface) :: surface_sections(3)
        type(nurbs_volume) :: lofted_volume
        real(rk), allocatable :: curve_point(:)
        real(rk), allocatable :: surface_point(:)
        real(rk) :: section_Xc(4,3), loft_error, xi
        integer :: section, sample

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        loft_error = 0.0_rk
        do section = 1, size(curve_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                curve_point = curve_sections(section)%cmp_Xg(xi)
                surface_point = lofted_surface%cmp_Xg([xi,geometry_loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(surface_point-curve_point)))
            end do
        end do

        do section = 1, size(surface_sections)
            surface_sections(section) = extrude(&
                curve  = curve_sections(section),&
                vector = [0.10_rk*real(section-2,rk),0.15_rk,0.75_rk+0.10_rk*real(section,rk)])
        end do
        lofted_volume = loft(&
            sections   = surface_sections,&
            parameters = loft_parameters,&
            degree     = 2)
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call lofted_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call lofted_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface loft degree",&
            res      = lofted_volume%get_degree(),&
            expected = [2,1,2],&
            msg      = "Surface loft degree is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0034


    subroutine forcad_nurbs_construction_0035(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_tol = 1.0e3_rk*epsilon(1.0_rk)
        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        real(rk), parameter :: loft_parameters(3) = [0.0_rk,0.40_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: lofted_surface
        type(nurbs_surface) :: surface_sections(3)
        type(nurbs_volume) :: lofted_volume
        real(rk), allocatable :: curve_point(:), surface_point(:), volume_point(:)
        real(rk) :: section_Xc(4,3), loft_error, xi
        integer :: section, sample

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        loft_error = 0.0_rk
        do section = 1, size(curve_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                curve_point = curve_sections(section)%cmp_Xg(xi)
                surface_point = lofted_surface%cmp_Xg([xi,geometry_loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(surface_point-curve_point)))
            end do
        end do

        do section = 1, size(surface_sections)
            surface_sections(section) = extrude(&
                curve  = curve_sections(section),&
                vector = [0.10_rk*real(section-2,rk),0.15_rk,0.75_rk+0.10_rk*real(section,rk)])
        end do
        lofted_volume = loft(&
            sections   = surface_sections,&
            parameters = loft_parameters,&
            degree     = 2)
        loft_error = 0.0_rk
        do section = 1, size(surface_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                surface_point = surface_sections(section)%cmp_Xg([xi,1.0_rk-xi])
                volume_point = lofted_volume%cmp_Xg(&
                    [xi,1.0_rk-xi,loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(volume_point-surface_point)))
            end do
        end do
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call lofted_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call lofted_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface loft section interpolation",&
            res      = loft_error,&
            expected = 0.0_rk,&
            tol      = geometry_tol,&
            msg      = "Surface loft section interpolation is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0035


    subroutine forcad_nurbs_construction_0036(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        real(rk), parameter :: loft_parameters(3) = [0.0_rk,0.40_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: invalid_surface, lofted_surface, surface_sections(3)
        type(nurbs_volume) :: lofted_volume
        real(rk), allocatable :: curve_point(:), surface_point(:), volume_point(:)
        real(rk) :: section_Xc(4,3), loft_error, xi
        integer :: section, sample

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        loft_error = 0.0_rk
        do section = 1, size(curve_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                curve_point = curve_sections(section)%cmp_Xg(xi)
                surface_point = lofted_surface%cmp_Xg([xi,geometry_loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(surface_point-curve_point)))
            end do
        end do

        do section = 1, size(surface_sections)
            surface_sections(section) = extrude(&
                curve  = curve_sections(section),&
                vector = [0.10_rk*real(section-2,rk),0.15_rk,0.75_rk+0.10_rk*real(section,rk)])
        end do
        lofted_volume = loft(&
            sections   = surface_sections,&
            parameters = loft_parameters,&
            degree     = 2)
        loft_error = 0.0_rk
        do section = 1, size(surface_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                surface_point = surface_sections(section)%cmp_Xg([xi,1.0_rk-xi])
                volume_point = lofted_volume%cmp_Xg(&
                    [xi,1.0_rk-xi,loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(volume_point-surface_point)))
            end do
        end do

        invalid_surface = loft(&
            sections = [curve_sections(1),axis_curve],&
            degree   = 1)
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call invalid_surface%err%print()
        call lofted_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call lofted_volume%err%print()

        call ut%test(ti)%check(&
            name     = "incompatible loft section diagnostic",&
            res      = invalid_surface%err%ok,&
            expected = .false.,&
            msg      = "Incompatible loft section diagnostic is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0036


    subroutine forcad_nurbs_construction_0037(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,-0.5_rk,0.0_rk], [4,2])
        real(rk), parameter :: geometry_Wc(4) = [1.0_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        real(rk), parameter :: geometry_loft_parameters(4) = [0.0_rk,0.18_rk,0.64_rk,1.0_rk]
        real(rk), parameter :: loft_parameters(3) = [0.0_rk,0.40_rk,1.0_rk]
        type(nurbs_curve) :: axis_curve, curve_sections(4)
        type(nurbs_surface) :: invalid_surface, lofted_surface, surface_sections(3)
        type(nurbs_volume) :: lofted_volume
        real(rk), allocatable :: curve_point(:), surface_point(:), volume_point(:)
        real(rk) :: section_Xc(4,3), loft_error, xi
        integer :: section, sample

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        do section = 1, size(curve_sections)
            xi = real(section-1,rk)/real(size(curve_sections)-1,rk)
            section_Xc(:,1) = (1.0_rk+0.12_rk*xi)*geometry_Xc(:,1) + 0.20_rk*xi
            section_Xc(:,2) = geometry_Xc(:,2) + 0.45_rk*sin(geometry_pi*xi)*[0.0_rk,1.0_rk,1.0_rk,0.0_rk]
            section_Xc(:,3) = 3.0_rk*xi + 0.15_rk*xi*geometry_Xc(:,1)
            call curve_sections(section)%set(&
                knot   = geometry_knot,&
                Xc     = section_Xc,&
                Wc     = geometry_Wc,&
                degree = 2)
        end do
        lofted_surface = loft(&
            sections   = curve_sections,&
            parameters = geometry_loft_parameters,&
            degree     = 3)
        loft_error = 0.0_rk
        do section = 1, size(curve_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                curve_point = curve_sections(section)%cmp_Xg(xi)
                surface_point = lofted_surface%cmp_Xg([xi,geometry_loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(surface_point-curve_point)))
            end do
        end do

        do section = 1, size(surface_sections)
            surface_sections(section) = extrude(&
                curve  = curve_sections(section),&
                vector = [0.10_rk*real(section-2,rk),0.15_rk,0.75_rk+0.10_rk*real(section,rk)])
        end do
        lofted_volume = loft(&
            sections   = surface_sections,&
            parameters = loft_parameters,&
            degree     = 2)
        loft_error = 0.0_rk
        do section = 1, size(surface_sections)
            do sample = 1, 3
                xi = real(2*sample-1,rk)/6.0_rk
                surface_point = surface_sections(section)%cmp_Xg([xi,1.0_rk-xi])
                volume_point = lofted_volume%cmp_Xg(&
                    [xi,1.0_rk-xi,loft_parameters(section)])
                loft_error = max(loft_error,maxval(abs(volume_point-surface_point)))
            end do
        end do

        invalid_surface = loft(&
            sections = [curve_sections(1),axis_curve],&
            degree   = 1)
        invalid_surface = loft(&
            sections   = curve_sections,&
            parameters = [0.0_rk,0.5_rk,0.4_rk,1.0_rk],&
            degree     = 2)
        call axis_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call invalid_surface%err%print()
        call lofted_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call lofted_volume%err%print()

        call ut%test(ti)%check(&
            name     = "loft parameter diagnostic",&
            res      = invalid_surface%err%ok,&
            expected = .false.,&
            msg      = "Loft parameter diagnostic is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0037


    subroutine forcad_nurbs_construction_0038(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_curve) :: periodic_curve
        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), periodic_Xc(6,3), periodic_Wc(6)

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        periodic_Xc(1,:) = [ 1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(2,:) = [ 0.0_rk, 1.0_rk, 0.0_rk]
        periodic_Xc(3,:) = [-1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(4,:) = [ 0.0_rk,-1.0_rk, 0.0_rk]
        periodic_Xc(5,:) = periodic_Xc(1,:)
        periodic_Xc(6,:) = periodic_Xc(2,:)
        periodic_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        call periodic_curve%set(&
            knot           = periodic_knot,&
            Xc             = periodic_Xc,&
            Wc             = periodic_Wc,&
            degree         = 2,&
            wrap_parameters = .true.)

        periodic_surface = extrude(periodic_curve, [0.0_rk,0.0_rk,1.0_rk])
        call periodic_curve%err%print()
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "curve extrusion periodic directions",&
            res      = [periodic_surface%get_parameter_wrapping(1),periodic_surface%get_parameter_wrapping(2)],&
            expected = [.true.,.false.],&
            msg      = "Curve extrusion periodic directions are incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0038


    subroutine forcad_nurbs_construction_0039(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_curve) :: periodic_curve
        type(nurbs_surface) :: periodic_surface
        type(nurbs_volume) :: periodic_volume
        real(rk) :: periodic_knot(9), periodic_Xc(6,3), periodic_Wc(6)

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        periodic_Xc(1,:) = [ 1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(2,:) = [ 0.0_rk, 1.0_rk, 0.0_rk]
        periodic_Xc(3,:) = [-1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(4,:) = [ 0.0_rk,-1.0_rk, 0.0_rk]
        periodic_Xc(5,:) = periodic_Xc(1,:)
        periodic_Xc(6,:) = periodic_Xc(2,:)
        periodic_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        call periodic_curve%set(&
            knot           = periodic_knot,&
            Xc             = periodic_Xc,&
            Wc             = periodic_Wc,&
            degree         = 2,&
            wrap_parameters = .true.)

        periodic_surface = extrude(periodic_curve, [0.0_rk,0.0_rk,1.0_rk])

        periodic_volume = extrude(periodic_surface, [0.0_rk,0.0_rk,1.0_rk])
        call periodic_curve%err%print()
        call periodic_surface%err%print()
        call periodic_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface extrusion periodic directions",&
            res      = [periodic_volume%get_parameter_wrapping(1),periodic_volume%get_parameter_wrapping(2),&
                periodic_volume%get_parameter_wrapping(3)],&
            expected = [.true.,.false.,.false.],&
            msg      = "Surface extrusion must preserve source periodic directions only.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0039


    subroutine forcad_nurbs_construction_0040(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        type(nurbs_curve) :: periodic_curve
        type(nurbs_surface) :: periodic_surface
        type(nurbs_volume) :: periodic_volume
        real(rk) :: periodic_knot(9), periodic_Xc(6,3), periodic_Wc(6)

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        periodic_Xc(1,:) = [ 1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(2,:) = [ 0.0_rk, 1.0_rk, 0.0_rk]
        periodic_Xc(3,:) = [-1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(4,:) = [ 0.0_rk,-1.0_rk, 0.0_rk]
        periodic_Xc(5,:) = periodic_Xc(1,:)
        periodic_Xc(6,:) = periodic_Xc(2,:)
        periodic_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        call periodic_curve%set(&
            knot           = periodic_knot,&
            Xc             = periodic_Xc,&
            Wc             = periodic_Wc,&
            degree         = 2,&
            wrap_parameters = .true.)

        periodic_surface = extrude(periodic_curve, [0.0_rk,0.0_rk,1.0_rk])

        periodic_volume = extrude(periodic_surface, [0.0_rk,0.0_rk,1.0_rk])

        periodic_surface = revolve(&
            curve          = periodic_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 0.5_rk*geometry_pi)
        call periodic_curve%err%print()
        call periodic_surface%err%print()
        call periodic_volume%err%print()

        call ut%test(ti)%check(&
            name     = "curve revolution periodic directions",&
            res      = [periodic_surface%get_parameter_wrapping(1),periodic_surface%get_parameter_wrapping(2)],&
            expected = [.true.,.false.],&
            msg      = "Curve revolution periodic directions are incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0040


    subroutine forcad_nurbs_construction_0041(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        type(nurbs_curve) :: periodic_curve
        type(nurbs_surface) :: periodic_surface
        type(nurbs_volume) :: periodic_volume
        real(rk) :: periodic_knot(9), periodic_Xc(6,3), periodic_Wc(6)

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        periodic_Xc(1,:) = [ 1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(2,:) = [ 0.0_rk, 1.0_rk, 0.0_rk]
        periodic_Xc(3,:) = [-1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(4,:) = [ 0.0_rk,-1.0_rk, 0.0_rk]
        periodic_Xc(5,:) = periodic_Xc(1,:)
        periodic_Xc(6,:) = periodic_Xc(2,:)
        periodic_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        call periodic_curve%set(&
            knot           = periodic_knot,&
            Xc             = periodic_Xc,&
            Wc             = periodic_Wc,&
            degree         = 2,&
            wrap_parameters = .true.)

        periodic_surface = extrude(periodic_curve, [0.0_rk,0.0_rk,1.0_rk])

        periodic_volume = extrude(periodic_surface, [0.0_rk,0.0_rk,1.0_rk])

        periodic_surface = revolve(&
            curve          = periodic_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        periodic_surface = sweep(periodic_curve, periodic_curve)
        call periodic_curve%err%print()
        call periodic_surface%err%print()
        call periodic_volume%err%print()

        call ut%test(ti)%check(&
            name     = "curve sweep periodic directions",&
            res      = [periodic_surface%get_parameter_wrapping(1),periodic_surface%get_parameter_wrapping(2)],&
            expected = [.true.,.true.],&
            msg      = "A sweep must preserve periodic profile and spine directions.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0041


    subroutine forcad_nurbs_construction_0042(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        type(nurbs_curve) :: periodic_curve
        type(nurbs_surface) :: periodic_surface
        type(nurbs_volume) :: periodic_volume
        real(rk) :: periodic_knot(9), periodic_Xc(6,3), periodic_Wc(6)

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        periodic_Xc(1,:) = [ 1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(2,:) = [ 0.0_rk, 1.0_rk, 0.0_rk]
        periodic_Xc(3,:) = [-1.0_rk, 0.0_rk, 0.0_rk]
        periodic_Xc(4,:) = [ 0.0_rk,-1.0_rk, 0.0_rk]
        periodic_Xc(5,:) = periodic_Xc(1,:)
        periodic_Xc(6,:) = periodic_Xc(2,:)
        periodic_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        call periodic_curve%set(&
            knot           = periodic_knot,&
            Xc             = periodic_Xc,&
            Wc             = periodic_Wc,&
            degree         = 2,&
            wrap_parameters = .true.)

        periodic_surface = extrude(periodic_curve, [0.0_rk,0.0_rk,1.0_rk])

        periodic_volume = extrude(periodic_surface, [0.0_rk,0.0_rk,1.0_rk])

        periodic_surface = revolve(&
            curve          = periodic_curve,&
            axis_point     = [0.0_rk,0.0_rk,0.0_rk],&
            axis_direction = [0.0_rk,0.0_rk,1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        periodic_surface = sweep(periodic_curve, periodic_curve)

        periodic_surface = loft([periodic_curve,periodic_curve], degree=1)
        call periodic_curve%err%print()
        call periodic_surface%err%print()
        call periodic_volume%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft periodic directions",&
            res      = [periodic_surface%get_parameter_wrapping(1),periodic_surface%get_parameter_wrapping(2)],&
            expected = [.true.,.false.],&
            msg      = "Curve loft periodic directions are incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0042


    subroutine forcad_nurbs_construction_0043(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()

        call ut%test(ti)%check(&
            name     = "polynomial curve extrusion",&
            res      = result_surface%err%ok .and. .not. result_surface%is_rational(),&
            expected = .true.,&
            msg      = "Polynomial curve extrusion is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0043


    subroutine forcad_nurbs_construction_0044(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "polynomial surface extrusion",&
            res      = result_volume%err%ok .and. .not. result_volume%is_rational(),&
            expected = .true.,&
            msg      = "Polynomial surface extrusion is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0044


    subroutine forcad_nurbs_construction_0045(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "invalid curve extrusion source",&
            res      = result_surface%err%ok,&
            expected = .false.,&
            msg      = "Extrusion must reject a curve carrying an active diagnostic.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0045


    subroutine forcad_nurbs_construction_0046(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "invalid surface extrusion source",&
            res      = result_volume%err%ok,&
            expected = .false.,&
            msg      = "Extrusion must reject a surface carrying an active diagnostic.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0046


    subroutine forcad_nurbs_construction_0047(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "polynomial curve revolution",&
            res      = result_surface%err%ok .and. result_surface%is_rational(),&
            expected = .true.,&
            msg      = "Polynomial curve revolution is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0047


    subroutine forcad_nurbs_construction_0048(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "polynomial surface revolution",&
            res      = result_volume%err%ok .and. result_volume%is_rational(),&
            expected = .true.,&
            msg      = "Polynomial surface revolution is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0048


    subroutine forcad_nurbs_construction_0049(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "invalid curve revolution source",&
            res      = result_surface%err%ok,&
            expected = .false.,&
            msg      = "Revolution must reject a curve carrying an active diagnostic.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0049


    subroutine forcad_nurbs_construction_0050(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "invalid surface revolution source",&
            res      = result_volume%err%ok,&
            expected = .false.,&
            msg      = "Revolution must reject a surface carrying an active diagnostic.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0050


    subroutine forcad_nurbs_construction_0051(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "polynomial curve sweep",&
            res      = result_surface%err%ok .and. .not. result_surface%is_rational(),&
            expected = .true.,&
            msg      = "Polynomial curve sweep is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0051


    subroutine forcad_nurbs_construction_0052(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "polynomial surface sweep",&
            res      = result_volume%err%ok .and. .not. result_volume%is_rational(),&
            expected = .true.,&
            msg      = "Polynomial surface sweep is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0052


    subroutine forcad_nurbs_construction_0053(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "invalid curve sweep source",&
            res      = result_surface%err%ok,&
            expected = .false.,&
            msg      = "Sweep must reject a curve profile carrying an active diagnostic.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0053


    subroutine forcad_nurbs_construction_0054(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "invalid surface sweep source",&
            res      = result_volume%err%ok,&
            expected = .false.,&
            msg      = "Invalid surface sweep source is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0054


    subroutine forcad_nurbs_construction_0055(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface sweep origin diagnostic",&
            res      = result_volume%err%ok,&
            expected = .false.,&
            msg      = "Surface sweep origin diagnostic is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0055


    subroutine forcad_nurbs_construction_0056(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])

        result_surface = loft([axis_curve], degree=1)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft section count",&
            res      = result_surface%err%ok,&
            expected = .false.,&
            msg      = "A curve loft must require at least two sections.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0056


    subroutine forcad_nurbs_construction_0057(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])

        result_surface = loft([axis_curve], degree=1)

        result_surface = loft(&
            sections   = curve_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft parameter count",&
            res      = result_surface%err%ok,&
            expected = .false.,&
            msg      = "A curve loft must require one parameter per section.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0057


    subroutine forcad_nurbs_construction_0058(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])

        result_surface = loft([axis_curve], degree=1)

        result_surface = loft(&
            sections   = curve_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)

        result_surface = loft(curve_sections, degree=size(curve_sections))
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "curve loft degree range",&
            res      = result_surface%err%ok,&
            expected = .false.,&
            msg      = "Curve loft degree range is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0058


    subroutine forcad_nurbs_construction_0059(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])

        result_surface = loft([axis_curve], degree=1)

        result_surface = loft(&
            sections   = curve_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)

        result_surface = loft(curve_sections, degree=size(curve_sections))

        result_surface = loft([axis_curve, axis_curve], degree=1)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "polynomial curve loft",&
            res      = result_surface%err%ok .and. .not. result_surface%is_rational(),&
            expected = .true.,&
            msg      = "Polynomial curve loft is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0059


    subroutine forcad_nurbs_construction_0060(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])

        result_surface = loft([axis_curve], degree=1)

        result_surface = loft(&
            sections   = curve_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)

        result_surface = loft(curve_sections, degree=size(curve_sections))

        result_surface = loft([axis_curve, axis_curve], degree=1)

        result_volume = loft([polynomial_surface], degree=1)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface loft section count",&
            res      = result_volume%err%ok,&
            expected = .false.,&
            msg      = "A surface loft must require at least two sections.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0060


    subroutine forcad_nurbs_construction_0061(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])

        result_surface = loft([axis_curve], degree=1)

        result_surface = loft(&
            sections   = curve_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)

        result_surface = loft(curve_sections, degree=size(curve_sections))

        result_surface = loft([axis_curve, axis_curve], degree=1)

        result_volume = loft([polynomial_surface], degree=1)

        result_volume = loft(&
            sections   = surface_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface loft parameter count",&
            res      = result_volume%err%ok,&
            expected = .false.,&
            msg      = "A surface loft must require one parameter per section.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0061


    subroutine forcad_nurbs_construction_0062(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])

        result_surface = loft([axis_curve], degree=1)

        result_surface = loft(&
            sections   = curve_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)

        result_surface = loft(curve_sections, degree=size(curve_sections))

        result_surface = loft([axis_curve, axis_curve], degree=1)

        result_volume = loft([polynomial_surface], degree=1)

        result_volume = loft(&
            sections   = surface_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)

        result_volume = loft(surface_sections, degree=size(surface_sections))
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "surface loft degree range",&
            res      = result_volume%err%ok,&
            expected = .false.,&
            msg      = "Surface loft degree range is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0062


    subroutine forcad_nurbs_construction_0063(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_pi = acos(-1.0_rk)
        real(rk), parameter :: geometry_linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: geometry_axis_Xc(2,3) = reshape([&
            2.0_rk,2.0_rk,0.0_rk,0.0_rk,-1.0_rk,1.0_rk], [2,3])
        type(nurbs_curve) :: axis_curve, invalid_curve, curve_sections(4)
        type(nurbs_surface) :: polynomial_surface, result_surface
        type(nurbs_surface) :: invalid_surface, surface_sections(3)
        type(nurbs_volume) :: result_volume

        call axis_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            degree = 1)
        call polynomial_surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        call invalid_curve%set(&
            knot   = geometry_linear_knot,&
            Xc     = geometry_axis_Xc,&
            Wc     = [1.0_rk, 0.0_rk],&
            degree = 1)
        invalid_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])
        curve_sections = axis_curve
        surface_sections = polynomial_surface

        result_surface = extrude(axis_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(polynomial_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = extrude(invalid_curve, [0.0_rk, 1.0_rk, 0.0_rk])

        result_volume = extrude(invalid_surface, [0.0_rk, 0.0_rk, 1.0_rk])

        result_surface = revolve(&
            curve          = axis_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_volume = revolve(&
            surface        = polynomial_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = 0.5_rk*geometry_pi)

        result_surface = revolve(&
            curve          = invalid_curve,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_volume = revolve(&
            surface        = invalid_surface,&
            axis_point     = [0.0_rk, 0.0_rk, 0.0_rk],&
            axis_direction = [0.0_rk, 0.0_rk, 1.0_rk],&
            angle          = geometry_pi)

        result_surface = sweep(axis_curve, axis_curve)

        result_volume = sweep(polynomial_surface, axis_curve)

        result_surface = sweep(invalid_curve, axis_curve)

        result_volume = sweep(invalid_surface, axis_curve)

        result_volume = sweep(&
            profile = polynomial_surface,&
            spine   = axis_curve,&
            origin  = [real(rk) ::])

        result_surface = loft([axis_curve], degree=1)

        result_surface = loft(&
            sections   = curve_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)

        result_surface = loft(curve_sections, degree=size(curve_sections))

        result_surface = loft([axis_curve, axis_curve], degree=1)

        result_volume = loft([polynomial_surface], degree=1)

        result_volume = loft(&
            sections   = surface_sections,&
            parameters = [0.0_rk, 1.0_rk],&
            degree     = 1)

        result_volume = loft(surface_sections, degree=size(surface_sections))

        result_volume = loft([polynomial_surface, polynomial_surface], degree=1)
        call axis_curve%err%print()
        call invalid_curve%err%print()
        call curve_sections(1)%err%print()
        call curve_sections(2)%err%print()
        call curve_sections(3)%err%print()
        call curve_sections(4)%err%print()
        call polynomial_surface%err%print()
        call result_surface%err%print()
        call invalid_surface%err%print()
        call surface_sections(1)%err%print()
        call surface_sections(2)%err%print()
        call surface_sections(3)%err%print()
        call result_volume%err%print()

        call ut%test(ti)%check(&
            name     = "polynomial surface loft",&
            res      = result_volume%err%ok .and. .not. result_volume%is_rational(),&
            expected = .true.,&
            msg      = "Polynomial surface loft is incorrect.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0063


    subroutine forcad_nurbs_construction_0064(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: domain = 1.0e-14_rk
        real(rk), parameter :: knot_a(4) = [0.0_rk,0.0_rk,domain,domain]
        real(rk), parameter :: knot_b(4) = [&
            0.0_rk,0.0_rk,domain+1.0e-15_rk,domain+1.0e-15_rk]
        real(rk), parameter :: Xc_a(2,2) = reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk], [2,2])
        real(rk), parameter :: Xc_b(2,2) = reshape([0.0_rk,1.0_rk,1.0_rk,1.0_rk], [2,2])
        type(nurbs_curve) :: curve_a, curve_b
        type(nurbs_surface) :: surface

        call curve_a%set(&
            knot   = knot_a,&
            Xc     = Xc_a,&
            degree = 1)
        call curve_b%set(&
            knot   = knot_b,&
            Xc     = Xc_b,&
            degree = 1)
        surface = loft([curve_a,curve_b], degree=1)
        call curve_a%err%print()
        call curve_b%err%print()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "small-domain loft knot mismatch",&
            res      = surface%err%ok,&
            expected = .false.,&
            msg      = "Loft accepted knot vectors with different relative domains.",&
            group    = "forcad_nurbs_construction")
        ti = ti + 1

    end subroutine forcad_nurbs_construction_0064


    subroutine check_profile_errors(ut,ti)
        use forcad_nurbs_construction, only: loft_matched_checked
        use fordebug, only: debug_error
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(nurbs_curve) :: line,upper,path,bad
        type(nurbs_surface) :: face,ruled
        type(nurbs_volume) :: solid
        real(rk),parameter :: zero(3)=0,up(3)=[0,0,1],pi=acos(-1.0_rk)
        real(rk),parameter :: x(2,3)=reshape([1,2,0,0,0,0],[2,3])
        character(:),allocatable :: detail
        logical :: ok

        call line%set(Xc=x)
        face=extrude(line,[0.0_rk,1.0_rk,0.0_rk])
        ruled=extrude(line,zero)
        solid=extrude(face,zero)
        ok=ruled%err%get_code()==1206.and.solid%err%get_code()==1206.and.solid%err%get_severity()==debug_error
        ok=ok.and.solid%err%get_location()=='extrude'.and.solid%err%get_category()=='construction'
        ok=ok.and.solid%err%get_suggestion()==ruled%err%get_suggestion().and.all(line%get_Xc()==x)
        call ut%test(ti)%check(name='profile displacement',res=ok,expected=.true., &
            msg='Curve and surface extrusion should give the same cause.',group='forcad_nurbs_construction')
        ti=ti+1

        ruled=revolve(line,zero,zero,-pi)
        solid=revolve(face,zero,up,0.0_rk)
        ok=ruled%err%get_code()==1208.and.solid%err%get_code()==1209
        ruled=revolve(line,zero,up,3*pi,single_turn=.true.)
        solid=revolve(face,zero,up,3*pi)
        ok=ok.and.ruled%err%get_code()==1210.and.solid%err%ok
        ruled=revolve(line,zero,up,-pi/2)
        if (ruled%err%ok) ok=ok.and.norm2(ruled%cmp_Xg([1.0_rk,1.0_rk])-[0,-2,0])<100*epsilon(pi)
        call ut%test(ti)%check(name='signed profile revolution',res=ok.and.ruled%err%ok,expected=.true., &
            msg='Axis, angle, signed direction or optional single-turn limit was lost.',group='forcad_nurbs_construction')
        ti=ti+1

        call bad%set(Xc=x,Wc=[1.0_rk,-1.0_rk])
        ruled=sweep(line,bad)
        solid=sweep_follow(face,bad,0.1_rk)
        ok=.not.bad%err%ok.and.ruled%err%get_code()==bad%err%get_code().and.solid%err%get_code()==bad%err%get_code()
        call loft_matched_checked([line,bad],result=ruled,detail=detail)
        ok=ok.and.ruled%err%get_message()==bad%err%get_message().and.ruled%err%get_location()==bad%err%get_location()
        ok=ok.and.index(detail,trim(bad%err%get_message()))>0.and.index(detail,'Section 2')>0
        ruled=extrude(bad,up)
        ok=ok.and.ruled%err%get_code()==bad%err%get_code()
        call ut%test(ti)%check(name='original construction cause',res=ok,expected=.true., &
            msg='Construction replaced the rejected input diagnostic.',group='forcad_nurbs_construction')
        ti=ti+1

        call path%set(Xc=0*x)
        ruled=sweep_follow(line,path,0.01_rk)
        solid=sweep_follow(face,line,0.0_rk)
        ok=ruled%err%get_code()==1215.and.solid%err%get_code()==1214
        ruled=sweep_follow(line,line,0.01_rk,reference=[1.0_rk,0.0_rk,0.0_rk])
        call ut%test(ti)%check(name='sweep tangent and reference',res=ok.and.ruled%err%get_code()==1216,expected=.true., &
            msg='Path, tolerance and reference failures need different corrections.',group='forcad_nurbs_construction')
        ti=ti+1

        upper=line
        call upper%translate_Xc(up)
        call upper%insert_knots([0.25_rk],[1])
        ruled=loft([line,upper])
        ok=ruled%err%get_code()==1237
        call loft_matched_checked([line,upper],[1.0_rk,1.0_rk],result=ruled,detail=detail)
        ok=ok.and.ruled%err%get_code()==1233.and.detail==ruled%err%get_message()
        call loft_matched_checked([line,upper],axes=[1,2],result=ruled,detail=detail)
        ok=ok.and.ruled%err%get_code()==1147.and.ruled%err%get_location()=='reparameterize'
        call loft_matched_checked([line,upper],result=ruled,detail=detail)
        ok=ok.and.len(detail)==0.and.ruled%err%ok.and.line%get_nc()==2.and.upper%get_nc()==3
        call ut%test(ti)%check(name='loft section retry',res=ok,expected=.true., &
            msg='Check section order before matching and preserve the original sections.',group='forcad_nurbs_construction')
        ti=ti+1
    end subroutine

    subroutine check_general_construction(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(nurbs_curve) :: line,upper,path,profile,fillet,chamfer,bad
        type(nurbs_surface) :: face,ruled,follow
        type(nurbs_surface),target :: top
        type(nurbs_volume) :: solid
        real(rk),parameter :: tol=500.0_rk*epsilon(1.0_rk)
        real(rk),parameter :: k(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk),parameter :: x(2,3)=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3])
        real(rk),parameter :: right_angle(3,2)=reshape([0.0_rk,2.0_rk,2.0_rk,0.0_rk,0.0_rk,2.0_rk],[3,2])
        real(rk) :: expected(3),t,phi
        real(rk),allocatable :: point(:)
        integer :: i
        logical :: ok

        call line%set(k,x,degree=1)
        upper=line%reverse()
        call upper%translate_Xc([0.0_rk,1.0_rk,0.0_rk])
        call upper%elevate_degree(1)
        call upper%insert_knots([0.375_rk],[1])
        upper=upper%reparameterize(-1.0_rk,3.0_rk)
        ruled=loft_matched([line,upper],axes=[1,-1])
        ok=ruled%err%ok.and.line%get_nc()==2
        if(ok)ok=norm2(ruled%cmp_Xg([0.2_rk,1.0_rk])-[0.2_rk,1.0_rk,0.0_rk])<tol
        call ut%test(ti)%check(name='matched curve sections',res=ok,expected=.true., &
            msg='Section orientation, domain, degree or knot matching changed a loft boundary.',group='forcad_nurbs_construction')
        ti=ti+1

        face=extrude(line,[0.0_rk,1.0_rk,0.0_rk])
        top=face%reparameterize([-2,1])
        call top%translate_Xc([0.0_rk,0.0_rk,1.0_rk])
        call top%elevate_degree(2,1)
        call top%insert_knots(1,[0.6_rk],[1])
        solid=loft_matched([face,top],axes=reshape([1,2,2,-1],[2,2]))
        ok=solid%err%ok
        if(ok)ok=norm2(solid%cmp_Xg([0.2_rk,0.7_rk,0.5_rk])-[0.2_rk,0.7_rk,0.5_rk])<tol
        call ut%test(ti)%check(name='matched surface sections',res=ok,expected=.true., &
            msg='Signed section axis correspondence failed in a volume loft.',group='forcad_nurbs_construction')
        ti=ti+1

        call path%set(Xc=reshape([2.0_rk,2.0_rk,0.0_rk,0.0_rk,2.0_rk,2.0_rk],[3,2]), &
            Wc=[1.0_rk,sqrt(0.5_rk),1.0_rk])
        call line%set(k,reshape([2.0_rk,3.0_rk,0.0_rk,0.0_rk],[2,2]),degree=1)
        follow=sweep_follow(line,path,0.002_rk)
        ok=follow%err%ok
        if(ok)then
            do i=0,30
                t=real(i,rk)/30.0_rk
                point=path%cmp_Xg(t)
                expected=[1.5_rk*point,0.0_rk]
                ok=ok.and.norm2(follow%cmp_Xg([1.0_rk,t])-expected)<=0.002_rk+tol
            end do
        end if
        call ut%test(ti)%check(name='curved following sweep',res=ok,expected=.true., &
            msg='Swept radial section missed its known circular trajectory.',group='forcad_nurbs_construction')
        ti=ti+1

        face=extrude(line,[0.0_rk,0.0_rk,1.0_rk])
        solid=sweep_follow(face,path,0.004_rk)
        ok=solid%err%ok
        if(ok)ok=norm2(solid%cmp_Xg([1.0_rk,1.0_rk,1.0_rk])-[0.0_rk,3.0_rk,1.0_rk])<tol
        call ut%test(ti)%check(name='follow-path volume',res=ok,expected=.true., &
            msg='Swept surface end face lost its position or orientation.',group='forcad_nurbs_construction')
        ti=ti+1

        call profile%set([0.0_rk,0.0_rk,0.25_rk,1.0_rk,1.0_rk],right_angle,[1.0_rk,3.0_rk,2.0_rk],degree=1)
        fillet=fillet_corner(profile,2,1.0_rk)
        chamfer=chamfer_corner(profile,2,0.5_rk)
        ok=fillet%err%ok.and.chamfer%err%ok
        if(ok)then
            point=fillet%cmp_Xg(0.5_rk)
            phi=acos(-1.0_rk)/4.0_rk
            ok=norm2(point-[1.0_rk+cos(phi),1.0_rk-sin(phi)])<tol
            ok=ok.and.norm2(chamfer%cmp_Xg(0.5_rk)-[1.75_rk,0.25_rk])<tol
        end if
        call ut%test(ti)%check(name='planar profile corners',res=ok,expected=.true., &
            msg='Fillet arc radius or chamfer offsets are incorrect.',group='forcad_nurbs_construction')
        ti=ti+1

        bad=fillet_corner(profile,2,3.0_rk)
        ok=.not.bad%err%ok.and.profile%get_nc()==3
        follow=sweep_follow(line,path,0.001_rk,reference=[0.0_rk,1.0_rk,0.0_rk])
        ok=ok.and..not.follow%err%ok
        call ut%test(ti)%check(name='invalid construction geometry',res=ok,expected=.true., &
            msg='An oversized fillet or singular sweep reference was accepted.',group='forcad_nurbs_construction')
        ti=ti+1

        follow=sweep_follow(line,profile,0.002_rk)
        ok=.not.follow%err%ok
        call path%set_circle([0.0_rk,0.0_rk,0.0_rk],2.0_rk)
        follow=sweep_follow(line,path,0.002_rk)
        ok=ok.and.follow%err%ok
        if(ok)ok=norm2(follow%cmp_Xg([1.0_rk,0.0_rk])-follow%cmp_Xg([1.0_rk,1.0_rk]))<tol
        call ut%test(ti)%check(name='following sweep path joins',res=ok,expected=.true., &
            msg='A corner path was accepted or a smooth closed circular sweep developed a seam gap.',group='forcad_nurbs_construction')
        ti=ti+1

        call line%set(k,x,degree=1,wrap_parameters=.true.)
        upper=line
        call upper%insert_knots([0.5_rk],[1])
        ruled=loft([line,upper])
        ok=.not.ruled%err%ok
        call ut%test(ti)%check(name='strict wrapped loft validation',res=ok,expected=.true., &
            msg='Wrapped loft sections with different control counts must fail safely.',group='forcad_nurbs_construction')
        ti=ti+1
    end subroutine

    subroutine check_profile_frames(ut,ti)
        use forcad, only: coordinate_frame,place_profile
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(nurbs_curve) :: profile,rail,inclined,placed_rail
        type(nurbs_surface) :: flat,placed,reference,result
        type(coordinate_frame) :: frame
        real(rk),parameter :: k(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: c,s,uv(2),difference
        integer :: i,j
        logical :: ok
        c=cos(0.61_rk)
        s=sin(0.61_rk)
        frame%axes=reshape([1.0_rk,0.0_rk,0.0_rk,0.0_rk,c,s,0.0_rk,-s,c],[3,3])
        frame%origin=[4.0_rk,-3.0_rk,7.0_rk]
        call profile%set(k,reshape([2.0_rk,3.0_rk,0.0_rk,0.0_rk],[2,2]),degree=1)
        call rail%set(Xc=reshape([2.0_rk,2.0_rk,0.0_rk,0.0_rk,2.0_rk,2.0_rk],[3,2]), &
            Wc=[1.0_rk,sqrt(0.5_rk),1.0_rk])
        inclined=place_profile(profile,frame)
        placed_rail=place_profile(rail,frame)
        reference=sweep_follow(profile,rail,0.0001_rk)
        result=sweep_follow(inclined,placed_rail,0.0001_rk)
        ok=reference%err%ok.and.result%err%ok
        difference=0.0_rk
        if (ok) then
            do i=0,30
                do j=0,10
                    uv=[j/10.0_rk,i/30.0_rk]
                    difference=max(difference,norm2(result%cmp_Xg(uv)-frame%point_to_world(reference%cmp_Xg(uv))))
                end do
            end do
        end if
        call ut%test(ti)%check(name='rotated minimum-twist quarter circle',res=ok.and.difference<500*epsilon(c),expected=.true., &
            msg='Changing the rail and profile placement changed sweep twist.',group='forcad_nurbs_construction')
        ti=ti+1
        flat=extrude(profile,[0.0_rk,1.0_rk])
        placed=place_profile(flat,frame)
        ok=placed%err%ok.and.all(placed%get_degree()==flat%get_degree()).and.size(placed_rail%get_Wc())==3
        if (ok) ok=norm2(placed%cmp_Xg([0.3_rk,0.7_rk])-frame%point_to_world([2.3_rk,0.7_rk,0.0_rk]))<100*epsilon(c)
        call ut%test(ti)%check(name='tilted planar profiles',res=ok,expected=.true., &
            msg='Planar placement lost geometry or spline data.',group='forcad_nurbs_construction')
        ti=ti+1
        result=revolve(inclined,frame%origin,frame%axes(:,2),huge(c))
        call ut%test(ti)%check(name='unrepresentable revolution',res=result%err%ok,expected=.false., &
            msg='An unrepresentable revolution should return a diagnostic.',group='forcad_nurbs_construction')
        ti=ti+1
    end subroutine

    subroutine check_sweep_coordinates(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: profile, path
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        real(rk), parameter :: knots(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: point(:)

        call profile%set(knot=knots,Xc=reshape([0.0_rk,1.0_rk],[2,1]),degree=1)
        call path%set(knot=knots,Xc=reshape([0.0_rk,0.0_rk,0.0_rk,2.0_rk],[2,2]),degree=1)
        surface = sweep(profile,path,origin=[0.0_rk,0.0_rk,4.0_rk])
        point = surface%cmp_Xg([1.0_rk,1.0_rk])
        call ut%test(ti)%check(name='Sweep with a spatial attachment and planar path', &
            res=point, expected=[1.0_rk,2.0_rk,-4.0_rk], tol=epsilon(1.0_rk), group='forcad_nurbs_construction')
        ti = ti + 1
        call path%set(knot=knots,Xc=reshape([0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,3.0_rk],[2,3]),degree=1)
        volume = sweep(surface,path,origin=[1.0_rk])
        point = volume%cmp_Xg([1.0_rk,1.0_rk,1.0_rk])
        call ut%test(ti)%check(name='Volume sweep pads trailing attachment coordinates', &
            res=point, expected=[0.0_rk,2.0_rk,-1.0_rk], tol=epsilon(1.0_rk), group='forcad_nurbs_construction')
        ti = ti + 1
    end subroutine check_sweep_coordinates

    subroutine check_spatial_corners(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(nurbs_curve) :: profile,rounded,beveled,repeated,rejected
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

        call profile%set(k,points,degree=1)
        choices=corner_candidates(profile)
        ok=size(choices)==2
        if(ok)ok=all(choices==[2,3])
        call fillet_corners_checked(profile,[3,2],0.5_rk,rounded,detail,ends)
        ok=ok.and.rounded%err%ok.and.allocated(ends)
        if(ok)then
            ok=norm2(ends(:,1,1)-[2.0_rk,1.5_rk,0.0_rk])<tol.and. &
               norm2(ends(:,2,2)-[2.0_rk,0.5_rk,0.0_rk])<tol
            center=[2.0_rk,1.5_rk,0.5_rk]
            do i=0,10
                t=(3.0_rk+real(i,rk)/10)/5
                ok=ok.and.abs(norm2(rounded%cmp_Xg(t)-center)-0.5_rk)<tol
            end do
        end if
        call ut%test(ti)%check(name='fillets in different turn planes',res=ok,expected=.true., &
            msg='Spatial turns lost their input order, tangent endpoints or constant radius.',group='forcad_nurbs_construction')
        ti=ti+1

        call chamfer_corners_checked(profile,[2,3],0.25_rk,beveled,detail,0.5_rk,ends)
        ok=beveled%err%ok.and.allocated(ends)
        if(ok)ok=norm2(ends(:,1,2)-[2.0_rk,1.75_rk,0.0_rk])<tol.and. &
            norm2(ends(:,2,2)-[2.0_rk,2.0_rk,0.5_rk])<tol.and. &
            norm2(beveled%cmp_Xg(0.7_rk)-[2.0_rk,1.875_rk,0.25_rk])<tol
        call ut%test(ti)%check(name='asymmetric spatial chamfers',res=ok,expected=.true., &
            msg='Incoming or outgoing setback was measured in the wrong direction.',group='forcad_nurbs_construction')
        ti=ti+1

        rounded=fillet_corner(profile,2,0.5_rk)
        choices=corner_candidates(rounded)
        ok=size(choices)==1
        if(ok)ok=choices(1)==7
        call fillet_corners_checked(rounded,[7],0.25_rk,repeated,detail)
        ok=ok.and.repeated%err%ok
        if(ok)then
            do i=0,10
                t=1.0_rk+real(i,rk)/10
                ok=ok.and.norm2(rounded%cmp_Xg(t/4)-repeated%cmp_Xg(t/5))<tol
            end do
        end if
        call ut%test(ti)%check(name='successive exact fillets',res=ok,expected=.true., &
            msg='Editing a second vertex changed the previously rounded span.',group='forcad_nurbs_construction')
        ti=ti+1

        call chamfer_corners_checked(profile,[2,3],0.8_rk,rejected,detail,1.3_rk,ends)
        ok=rejected%err%get_code()==1252.and.index(detail,'span 2')>0.and..not.allocated(ends)
        call fillet_corners_checked(profile,[3,2],1.0_rk,rejected,detail)
        ok=ok.and.rejected%err%get_code()==1252.and.index(detail,'combined')>0
        call ut%test(ti)%check(name='shared span trim budget',res=ok,expected=.true., &
            msg='Adjacent modifications consumed their shared span without a diagnostic.',group='forcad_nurbs_construction')
        ti=ti+1

        call fillet_corners_checked(profile,[2],0.0_rk,rejected,detail,ends)
        ok=rejected%err%get_code()==1243.and.rejected%err%get_location()=='fillet_corner'.and..not.allocated(ends)
        call chamfer_corners_checked(profile,[2],0.5_rk,rejected,detail,-1.0_rk)
        ok=ok.and.rejected%err%get_code()==1243.and.rejected%err%get_location()=='chamfer_corner'
        call fillet_corners_checked(profile,[integer ::],0.5_rk,rejected,detail)
        ok=ok.and.rejected%err%get_code()==1242.and.rejected%err%get_category()=='construction'
        call chamfer_corners_checked(rejected,[2],0.5_rk,repeated,detail)
        ok=ok.and.repeated%err%get_code()==1242.and.repeated%err%get_location()=='fillet_corner'
        call ut%test(ti)%check(name='Corner sizes, missing selection and original error',res=ok,expected=.true., &
            group='forcad_nurbs_construction')
        ti=ti+1

        call fillet_corners_checked(rounded,[3],0.25_rk,rejected,detail)
        ok=.not.rejected%err%ok.and.index(detail,'straight')>0
        call fillet_corners_checked(rounded,[4],0.25_rk,rejected,detail)
        ok=ok.and..not.rejected%err%ok.and.index(detail,'endpoint')>0
        call chamfer_corners_checked(profile,[2,2],0.25_rk,rejected,detail)
        ok=ok.and.rejected%err%get_code()==1247.and.index(detail,'twice')>0
        call ut%test(ti)%check(name='invalid corner selections',res=ok,expected=.true., &
            msg='Curved incident spans, interior Bezier handles or repeated controls were accepted.',group='forcad_nurbs_construction')
        ti=ti+1

        call profile%elevate_degree(2)
        choices=corner_candidates(profile)
        ok=size(choices)==2
        if(ok)ok=all(choices==[4,7])
        call fillet_corners_checked(profile,[4,7],0.5_rk,repeated,detail)
        ok=ok.and.repeated%err%ok
        if(ok)then
            center=[2.0_rk,1.5_rk,0.5_rk]
            do i=0,10
                t=(3.0_rk+real(i,rk)/10)/5
                ok=ok.and.abs(norm2(repeated%cmp_Xg(t)-center)-0.5_rk)<tol
            end do
        end if
        call ut%test(ti)%check(name='degree-elevated spatial fillets',res=ok,expected=.true., &
            msg='Higher-degree straight incident spans did not retain an exact circular turn.',group='forcad_nurbs_construction')
        ti=ti+1

        call profile%set([0.0_rk,0.0_rk,0.0_rk,0.2_rk,0.2_rk,0.7_rk,0.7_rk,1.0_rk,1.0_rk,1.0_rk], &
            mixed,[2.0_rk,0.8_rk,1.5_rk,2.0_rk,0.6_rk,1.0_rk,3.0_rk],degree=2)
        call fillet_corners_checked(profile,[5],0.5_rk,repeated,detail)
        ok=repeated%err%ok
        if(ok)then
            do i=0,10
                t=real(i,rk)/10
                ok=ok.and.norm2(repeated%cmp_Xg(t/4)-profile%cmp_Xg(t*0.2_rk))<tol
            end do
        end if
        call ut%test(ti)%check(name='preserved rational span',res=ok,expected=.true., &
            msg='An untouched rational span changed when another corner was rounded.',group='forcad_nurbs_construction')
        ti=ti+1

        ok=.true.
        do i=-1,1,2
            factor=scale(1.0_rk,i*maxexponent(1.0_rk)/4)
            scaled=points*factor
            call profile%set(k,scaled,degree=1)
            call fillet_corners_checked(profile,[2,3],0.5_rk*factor,rounded,detail,ends)
            ok=ok.and.rounded%err%ok
            if(rounded%err%ok)ok=ok.and.norm2(ends(:,1,1)/factor-[1.5_rk,0.0_rk,0.0_rk])<tol
        end do
        scaled=points+64.0_rk
        call profile%set(k,scaled,degree=1)
        call chamfer_corners_checked(profile,[2],epsilon(1.0_rk),rejected,detail)
        ok=ok.and..not.rejected%err%ok.and.index(detail,'precision')>0
        call ut%test(ti)%check(name='corner size and coordinate scales',res=ok,expected=.true., &
            msg='A resolvable corner failed or coincident trim points were accepted.',group='forcad_nurbs_construction')
        ti=ti+1
    end subroutine


    subroutine check_spatial_patterns(ut,ti)
        use forcad_nurbs_construction, only: geometry_pattern,pattern_placement,apply_pattern_placement,pattern_join, &
            mirror_copy,linear_pattern,circular_pattern,pattern_step,pattern_extent,pattern_full
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(geometry_pattern) :: p
        type(nurbs_curve) :: seed,copy
        type(nurbs_volume) :: solid,reflected
        real(rk),parameter :: tol=100*epsilon(1.0_rk),pi=acos(-1.0_rk),unit2(2,2)=reshape([1,0,0,1],[2,2])
        real(rk) :: a(3,3),t(3),c(3),step,theta,angle,v(3),want(3),size_measure
        real(rk) :: derivatives(4),jet(2,3,3,2),projective(2,3,3),before(2,3),values(3,7)
        integer :: i,j,sa,sb,signum
        character(:),allocatable :: detail
        logical :: ok

        call seed%set(Xc=reshape([0.0_rk,2.0_rk,0.0_rk,1.0_rk],[2,2]),Wc=[1.0_rk,2.0_rk])
        call seed%create(5)
        p=geometry_pattern(mode=linear_pattern,copies=4,direction=[4.0_rk,8.0_rk,0.0_rk],spacing=pattern_extent)
        p%origin=scale(1.0_rk,digits(1.0_rk)+1)
        call pattern_placement(p,1,a,t,c,detail,step)
        ok=len(detail)==0.and.all(t==[1,2,0]).and.step==0
        copy=seed
        call apply_pattern_placement(copy,p,4,detail)
        ok=ok.and.len(detail)==0.and.size(copy%get_Xc(1))==2
        if(ok)ok=all(copy%get_Xc(2)==[6,9]).and.all(copy%get_Xg(1)==[4,8]).and.all(copy%get_Wc()==seed%get_Wc())
        copy=seed
        call copy%transform(unit2,t(:2),p%origin(:2))
        if(ok)ok=all(copy%get_Xc(1)==[1,2])
        call ut%test(ti)%check(name='linear extent and distant frame origin',res=ok,expected=.true., &
            msg='A linear copy lost its translation, weights or planar samples.',group='forcad_nurbs_construction')
        ti=ti+1

        p=geometry_pattern(mode=mirror_copy,direction=[1.0_rk,0.0_rk,1.0_rk],origin=[2.0_rk,0.0_rk,1.0_rk])
        copy=seed
        call apply_pattern_placement(copy,p,1,detail)
        ok=len(detail)==0.and.size(copy%get_Xc(1))==3.and.size(copy%get_Xg(1))==3
        if(ok)ok=norm2(copy%get_Xc(2)-[3,1,1])<tol.and.norm2(copy%get_Xg(1)-[3,0,3])<tol
        call ut%test(ti)%check(name='tilted plane reflects and embeds planar curves',res=ok,expected=.true., &
            msg='The reflected control net or cached samples missed the mirror plane.',group='forcad_nurbs_construction')
        ti=ti+1

        call solid%set_hexahedron([2.0_rk,3.0_rk,4.0_rk],[2,2,2])
        reflected=solid
        call apply_pattern_placement(reflected,p,1,detail)
        ok=len(detail)==0
        if(ok)then
            v=solid%cmp_Xg([0.7_rk,0.4_rk,0.8_rk])
            want=[3-v(3),v(2),3-v(1)]
            ok=norm2(reflected%cmp_Xg([0.3_rk,0.6_rk,0.2_rk])-want)<tol
            call reflected%cmp_volume(size_measure,strict=.true.)
            ok=ok.and.abs(size_measure-24)<100*tol
        end if
        call ut%test(ti)%check(name='tilted volume mirror preserves volume orientation',res=ok,expected=.true., &
            msg='The reflected volume has changed shape or inverted orientation.',group='forcad_nurbs_construction')
        ti=ti+1

        sa=1
        sb=6
        derivatives=[1,2,3,4]
        before=reshape([1,2,3,4,5,6],[2,3])
        jet=0
        jet(:,:,2,2)=before
        projective(:,:,1)=before
        projective(:,:,2)=2*before
        projective(:,:,3)=3*before
        call pattern_join(mirror_copy,3,sa,sb,derivatives,jet,projective)
        ok=sa==2.and.sb==5.and.all(derivatives==[1,-2,3,-4]).and.all(jet(:,:,2,2)==-before(2:1:-1,3:1:-1))
        ok=ok.and.all(projective(:,:,1)==before(2:1:-1,3:1:-1)).and.all(projective(:,:,2)==-2*before(2:1:-1,3:1:-1))
        ok=ok.and.all(projective(:,:,3)==3*before(2:1:-1,3:1:-1))
        call ut%test(ti)%check(name='reflected volume interface derivatives',res=ok,expected=.true., &
            msg='Reflected boundary sides or interface derivative coefficients are inconsistent.',group='forcad_nurbs_construction')
        ti=ti+1

        p=geometry_pattern(mode=circular_pattern,copies=7,direction=[1.0_rk,1.0_rk,0.0_rk], &
            origin=[2.0_rk,3.0_rk,5.0_rk],spacing=pattern_full)
        ok=.true.
        do signum=-1,1,2
            p%angle=real(signum,rk)
            do i=1,p%copies
                call pattern_placement(p,i,a,t,c,detail,step)
                theta=signum*i*pi/4
                v=c+a(:,3)+t
                want=p%origin+[sin(theta)/sqrt(2.0_rk),-sin(theta)/sqrt(2.0_rk),cos(theta)]
                ok=ok.and.len(detail)==0.and.abs(step-signum*45)<tol.and.norm2(v-want)<tol
                ok=ok.and.norm2(v-(p%origin+[0,0,1]))>0.5_rk
                do j=1,i-1
                    ok=ok.and.norm2(v-values(:,j))>0.5_rk
                end do
                values(:,i)=v
            end do
        end do
        call ut%test(ti)%check(name='signed full circles on an inclined axis',res=ok,expected=.true., &
            msg='Full-circle spacing changed orientation or repeated a position.',group='forcad_nurbs_construction')
        ti=ti+1

        p%copies=3
        p%spacing=pattern_extent
        p%angle=-90
        call pattern_placement(p,3,a,t,c,detail,step)
        ok=len(detail)==0.and.step==-30.and.abs(a(1,3)+1/sqrt(2.0_rk))<tol
        p%spacing=pattern_step
        p%direction=[0,0,1]
        p%angle=-epsilon(1.0_rk)
        call pattern_placement(p,1,a,t,c,detail)
        angle=p%angle*pi/180
        ok=ok.and.len(detail)==0.and.abs(a(2,1)/angle-1)<tol
        p%direction=[1,1,0]
        call pattern_placement(p,1,a,t,c,detail)
        ok=ok.and.len(detail)==0.and.abs(4*(a(1,2)/angle)/angle-1)<tol
        p%angle=120
        call pattern_placement(p,3,a,t,c,detail)
        ok=ok.and.len(detail)>0
        call ut%test(ti)%check(name='angle precision, extent and coincident copies',res=ok,expected=.true., &
            msg='The requested angle lost precision or a coincident endpoint was accepted.',group='forcad_nurbs_construction')
        ti=ti+1
    end subroutine

    subroutine check_pattern_diagnostics(ut,ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
        use fordebug, only: debug
        use forcad_nurbs_construction, only: geometry_pattern,pattern_transform,pattern_placement, &
            pattern_displacement,apply_pattern_placement,mirror_copy,linear_pattern,circular_pattern,pattern_full
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(geometry_pattern) :: p
        type(pattern_transform) :: placement
        type(debug) :: issue
        type(nurbs_curve) :: line
        type(nurbs_volume) :: solid
        type(nurbs_surface) :: face
        real(rk),parameter :: big=huge(1.0_rk),tol=100*epsilon(1.0_rk)
        real(rk) :: a(3,3),t(3),c(3),nan
        real(rk),allocatable :: original(:,:)
        character(:),allocatable :: detail
        logical :: ok

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        p=geometry_pattern(mode=mirror_copy,direction=[0,0,0])
        call pattern_placement(p,1,a,t,c,detail,diagnostic=issue,prepared=placement)
        ok=issue%has_error().and.issue%get_code()==1285.and.issue%get_category()=='construction'.and. &
            issue%get_location()=='pattern_placement'.and.detail==issue%get_message().and.len_trim(issue%get_suggestion())>0
        call placement%apply(line,issue)
        ok=ok.and.issue%get_code()==1293
        p%direction=[1,0,0]
        p%origin(1)=nan
        call pattern_placement(p,1,a,t,c,detail,diagnostic=issue)
        ok=ok.and.issue%get_code()==1018.and.issue%get_location()=='transform'
        call ut%test(ti)%check(name='Mirror rejects missing normals and nonfinite pivots',res=ok,expected=.true., &
            msg='A mirror lost its diagnostic or reused a failed placement.',group='forcad_nurbs_construction')
        ti=ti+1

        p=geometry_pattern(mode=circular_pattern,copies=4,direction=[0,0,0],angle=-120.0_rk)
        call pattern_placement(p,1,a,t,c,detail,diagnostic=issue)
        ok=issue%get_code()==1025.and.issue%get_location()=='axis_rotation'
        p%direction=[1,-1,2]
        call pattern_placement(p,3,a,t,c,detail,diagnostic=issue)
        ok=ok.and.issue%get_code()==1291
        p%spacing=pattern_full
        call pattern_placement(p,3,a,t,c,detail,diagnostic=issue)
        ok=ok.and.issue%ok.and.len(detail)==0
        p%angle=nan
        call pattern_placement(p,3,a,t,c,detail,diagnostic=issue)
        ok=ok.and.issue%get_code()==1019
        call ut%test(ti)%check(name='Correct a repeated circular copy using full spacing',res=ok,expected=.true., &
            msg='A failed circular request lost its cause or prevented retry.',group='forcad_nurbs_construction')
        ti=ti+1

        p=geometry_pattern(mode=linear_pattern,copies=3,direction=[big,0.0_rk,0.0_rk])
        call pattern_placement(p,2,a,t,c,detail,diagnostic=issue)
        ok=issue%get_code()==1288
        p%direction=pattern_displacement([big,0.0_rk,big],-sqrt(2.0_rk))
        call pattern_placement(p,2,a,t,c,detail,diagnostic=issue)
        ok=ok.and.issue%ok.and.norm2(t+[2,0,2])<tol
        call ut%test(ti)%check(name='Signed displacement along a large axis',res=ok,expected=.true., &
            msg='A representable direction overflowed or the step overflow was missed.',group='forcad_nurbs_construction')
        ti=ti+1

        call solid%set_hexahedron([2.0_rk,3.0_rk,4.0_rk],[2,2,2])
        face=solid%slice(3,0.0_rk)
        call line%set(Xc=reshape([0.0_rk,2.0_rk,0.0_rk,1.0_rk],[2,2]))
        call line%create(5)
        p%direction=[1,2,0]
        call pattern_placement(p,2,a,t,c,detail,diagnostic=issue,prepared=placement)
        call placement%apply(line,issue)
        ok=issue%ok.and.size(line%get_Xg(1))==2.and.all(line%get_Xg(1)==[2,4])
        call placement%apply(solid,issue)
        ok=ok.and.issue%ok.and.all(solid%get_Xc(1)==[2,4,0])
        call placement%apply(face,issue)
        ok=ok.and.issue%ok.and.all(face%get_Xc(1)==[2,4,0])
        call placement%apply(line,issue)
        ok=ok.and.issue%ok.and.all(line%get_Xc(1)==[4,8])
        call ut%test(ti)%check(name='Reuse one placement across embedded curves, solids and surfaces',res=ok,expected=.true., &
            msg='A previous member changed the next embedding or cached samples.',group='forcad_nurbs_construction')
        ti=ti+1

        call solid%translate_Xc([-big/2,0.0_rk,0.0_rk])
        original=solid%get_Xc()
        p=geometry_pattern(mode=mirror_copy,origin=[big*0.375_rk,0.0_rk,0.0_rk])
        call apply_pattern_placement(solid,p,1,detail,issue)
        ok=issue%get_code()==1021.and.detail==issue%get_message().and.solid%err%ok.and.all(solid%get_Xc()==original)
        call ut%test(ti)%check(name='Overflow does not reverse a mirrored volume',res=ok,expected=.true., &
            msg='A failed placement changed the source control ordering.',group='forcad_nurbs_construction')
        ti=ti+1

        call line%set(Xc=reshape([0.0_rk,2.0_rk,0.0_rk,1.0_rk],[2,2]),Wc=[0.0_rk,2.0_rk])
        call apply_pattern_placement(line,p,1,detail,issue)
        ok=issue%get_code()==1003.and.issue%get_location()==line%err%get_location().and.detail==line%err%get_message()
        call ut%test(ti)%check(name='Pattern preserves the original control weight failure',res=ok,expected=.true., &
            msg='A generic pattern failure replaced the source diagnostic.',group='forcad_nurbs_construction')
        ti=ti+1
    end subroutine

    subroutine run_nurbs_construction_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_sweep_coordinates(ut, ti)
        call forcad_nurbs_construction_0001(ut, ti)
        call forcad_nurbs_construction_0002(ut, ti)
        call forcad_nurbs_construction_0003(ut, ti)
        call forcad_nurbs_construction_0004(ut, ti)
        call forcad_nurbs_construction_0005(ut, ti)
        call forcad_nurbs_construction_0006(ut, ti)
        call forcad_nurbs_construction_0007(ut, ti)
        call forcad_nurbs_construction_0008(ut, ti)
        call forcad_nurbs_construction_0009(ut, ti)
        call forcad_nurbs_construction_0010(ut, ti)
        call forcad_nurbs_construction_0011(ut, ti)
        call forcad_nurbs_construction_0012(ut, ti)
        call forcad_nurbs_construction_0013(ut, ti)
        call forcad_nurbs_construction_0014(ut, ti)
        call forcad_nurbs_construction_0015(ut, ti)
        call forcad_nurbs_construction_0016(ut, ti)
        call forcad_nurbs_construction_0017(ut, ti)
        call forcad_nurbs_construction_0018(ut, ti)
        call forcad_nurbs_construction_0019(ut, ti)
        call forcad_nurbs_construction_0020(ut, ti)
        call forcad_nurbs_construction_0021(ut, ti)
        call forcad_nurbs_construction_0022(ut, ti)
        call forcad_nurbs_construction_0023(ut, ti)
        call forcad_nurbs_construction_0024(ut, ti)
        call forcad_nurbs_construction_0025(ut, ti)
        call forcad_nurbs_construction_0026(ut, ti)
        call forcad_nurbs_construction_0027(ut, ti)
        call forcad_nurbs_construction_0028(ut, ti)
        call forcad_nurbs_construction_0029(ut, ti)
        call forcad_nurbs_construction_0030(ut, ti)
        call forcad_nurbs_construction_0031(ut, ti)
        call forcad_nurbs_construction_0032(ut, ti)
        call forcad_nurbs_construction_0033(ut, ti)
        call forcad_nurbs_construction_0034(ut, ti)
        call forcad_nurbs_construction_0035(ut, ti)
        call forcad_nurbs_construction_0036(ut, ti)
        call forcad_nurbs_construction_0037(ut, ti)
        call forcad_nurbs_construction_0038(ut, ti)
        call forcad_nurbs_construction_0039(ut, ti)
        call forcad_nurbs_construction_0040(ut, ti)
        call forcad_nurbs_construction_0041(ut, ti)
        call forcad_nurbs_construction_0042(ut, ti)
        call forcad_nurbs_construction_0043(ut, ti)
        call forcad_nurbs_construction_0044(ut, ti)
        call forcad_nurbs_construction_0045(ut, ti)
        call forcad_nurbs_construction_0046(ut, ti)
        call forcad_nurbs_construction_0047(ut, ti)
        call forcad_nurbs_construction_0048(ut, ti)
        call forcad_nurbs_construction_0049(ut, ti)
        call forcad_nurbs_construction_0050(ut, ti)
        call forcad_nurbs_construction_0051(ut, ti)
        call forcad_nurbs_construction_0052(ut, ti)
        call forcad_nurbs_construction_0053(ut, ti)
        call forcad_nurbs_construction_0054(ut, ti)
        call forcad_nurbs_construction_0055(ut, ti)
        call forcad_nurbs_construction_0056(ut, ti)
        call forcad_nurbs_construction_0057(ut, ti)
        call forcad_nurbs_construction_0058(ut, ti)
        call forcad_nurbs_construction_0059(ut, ti)
        call forcad_nurbs_construction_0060(ut, ti)
        call forcad_nurbs_construction_0061(ut, ti)
        call forcad_nurbs_construction_0062(ut, ti)
        call forcad_nurbs_construction_0063(ut, ti)
        call forcad_nurbs_construction_0064(ut, ti)
        call check_general_construction(ut,ti)
        call check_profile_errors(ut,ti)
        call check_spatial_corners(ut,ti)
        call check_spatial_patterns(ut,ti)
        call check_pattern_diagnostics(ut,ti)
        call check_profile_frames(ut,ti)

    end subroutine run_nurbs_construction_tests

end module forcad_test_nurbs_construction
