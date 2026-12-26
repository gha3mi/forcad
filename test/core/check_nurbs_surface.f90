module forcad_test_nurbs_surface

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use forcad_kinds, only: rk
    use fordebug, only: debug
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface, compute_Tgc, compute_dTgc
    use forcad_utils, only: ndgrid, rotation, linspace, kron_eye, active_knots, active_span_count, gauss_leg
    use forunittest, only: unit_tests

    implicit none

    private
    public :: run_nurbs_surface_tests

    character(:), allocatable, private :: output_dir

contains

    subroutine forcad_nurbs_surface_0001(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS surface area",&
            res      = area,&
            expected = 25.0_rk,&
            tol      = 1e-5_rk,&
            msg      = "The NURBS surface area result does not match the expected value.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "B-spline surface area",&
            res      = areab,&
            expected = 25.0_rk,&
            tol      = 1e-5_rk,&
            msg      = "Surface area is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0001





    subroutine forcad_nurbs_surface_0003(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS sampled nearest-point geometry",&
            res      = nearest_Xg,&
            expected = [0.0_rk, 0.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Sampled nearest-point geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0003


    subroutine forcad_nurbs_surface_0004(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS sampled nearest-point parameters",&
            res      = nearest_Xt,&
            expected = [0.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Sampled nearest-point parameters are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0004


    subroutine forcad_nurbs_surface_0005(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS sampled nearest-point index",&
            res      = id,&
            expected = 1,&
            msg      = "Sampled nearest-point index is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0005


    subroutine forcad_nurbs_surface_0006(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline sampled nearest-point geometry",&
            res      = nearest_Xg,&
            expected = [0.0_rk, 0.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Sampled nearest-point geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0006


    subroutine forcad_nurbs_surface_0007(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline sampled nearest-point parameters",&
            res      = nearest_Xt,&
            expected = [0.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Sampled nearest-point parameters are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0007


    subroutine forcad_nurbs_surface_0008(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline sampled nearest-point index",&
            res      = id,&
            expected = 1,&
            msg      = "Sampled nearest-point index is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0008


    subroutine forcad_nurbs_surface_0009(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS iterative nearest-point geometry",&
            res      = nearest_Xg,&
            expected = [0.0_rk, 0.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Iterative nearest-point geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0009


    subroutine forcad_nurbs_surface_0010(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS iterative nearest-point parameters",&
            res      = nearest_Xt,&
            expected = [0.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Iterative nearest-point parameters are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0010


    subroutine forcad_nurbs_surface_0011(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline iterative nearest-point geometry",&
            res      = nearest_Xg,&
            expected = [0.0_rk, 0.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Iterative nearest-point geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0011


    subroutine forcad_nurbs_surface_0012(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:)
        real(rk), allocatable :: Wc(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline iterative nearest-point parameters",&
            res      = nearest_Xt,&
            expected = [0.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Iterative nearest-point parameters are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0012


    subroutine forcad_nurbs_surface_0013(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)
        call nurbs%err%print()
        call bsp%err%print()

        call nurbs%create()
        call bsp%create()

        call ut%test(ti)%check(&
            name     = "NURBS explicit-knot setter geometry",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Explicit-knot setter geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0013


    subroutine forcad_nurbs_surface_0014(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)
        call nurbs%err%print()
        call bsp%err%print()

        call nurbs%create()
        call bsp%create()

        call ut%test(ti)%check(&
            name     = "B-spline explicit-knot setter geometry",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Explicit-knot setter geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0014


    subroutine forcad_nurbs_surface_0015(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)
        call nurbs%err%print()
        call bsp%err%print()

        call nurbs%create()
        call bsp%create()

        call ut%test(ti)%check(&
            name     = "NURBS degree-control setter geometry",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Degree-control setter geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0015


    subroutine forcad_nurbs_surface_0016(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)
        call nurbs%err%print()
        call bsp%err%print()

        call nurbs%create()
        call bsp%create()

        call ut%test(ti)%check(&
            name     = "B-spline degree-control setter geometry",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Degree-control setter geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0016


    subroutine forcad_nurbs_surface_0017(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS explicit-grid geometry recreation",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Explicit-grid geometry recreation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0017


    subroutine forcad_nurbs_surface_0018(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline explicit-grid geometry recreation",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Explicit-grid geometry recreation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0018


    subroutine forcad_nurbs_surface_0019(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS control-net getter",&
            res      = nurbs%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0019


    subroutine forcad_nurbs_surface_0020(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline control-net getter",&
            res      = bsp%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0020


    subroutine forcad_nurbs_surface_0021(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS control-point getter",&
            res      = nurbs%get_Xc(1),&
            expected = Xc(1,:),&
            tol      = 1e-5_rk,&
            msg      = "Control-point getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0021


    subroutine forcad_nurbs_surface_0022(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline control-point getter",&
            res      = bsp%get_Xc(1),&
            expected = Xc(1,:),&
            tol      = 1e-5_rk,&
            msg      = "Control-point getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0022


    subroutine forcad_nurbs_surface_0023(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS control-coordinate getter",&
            res      = nurbs%get_Xc(1,1),&
            expected = Xc(1,1),&
            tol      = 1e-5_rk,&
            msg      = "Control-coordinate getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0023


    subroutine forcad_nurbs_surface_0024(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline control-coordinate getter",&
            res      = bsp%get_Xc(1,1),&
            expected = Xc(1,1),&
            tol      = 1e-5_rk,&
            msg      = "Control-coordinate getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0024


    subroutine forcad_nurbs_surface_0025(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS geometry getter",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Geometry getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0025


    subroutine forcad_nurbs_surface_0026(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline geometry getter",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Geometry getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0026


    subroutine forcad_nurbs_surface_0027(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS geometry-point getter",&
            res      = nurbs%get_Xg(1),&
            expected = Xg(1,:),&
            tol      = 1e-5_rk,&
            msg      = "Geometry-point getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0027


    subroutine forcad_nurbs_surface_0028(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline geometry-point getter",&
            res      = bsp%get_Xg(1),&
            expected = Xgb(1,:),&
            tol      = 1e-5_rk,&
            msg      = "Geometry-point getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0028


    subroutine forcad_nurbs_surface_0029(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS geometry-coordinate getter",&
            res      = nurbs%get_Xg(1,1),&
            expected = Xg(1,1),&
            tol      = 1e-5_rk,&
            msg      = "Geometry-coordinate getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0029


    subroutine forcad_nurbs_surface_0030(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline geometry-coordinate getter",&
            res      = bsp%get_Xg(1,1),&
            expected = Xgb(1,1),&
            tol      = 1e-5_rk,&
            msg      = "Geometry-coordinate getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0030


    subroutine forcad_nurbs_surface_0031(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS weight-vector getter",&
            res      = nurbs%get_Wc(),&
            expected = Wc,&
            tol      = 1e-5_rk,&
            msg      = "Weight-vector getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0031


    subroutine forcad_nurbs_surface_0032(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS weight getter",&
            res      = nurbs%get_Wc(1),&
            expected = Wc(1),&
            tol      = 1e-5_rk,&
            msg      = "Weight getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0032


    subroutine forcad_nurbs_surface_0033(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS directional knot-vector getter",&
            res      = nurbs%get_knot(1),&
            expected = knot1,&
            tol      = 1e-5_rk,&
            msg      = "Directional knot-vector getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0033


    subroutine forcad_nurbs_surface_0034(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline directional knot-vector getter",&
            res      = bsp%get_knot(1),&
            expected = knot1,&
            tol      = 1e-5_rk,&
            msg      = "Directional knot-vector getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0034


    subroutine forcad_nurbs_surface_0035(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS knot getter",&
            res      = nurbs%get_knot(1,1),&
            expected = knot1(1),&
            tol      = 1e-5_rk,&
            msg      = "The NURBS knot getter result does not match the expected value.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0035


    subroutine forcad_nurbs_surface_0036(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline knot getter",&
            res      = bsp%get_knot(1,1),&
            expected = knot1(1),&
            tol      = 1e-5_rk,&
            msg      = "Knot getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0036


    subroutine forcad_nurbs_surface_0037(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS directional degree getter",&
            res      = nurbs%get_degree(1),&
            expected = 1,&
            msg      = "Directional degree getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0037


    subroutine forcad_nurbs_surface_0038(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline directional degree getter",&
            res      = bsp%get_degree(1),&
            expected = 1,&
            msg      = "Directional degree getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0038


    subroutine forcad_nurbs_surface_0039(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS knot multiplicity getter",&
            res      = nurbs%get_multiplicity(1),&
            expected = [2,2],&
            msg      = "Knot multiplicity getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0039


    subroutine forcad_nurbs_surface_0040(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline knot multiplicity getter",&
            res      = bsp%get_multiplicity(1),&
            expected = [2,2],&
            msg      = "Knot multiplicity getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0040


    subroutine forcad_nurbs_surface_0041(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS knot continuity getter",&
            res      = nurbs%get_continuity(1),&
            expected = [-1,-1],&
            msg      = "Knot continuity getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0041


    subroutine forcad_nurbs_surface_0042(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline knot continuity getter",&
            res      = bsp%get_continuity(1),&
            expected = [-1,-1],&
            msg      = "Knot continuity getter is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0042


    subroutine forcad_nurbs_surface_0043(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS control-net shape",&
            res      = nurbs%get_nc(),&
            expected = [2, 2],&
            msg      = "Control-net shape is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0043


    subroutine forcad_nurbs_surface_0044(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline control-net shape",&
            res      = bsp%get_nc(),&
            expected = [2, 2],&
            msg      = "Control-net shape is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0044


    subroutine forcad_nurbs_surface_0045(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS recomputed control-net shape",&
            res      = nurbs%get_nc(),&
            expected = [2, 2],&
            msg      = "Recomputed control-net shape is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0045


    subroutine forcad_nurbs_surface_0046(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline recomputed control-net shape",&
            res      = bsp%get_nc(),&
            expected = [2, 2],&
            msg      = "Recomputed control-net shape is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0046


    subroutine forcad_nurbs_surface_0047(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS custom control-net visualization connectivity",&
            res      = nurbs%get_elem_Xc_vis(),&
            expected = elemConn,&
            msg      = "Custom control-net visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0047


    subroutine forcad_nurbs_surface_0048(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS default control-net visualization connectivity",&
            res      = nurbs%get_elem_Xc_vis(),&
            expected = elemConn,&
            msg      = "Default control-net visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0048


    subroutine forcad_nurbs_surface_0049(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline custom control-net visualization connectivity",&
            res      = bsp%get_elem_Xc_vis(),&
            expected = elemConn,&
            msg      = "Custom control-net visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0049


    subroutine forcad_nurbs_surface_0050(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline default control-net visualization connectivity",&
            res      = bsp%get_elem_Xc_vis(),&
            expected = elemConn,&
            msg      = "Default control-net visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0050


    subroutine forcad_nurbs_surface_0051(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS custom geometry visualization connectivity",&
            res      = nurbs%get_elem_Xg_vis(),&
            expected = elemConn,&
            msg      = "Custom geometry visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0051


    subroutine forcad_nurbs_surface_0052(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS default geometry visualization connectivity",&
            res      = nurbs%get_elem_Xg_vis(),&
            expected = elemConn,&
            msg      = "Default geometry visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0052


    subroutine forcad_nurbs_surface_0053(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline custom geometry visualization connectivity",&
            res      = bsp%get_elem_Xg_vis(),&
            expected = elemConn,&
            msg      = "Custom geometry visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0053


    subroutine forcad_nurbs_surface_0054(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline default geometry visualization connectivity",&
            res      = bsp%get_elem_Xg_vis(),&
            expected = elemConn,&
            msg      = "Default geometry visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0054


    subroutine forcad_nurbs_surface_0055(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS analysis element connectivity",&
            res      = nurbs%get_elem(),&
            expected = elemConn,&
            msg      = "Analysis element connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0055


    subroutine forcad_nurbs_surface_0056(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline analysis element connectivity",&
            res      = bsp%get_elem(),&
            expected = elemConn,&
            msg      = "Analysis element connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0056


    subroutine forcad_nurbs_surface_0057(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS modified-control geometry recreation",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Modified-control geometry recreation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0057


    subroutine forcad_nurbs_surface_0058(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline modified-control geometry recreation",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Modified-control geometry recreation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0058


    subroutine forcad_nurbs_surface_0059(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:)
        real(rk), allocatable :: Tgc1(:)
        real(rk), allocatable :: Tgc1b(:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS boundary active basis values",&
            res      = Tgc1e,&
            expected = Tgc1(1:3),&
            tol      = 1e-5_rk,&
            msg      = "Boundary active basis values are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0059


    subroutine forcad_nurbs_surface_0060(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:)
        real(rk), allocatable :: Tgc1(:)
        real(rk), allocatable :: Tgc1b(:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline boundary active basis values",&
            res      = Tgc1be,&
            expected = Tgc1b(1:3),&
            tol      = 1e-5_rk,&
            msg      = "Boundary active basis values are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0060


    subroutine forcad_nurbs_surface_0061(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:)
        real(rk), allocatable :: Tgc1(:)
        real(rk), allocatable :: Tgc1b(:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS boundary element basis selection",&
            res      = maxval(abs(Tgc1e - [Tgc1(1), Tgc1(4)])),&
            expected = 0.0_rk,&
            tol      = 1e-5_rk,&
            msg      = "Boundary element basis selection is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0061


    subroutine forcad_nurbs_surface_0062(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:)
        real(rk), allocatable :: Tgc1(:)
        real(rk), allocatable :: Tgc1b(:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline boundary element basis selection",&
            res      = maxval(abs(Tgc1be - [Tgc1b(1), Tgc1b(4)])),&
            expected = 0.0_rk,&
            tol      = 1e-5_rk,&
            msg      = "Boundary element basis selection is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0062


    subroutine forcad_nurbs_surface_0063(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS control-net x-rotation round trip",&
            res      = nurbs%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net x-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0063


    subroutine forcad_nurbs_surface_0064(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline control-net x-rotation round trip",&
            res      = bsp%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net x-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0064


    subroutine forcad_nurbs_surface_0065(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS control-net y-rotation round trip",&
            res      = nurbs%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net y-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0065


    subroutine forcad_nurbs_surface_0066(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline control-net y-rotation round trip",&
            res      = bsp%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net y-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0066


    subroutine forcad_nurbs_surface_0067(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS control-net z-rotation round trip",&
            res      = nurbs%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net z-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0067


    subroutine forcad_nurbs_surface_0068(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline control-net z-rotation round trip",&
            res      = bsp%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net z-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0068


    subroutine forcad_nurbs_surface_0069(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS geometry x-rotation round trip",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Geometry x-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0069


    subroutine forcad_nurbs_surface_0070(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline geometry x-rotation round trip",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Geometry x-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0070


    subroutine forcad_nurbs_surface_0071(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS geometry y-rotation round trip",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Geometry y-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0071


    subroutine forcad_nurbs_surface_0072(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline geometry y-rotation round trip",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Geometry y-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0072


    subroutine forcad_nurbs_surface_0073(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS geometry z-rotation round trip",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Geometry z-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0073


    subroutine forcad_nurbs_surface_0074(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline geometry z-rotation round trip",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Geometry z-rotation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0074


    subroutine forcad_nurbs_surface_0075(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS control-net translation round trip",&
            res      = nurbs%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net translation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0075


    subroutine forcad_nurbs_surface_0076(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline control-net translation round trip",&
            res      = bsp%get_Xc(),&
            expected = Xc,&
            tol      = 1e-5_rk,&
            msg      = "Control-net translation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0076


    subroutine forcad_nurbs_surface_0077(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS geometry translation round trip",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Geometry translation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0077


    subroutine forcad_nurbs_surface_0078(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline geometry translation round trip",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Geometry translation round trip is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0078


    subroutine forcad_nurbs_surface_0079(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS knot insertion geometry preservation",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Knot insertion geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0079


    subroutine forcad_nurbs_surface_0080(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline knot insertion geometry preservation",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Knot insertion geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0080


    subroutine forcad_nurbs_surface_0081(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS degree elevation geometry preservation",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Degree elevation geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0081


    subroutine forcad_nurbs_surface_0082(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline degree elevation geometry preservation",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Degree elevation geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0082


    subroutine forcad_nurbs_surface_0083(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call nurbs%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call bsp%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call bsp%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS knot removal geometry preservation",&
            res      = nurbs%get_Xg(),&
            expected = Xg,&
            tol      = 1e-5_rk,&
            msg      = "Knot removal geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0083


    subroutine forcad_nurbs_surface_0084(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call nurbs%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call bsp%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call bsp%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline knot removal geometry preservation",&
            res      = bsp%get_Xg(),&
            expected = Xgb,&
            tol      = 1e-5_rk,&
            msg      = "Knot removal geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0084


    subroutine forcad_nurbs_surface_0085(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call nurbs%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call bsp%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call bsp%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%set_tetragon([2.0_rk, 2.0_rk], [2,2])
        call bsp%set_tetragon([2.0_rk, 2.0_rk], [2,2], [1.0_rk,1.0_rk,0.9_rk,0.9_rk])
        call nurbs%set_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_half_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_C([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)

        call nurbs%set_tetragon([2.0_rk, 3.0_rk], [3,2])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "tetragon surface control-net shape",&
            res      = nurbs%get_nc(),&
            expected = [3,2],&
            msg      = "Tetragon surface control-net shape is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0085


    subroutine forcad_nurbs_surface_0086(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call nurbs%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call bsp%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call bsp%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%set_tetragon([2.0_rk, 2.0_rk], [2,2])
        call bsp%set_tetragon([2.0_rk, 2.0_rk], [2,2], [1.0_rk,1.0_rk,0.9_rk,0.9_rk])
        call nurbs%set_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_half_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_C([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)

        call nurbs%set_tetragon([2.0_rk, 3.0_rk], [3,2])
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "tetragon surface final control point",&
            res      = nurbs%get_Xc(6),&
            expected = [2.0_rk, 3.0_rk, 0.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Tetragon surface final control point is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0086


    subroutine forcad_nurbs_surface_0087(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call nurbs%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call bsp%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call bsp%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%set_tetragon([2.0_rk, 2.0_rk], [2,2])
        call bsp%set_tetragon([2.0_rk, 2.0_rk], [2,2], [1.0_rk,1.0_rk,0.9_rk,0.9_rk])
        call nurbs%set_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_half_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_C([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)

        call nurbs%set_tetragon([2.0_rk, 3.0_rk], [3,2])

        call nurbs%set_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "ring surface control-net shape",&
            res      = nurbs%get_nc(),&
            expected = [7,2],&
            msg      = "Ring surface control-net shape is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0087


    subroutine forcad_nurbs_surface_0088(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call nurbs%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call bsp%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call bsp%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%set_tetragon([2.0_rk, 2.0_rk], [2,2])
        call bsp%set_tetragon([2.0_rk, 2.0_rk], [2,2], [1.0_rk,1.0_rk,0.9_rk,0.9_rk])
        call nurbs%set_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_half_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_C([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)

        call nurbs%set_tetragon([2.0_rk, 3.0_rk], [3,2])

        call nurbs%set_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "ring surface rational state",&
            res      = nurbs%is_rational(),&
            expected = .true.,&
            msg      = "Ring surface rational state is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0088


    subroutine forcad_nurbs_surface_0089(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: i
        type(nurbs_surface) :: nurbs, bsp
        real(rk) :: knot1(4), knot2(4), area, areab
        real(rk), allocatable :: Xc(:,:), Wc(:), Xg(:,:), Xgb(:,:)
        integer, allocatable :: elemConn(:,:)
        real(rk), allocatable :: Tgc(:,:), dTgc(:,:,:), Tgcb(:,:), dTgcb(:,:,:), d2Tgc(:,:,:), d2Tgcb(:,:,:)
        real(rk), allocatable :: Tgc1(:), dTgc1(:,:), Tgc1b(:), dTgc1b(:,:), d2Tgc1(:,:), d2Tgc1b(:,:)
        real(rk), allocatable :: Tgc1e(:), Tgc1be(:)
        real(rk) :: nearest_Xg(3), nearest_Xt(2)
        integer :: id

        allocate(Xc(4, 3))
        Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc(2,:) = [5.0_rk, 0.0_rk, 0.0_rk]
        Xc(3,:) = [0.0_rk, 5.0_rk, 0.0_rk]
        Xc(4,:) = [5.0_rk, 5.0_rk, 0.0_rk]

        allocate(Wc(size(Xc, 1)))
        Wc = 1.0_rk
        Wc(2) = 0.9_rk

        knot1 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call nurbs%set(knot1, knot2, Xc, Wc)
        call bsp%set(knot1, knot2, Xc)

        call nurbs%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc(), Wc=nurbs%get_Wc())
        call bsp%set(degree=nurbs%get_degree(), nc=nurbs%get_nc(), Xc=nurbs%get_Xc())

        call nurbs%create(20, 20)
        call bsp%create(20, 20)

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_area(area)
        call bsp%cmp_area(areab)

        call nurbs%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call bsp%nearest_point([0.0_rk, 0.0_rk, 0.5_rk], nearest_Xg, nearest_Xt, id)

        call nurbs%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        call bsp%nearest_point2([0.0_rk, 0.0_rk, 0.5_rk], 1e-10_rk, 10, nearest_Xt, nearest_Xg)

        Xg = nurbs%get_Xg()
        Xgb = bsp%get_Xg()

        call nurbs%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc, Wc)
        call bsp%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1,1], [-1, -1], [-1, -1], Xc)

        call nurbs%set([2,2], Xc, Wc)
        call bsp%set([2,2], Xc)

        call nurbs%create(Xt1 = nurbs%get_Xt(1), Xt2 = nurbs%get_Xt(2))
        call bsp%create(Xt1 = bsp%get_Xt(1), Xt2 = bsp%get_Xt(2))

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%cmp_nc()
        call bsp%cmp_nc()

        elemConn = nurbs%cmp_elem_Xc_vis([1,1])
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xc_vis()
        call nurbs%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis([1,1])
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xc_vis()
        call bsp%set_elem_Xc_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem_Xg_vis([1,1])
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = nurbs%cmp_elem_Xg_vis()
        call nurbs%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis([1,1])
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem_Xg_vis()
        call bsp%set_elem_Xg_vis(elemConn)
        deallocate(elemConn)

        elemConn = nurbs%cmp_elem()
        call nurbs%set_elem(elemConn)
        deallocate(elemConn)
        elemConn = bsp%cmp_elem()
        call bsp%set_elem(elemConn)
        deallocate(elemConn)

        call nurbs%modify_Xc(Xc(1,1), 1,1)
        call bsp%modify_Xc(Xc(1,1), 1,1)

        call nurbs%modify_Wc(Wc(1),1)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%basis(res1=20, res2=20, Tgc=Tgc)
        call bsp%basis(res1=20, res2=20, Tgc=Tgc)

        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1e, elem=[1,2,3])
        call bsp%basis(Xt=[0.0_rk, 0.0_rk], Tgc=Tgc1be, elem=[1,2,3])
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1)
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1b)
        call nurbs%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1e, elem=[1,4])
        call bsp%basis(Xt=[0.25_rk, 0.5_rk], Tgc=Tgc1be, elem=[1,4])

        call nurbs%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)
        call bsp%basis(Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Tgc=Tgc)

        call nurbs%derivative(res1=20, res2=20, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(res1=20, res2=20, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1, Tgc=Tgc1, elem=[1,2,3])
        call bsp%derivative(Xt=[0.0_rk,0.0_rk], dTgc=dTgc1b, Tgc=Tgc1b, elem=[1,2,3])

        call nurbs%derivative2(res1=20, res2=20, d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(res1=20, res2=20, d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgc, dTgc=dTgc, Tgc=Tgc)
        call bsp%derivative2(&
            Xt1=[(real(i-1, rk) / real(20-1, rk), i=1, 20)], Xt2=[(real(i-1, rk) / real(20-1, rk), i=1, 20)],&
            d2Tgc=d2Tgcb, dTgc=dTgcb, Tgc=Tgcb)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1, dTgc=dTgc1, Tgc=Tgc1)
        call bsp%derivative2(Xt=[0.0_rk,0.0_rk], d2Tgc=d2Tgc1b, dTgc=dTgc1b, Tgc=Tgc1b)

        call nurbs%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xc(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xc(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xc(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xc(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xc(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xc(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call bsp%rotate_Xg(45.0_rk, 0.0_rk, 0.0_rk)
        call bsp%rotate_Xg(-45.0_rk, 0.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call nurbs%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call bsp%rotate_Xg(0.0_rk, 45.0_rk, 0.0_rk)
        call bsp%rotate_Xg(0.0_rk, -45.0_rk, 0.0_rk)

        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call nurbs%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call bsp%rotate_Xg(0.0_rk, 0.0_rk, 45.0_rk)
        call bsp%rotate_Xg(0.0_rk, 0.0_rk, -45.0_rk)

        call nurbs%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xc([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xc([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call nurbs%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call bsp%translate_Xg([5.0_rk, 5.0_rk, 5.0_rk])
        call bsp%translate_Xg([-5.0_rk, -5.0_rk, -5.0_rk])

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call bsp%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")

        call nurbs%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call nurbs%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call bsp%insert_knots(1, [0.25_rk, 0.75_rk], [1,1])
        call bsp%insert_knots(2, [0.25_rk, 0.75_rk], [1,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%elevate_degree(1, 2)
        call nurbs%elevate_degree(2, 2)

        call bsp%elevate_degree(1, 2)
        call bsp%elevate_degree(2, 2)

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call nurbs%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call bsp%remove_knots(1, [0.25_rk, 0.75_rk], [2,1])
        call bsp%remove_knots(2, [0.25_rk, 0.75_rk], [2,1])

        call nurbs%create()
        call bsp%create()

        call nurbs%export_Xc(output_dir//"test_nurbs_surface_Xc.vtk")
        call bsp%export_Xc(output_dir//"test_bsp_surface_Xc.vtk")

        call nurbs%export_Xg(output_dir//"test_nurbs_surface_Xg.vtk")
        call bsp%export_Xg(output_dir//"test_bsp_surface_Xg.vtk")

        call nurbs%export_Xth(output_dir//"test_nurbs_surface_Xth.vtk")
        call bsp%export_Xth(output_dir//"test_bsp_surface_Xth.vtk")

        call nurbs%export_iges(output_dir//"test_nurbs_surface.iges")
        call bsp%export_iges(output_dir//"test_bsp_surface.iges")

        call nurbs%set_tetragon([2.0_rk, 2.0_rk], [2,2])
        call bsp%set_tetragon([2.0_rk, 2.0_rk], [2,2], [1.0_rk,1.0_rk,0.9_rk,0.9_rk])
        call nurbs%set_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_half_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%set_C([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)

        call nurbs%set_tetragon([2.0_rk, 3.0_rk], [3,2])

        call nurbs%set_ring([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)

        call nurbs%set_C([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk, 2.0_rk)
        call nurbs%err%print()
        call bsp%err%print()

        call ut%test(ti)%check(&
            name     = "C-shaped surface control-net shape",&
            res      = nurbs%get_nc(),&
            expected = [5,2],&
            msg      = "C-shaped surface control-net shape is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0089


    subroutine forcad_nurbs_surface_0090(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: bsp_fit
        integer :: j, n(2), ndata
        real(rk), parameter :: pi = acos(-1.0_rk)
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt(:,:), Xdata(:,:), Xg_eval(:,:)
        real(rk) :: err1, err2, err3, rms

        n = [6,6]
        allocate(Xt1(n(1)), Xt2(n(2)))
        do concurrent (j = 1: n(1))
            Xt1(j) = real(j-1, rk)/real(n(1)-1, rk)
        end do
        do concurrent (j = 1: n(2))
            Xt2(j) = real(j-1, rk)/real(n(2)-1, rk)
        end do
        call ndgrid(Xt1, Xt2, Xt)

        ndata = n(1)*n(2)
        allocate(Xdata(ndata, 3))
        do j = 1, ndata
            Xdata(j,1) = Xt(j,1)
            Xdata(j,2) = Xt(j,2)
            Xdata(j,3) = 0.1_rk * sin(2.0_rk*pi*Xt(j,1)) * cos(2.0_rk*pi*Xt(j,2))
        end do

        call bsp_fit%set(&
            degree      = [2, 2],&
            Xth_dir1    = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk],&
            Xth_dir2    = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk],&
            continuity1 = [ -1   ,   1    ,   1   ,   1    ,  -1   ],&
            continuity2 = [ -1   ,   1    ,   1   ,   1    ,  -1   ])

        call bsp_fit%lsq_fit_bspline(Xt, Xdata, n)
        call bsp_fit%create(n(1), n(2))
        Xg_eval = bsp_fit%get_Xg()

        err1 = norm2(Xg_eval(:,1) - Xdata(:,1)) / norm2(Xdata(:,1))
        err2 = norm2(Xg_eval(:,2) - Xdata(:,2)) / norm2(Xdata(:,2))
        err3 = norm2(Xg_eval(:,3) - Xdata(:,3)) / norm2(Xdata(:,3))
        rms  = sqrt((err1**2 + err2**2 + err3**2)/3.0_rk)
        call bsp_fit%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline surface least-squares fit",&
            res      = rms,&
            expected = 0.0_rk,&
            tol      = 1e-6_rk,&
            msg      = "Surface least-squares fit is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0090


    subroutine forcad_nurbs_surface_0091(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nonopen
        real(rk), allocatable :: Xc_nonopen(:,:)
        real(rk), allocatable :: Xt_nonopen(:)
        real(rk) :: knot_nonopen(7)
        integer :: ii, jj, idx

        allocate(Xc_nonopen(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = (jj - 1)*4 + ii
                Xc_nonopen(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), 0.0_rk]
            end do
        end do
        knot_nonopen = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]

        call nonopen%set(knot_nonopen, knot_nonopen, Xc_nonopen, degree=[2, 2])
        call nonopen%create(5, 5)
        Xt_nonopen = nonopen%get_Xt(1)
        call nonopen%err%print()

        call ut%test(ti)%check(&
            name     = "unclamped surface degree",&
            res      = nonopen%get_degree(),&
            expected = [2, 2],&
            msg      = "Unclamped surface degree is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0091


    subroutine forcad_nurbs_surface_0092(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nonopen
        real(rk), allocatable :: Xc_nonopen(:,:)
        real(rk), allocatable :: Xt_nonopen(:)
        real(rk) :: knot_nonopen(7)
        integer :: ii, jj, idx

        allocate(Xc_nonopen(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = (jj - 1)*4 + ii
                Xc_nonopen(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), 0.0_rk]
            end do
        end do
        knot_nonopen = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]

        call nonopen%set(knot_nonopen, knot_nonopen, Xc_nonopen, degree=[2, 2])
        call nonopen%create(5, 5)
        Xt_nonopen = nonopen%get_Xt(1)
        call nonopen%err%print()

        call ut%test(ti)%check(&
            name     = "unclamped surface control-net shape",&
            res      = nonopen%get_nc(),&
            expected = [4, 4],&
            msg      = "Unclamped surface control-net shape is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0092


    subroutine forcad_nurbs_surface_0093(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nonopen
        real(rk), allocatable :: Xc_nonopen(:,:)
        real(rk), allocatable :: Xt_nonopen(:)
        real(rk) :: knot_nonopen(7)
        integer :: ii, jj, idx

        allocate(Xc_nonopen(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = (jj - 1)*4 + ii
                Xc_nonopen(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), 0.0_rk]
            end do
        end do
        knot_nonopen = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]

        call nonopen%set(knot_nonopen, knot_nonopen, Xc_nonopen, degree=[2, 2])
        call nonopen%create(5, 5)
        Xt_nonopen = nonopen%get_Xt(1)
        call nonopen%err%print()

        call ut%test(ti)%check(&
            name     = "unclamped surface active domain",&
            res      = [Xt_nonopen(1), Xt_nonopen(size(Xt_nonopen))],&
            expected = [2.0_rk, 4.0_rk],&
            tol      = 1e-5_rk,&
            msg      = "Unclamped surface active domain is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0093


    subroutine forcad_nurbs_surface_0094(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nonopen
        real(rk), allocatable :: Xc_nonopen(:,:)
        real(rk), allocatable :: Xt_nonopen(:)
        real(rk), allocatable :: Tgc_nonopen(:)
        real(rk) :: knot_nonopen(7), pt(2)
        integer :: ii, jj, idx

        allocate(Xc_nonopen(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = (jj - 1)*4 + ii
                Xc_nonopen(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), 0.0_rk]
            end do
        end do
        knot_nonopen = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]

        call nonopen%set(knot_nonopen, knot_nonopen, Xc_nonopen, degree=[2, 2])
        call nonopen%create(5, 5)
        Xt_nonopen = nonopen%get_Xt(1)

        pt = [2.5_rk, 3.5_rk]
        call nonopen%basis(pt, Tgc_nonopen)
        call nonopen%err%print()

        call ut%test(ti)%check(&
            name     = "unclamped surface partition of unity",&
            res      = sum(Tgc_nonopen),&
            expected = 1.0_rk,&
            tol      = 1e-5_rk,&
            msg      = "Unclamped surface partition of unity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0094


    subroutine forcad_nurbs_surface_0095(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nonopen
        real(rk), allocatable :: Xc_nonopen(:,:)
        real(rk), allocatable :: Xt_nonopen(:)
        real(rk), allocatable :: Tgc_nonopen(:)
        real(rk) :: knot_nonopen(7), pt(2)
        integer :: ii, jj, idx

        allocate(Xc_nonopen(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = (jj - 1)*4 + ii
                Xc_nonopen(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), 0.0_rk]
            end do
        end do
        knot_nonopen = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]

        call nonopen%set(knot_nonopen, knot_nonopen, Xc_nonopen, degree=[2, 2])
        call nonopen%create(5, 5)
        Xt_nonopen = nonopen%get_Xt(1)

        pt = [2.5_rk, 3.5_rk]
        call nonopen%basis(pt, Tgc_nonopen)

        pt = [1.5_rk, 2.5_rk]
        call nonopen%basis(pt, Tgc_nonopen)
        call nonopen%err%print()

        call ut%test(ti)%check(&
            name     = "inactive unclamped surface span basis",&
            res      = sum(Tgc_nonopen),&
            expected = 0.0_rk,&
            tol      = 1e-5_rk,&
            msg      = "Inactive unclamped surface span basis is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0095


    subroutine forcad_nurbs_surface_0096(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: nonopen
        real(rk), allocatable :: Xc_nonopen(:,:), Xt_nonopen(:), Tgc_nonopen(:), dTgc_nonopen(:,:)
        real(rk) :: knot_nonopen(7), pt(2)
        integer :: ii, jj, idx

        allocate(Xc_nonopen(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = (jj - 1)*4 + ii
                Xc_nonopen(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), 0.0_rk]
            end do
        end do
        knot_nonopen = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]

        call nonopen%set(knot_nonopen, knot_nonopen, Xc_nonopen, degree=[2, 2])
        call nonopen%create(5, 5)
        Xt_nonopen = nonopen%get_Xt(1)

        pt = [2.5_rk, 3.5_rk]
        call nonopen%basis(pt, Tgc_nonopen)

        pt = [1.5_rk, 2.5_rk]
        call nonopen%basis(pt, Tgc_nonopen)

        pt = [2.5_rk, 3.5_rk]
        call nonopen%derivative(pt, dTgc_nonopen, Tgc_nonopen, elem=[0, 17])
        call nonopen%err%print()

        call ut%test(ti)%check(&
            name     = "out-of-domain unclamped surface derivatives",&
            res      = max(maxval(abs(Tgc_nonopen)), maxval(abs(dTgc_nonopen))),&
            expected = 0.0_rk,&
            tol      = 1e-5_rk,&
            msg      = "Out-of-domain unclamped surface derivatives are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0096


    subroutine forcad_nurbs_surface_0097(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: rational
        real(rk), allocatable :: Xc_out(:,:), Wc_out(:), Xg_out(:), Tgc_out(:)
        real(rk) :: kout(4)

        allocate(Xc_out(4, 3), Wc_out(4))
        Xc_out(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_out(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xc_out(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_out(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Wc_out = [1.0_rk, 0.9_rk, 1.0_rk, 1.0_rk]
        kout = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call rational%set(kout, kout, Xc_out, Wc_out)
        Xg_out = rational%cmp_Xg([-0.25_rk, 0.0_rk])
        call rational%basis([-0.25_rk, 0.0_rk], Tgc_out)
        call rational%err%print()

        call ut%test(ti)%check(&
            name     = "out-of-domain surface geometry",&
            res      = all(abs(Xg_out) <= 1e-5_rk),&
            expected = .true.,&
            msg      = "Out-of-domain surface geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0097


    subroutine forcad_nurbs_surface_0098(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: rational
        real(rk), allocatable :: Xc_out(:,:), Wc_out(:), Xg_out(:), Tgc_out(:)
        real(rk) :: kout(4)

        allocate(Xc_out(4, 3), Wc_out(4))
        Xc_out(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_out(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xc_out(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_out(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Wc_out = [1.0_rk, 0.9_rk, 1.0_rk, 1.0_rk]
        kout = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call rational%set(kout, kout, Xc_out, Wc_out)
        Xg_out = rational%cmp_Xg([-0.25_rk, 0.0_rk])
        call rational%basis([-0.25_rk, 0.0_rk], Tgc_out)
        call rational%err%print()

        call ut%test(ti)%check(&
            name     = "out-of-domain surface basis",&
            res      = all(abs(Tgc_out) <= 1e-5_rk),&
            expected = .true.,&
            msg      = "Out-of-domain surface basis is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0098


    subroutine forcad_nurbs_surface_0099(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: repeated
        real(rk), allocatable :: Xc_repeated(:,:)
        real(rk), allocatable :: Xt_repeated(:)
        real(rk) :: knot_repeated(9)
        integer :: ii, jj, idx

        allocate(Xc_repeated(36, 3), source=0.0_rk)
        do jj = 1, 6
            do ii = 1, 6
                idx = ii + (jj - 1)*6
                Xc_repeated(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), 0.1_rk*real((ii - 1)*(jj - 1), rk)]
            end do
        end do
        knot_repeated = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 3.0_rk, 3.0_rk, 4.0_rk, 6.0_rk, 9.0_rk]

        call repeated%set(knot_repeated, knot_repeated, Xc_repeated, degree=[2, 2])
        call repeated%create(5, 5)
        Xt_repeated = repeated%get_Xt(1)
        call repeated%err%print()

        call ut%test(ti)%check(&
            name     = "repeated-knot surface active domain",&
            res      = [Xt_repeated(1), Xt_repeated(size(Xt_repeated))],&
            expected = [2.0_rk, 4.0_rk],&
            tol      = 1.0e-10_rk,&
            msg      = "Repeated-knot surface active domain is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0099


    subroutine forcad_nurbs_surface_0100(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: repeated
        real(rk), allocatable :: Xc_repeated(:,:), Xt_repeated(:), Tgc_repeated(:)
        real(rk) :: knot_repeated(9), pt(2)
        integer :: ii, jj, idx

        allocate(Xc_repeated(36, 3), source=0.0_rk)
        do jj = 1, 6
            do ii = 1, 6
                idx = ii + (jj - 1)*6
                Xc_repeated(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), 0.1_rk*real((ii - 1)*(jj - 1), rk)]
            end do
        end do
        knot_repeated = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 3.0_rk, 3.0_rk, 4.0_rk, 6.0_rk, 9.0_rk]

        call repeated%set(knot_repeated, knot_repeated, Xc_repeated, degree=[2, 2])
        call repeated%create(5, 5)
        Xt_repeated = repeated%get_Xt(1)

        pt = [2.5_rk, 3.25_rk]
        call repeated%basis(pt, Tgc_repeated)
        call repeated%err%print()

        call ut%test(ti)%check(&
            name     = "repeated-knot surface partition of unity",&
            res      = sum(Tgc_repeated),&
            expected = 1.0_rk,&
            tol      = 1.0e-10_rk,&
            msg      = "Repeated-knot surface partition of unity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0100


    subroutine forcad_nurbs_surface_0101(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_ref, surface_scaled
        real(rk) :: knot_scale(4), pt(2)
        real(rk), allocatable :: Xc_scale(:,:), W_scale(:)
        real(rk), allocatable :: Xg_ref(:), Xg_scaled(:), T_ref(:), T_scaled(:), dT_ref(:,:), dT_scaled(:,:)

        allocate(Xc_scale(4, 3), W_scale(4))
        Xc_scale(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_scale(2,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xc_scale(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_scale(4,:) = [2.0_rk, 1.0_rk, 0.5_rk]
        W_scale = [1.0_rk, 0.7_rk, 1.3_rk, 0.9_rk]
        knot_scale = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        pt = [0.37_rk, 0.61_rk]

        call surface_ref%set(knot_scale, knot_scale, Xc_scale, W_scale)
        call surface_scaled%set(knot_scale, knot_scale, Xc_scale, 1.0e-20_rk*W_scale)
        Xg_ref = surface_ref%cmp_Xg(pt)
        Xg_scaled = surface_scaled%cmp_Xg(pt)
        call surface_ref%derivative(pt, dT_ref, T_ref)
        call surface_scaled%derivative(pt, dT_scaled, T_scaled)
        call surface_ref%err%print()
        call surface_scaled%err%print()

        call ut%test(ti)%check(&
            name     = "affine knot scaling surface invariance",&
            res      = maxval(abs(Xg_ref - Xg_scaled)) <= 1.0e-10_rk .and. maxval(abs(T_ref - T_scaled)) <= 1.0e-10_rk .and. &
                maxval(abs(dT_ref - dT_scaled)) <= 1.0e-10_rk,&
            expected = .true.,&
            msg      = "Affine knot scaling surface invariance is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0101


    subroutine forcad_nurbs_surface_0102(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_fd
        real(rk), allocatable :: Wc_fd(:), T0(:), Tm(:), Tp(:), dT0(:,:), dTm(:,:), dTp(:,:)
        real(rk), allocatable :: d2T0(:,:), d2Tm(:,:), d2Tp(:,:), cfd(:,:), cfd2(:,:)
        real(rk) :: h, pt(2), pm(2), pp(2)
        integer :: dir

        Wc_fd = [1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, &
            1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk]
        h = 1.0e-6_rk
        pt = [0.5_rk, 0.3_rk]

        call surface_fd%set_tetragon(L=[5.0_rk, 8.0_rk], nc=[4,4], Wc=Wc_fd)
        call surface_fd%derivative2(Xt=pt, d2Tgc=d2T0, dTgc=dT0, Tgc=T0)
        allocate(cfd(size(T0),2), cfd2(size(d2T0,1),size(d2T0,2)))
        do dir = 1, 2
            pm = pt
            pp = pt
            pm(dir) = pm(dir) - h
            pp(dir) = pp(dir) + h
            call surface_fd%derivative2(Xt=pm, d2Tgc=d2Tm, dTgc=dTm, Tgc=Tm)
            call surface_fd%derivative2(Xt=pp, d2Tgc=d2Tp, dTgc=dTp, Tgc=Tp)
            cfd(:,dir) = (Tp - Tm)/(2.0_rk*h)
            cfd2(:,dir) = reshape((dTp - dTm)/(2.0_rk*h), [size(d2T0,1)])
        end do
        call surface_fd%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS surface first-derivative finite difference",&
            res      = norm2(cfd - dT0),&
            expected = 0.0_rk,&
            tol      = 1.0e-7_rk,&
            msg      = "Surface first-derivative finite difference is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0102


    subroutine forcad_nurbs_surface_0103(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_fd
        real(rk), allocatable :: Wc_fd(:), T0(:), Tm(:), Tp(:), dT0(:,:), dTm(:,:), dTp(:,:)
        real(rk), allocatable :: d2T0(:,:), d2Tm(:,:), d2Tp(:,:), cfd(:,:), cfd2(:,:)
        real(rk) :: h, pt(2), pm(2), pp(2)
        integer :: dir

        Wc_fd = [1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, &
            1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk]
        h = 1.0e-6_rk
        pt = [0.5_rk, 0.3_rk]

        call surface_fd%set_tetragon(L=[5.0_rk, 8.0_rk], nc=[4,4], Wc=Wc_fd)
        call surface_fd%derivative2(Xt=pt, d2Tgc=d2T0, dTgc=dT0, Tgc=T0)
        allocate(cfd(size(T0),2), cfd2(size(d2T0,1),size(d2T0,2)))
        do dir = 1, 2
            pm = pt
            pp = pt
            pm(dir) = pm(dir) - h
            pp(dir) = pp(dir) + h
            call surface_fd%derivative2(Xt=pm, d2Tgc=d2Tm, dTgc=dTm, Tgc=Tm)
            call surface_fd%derivative2(Xt=pp, d2Tgc=d2Tp, dTgc=dTp, Tgc=Tp)
            cfd(:,dir) = (Tp - Tm)/(2.0_rk*h)
            cfd2(:,dir) = reshape((dTp - dTm)/(2.0_rk*h), [size(d2T0,1)])
        end do
        call surface_fd%err%print()

        call ut%test(ti)%check(&
            name     = "NURBS surface second-derivative finite difference",&
            res      = norm2(cfd2 - d2T0),&
            expected = 0.0_rk,&
            tol      = 1.0e-6_rk,&
            msg      = "Surface second-derivative finite difference is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0103


    subroutine forcad_nurbs_surface_0104(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_fd
        real(rk), allocatable :: Wc_fd(:), T0(:), Tm(:), Tp(:), dT0(:,:), dTm(:,:), dTp(:,:)
        real(rk), allocatable :: d2T0(:,:), d2Tm(:,:), d2Tp(:,:), cfd(:,:), cfd2(:,:)
        real(rk) :: h, pt(2), pm(2), pp(2)
        integer :: dir

        Wc_fd = [1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, &
            1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk]
        h = 1.0e-6_rk
        pt = [0.5_rk, 0.3_rk]

        call surface_fd%set_tetragon(L=[5.0_rk, 8.0_rk], nc=[4,4], Wc=Wc_fd)
        call surface_fd%derivative2(Xt=pt, d2Tgc=d2T0, dTgc=dT0, Tgc=T0)
        allocate(cfd(size(T0),2), cfd2(size(d2T0,1),size(d2T0,2)))
        do dir = 1, 2
            pm = pt
            pp = pt
            pm(dir) = pm(dir) - h
            pp(dir) = pp(dir) + h
            call surface_fd%derivative2(Xt=pm, d2Tgc=d2Tm, dTgc=dTm, Tgc=Tm)
            call surface_fd%derivative2(Xt=pp, d2Tgc=d2Tp, dTgc=dTp, Tgc=Tp)
            cfd(:,dir) = (Tp - Tm)/(2.0_rk*h)
            cfd2(:,dir) = reshape((dTp - dTm)/(2.0_rk*h), [size(d2T0,1)])
        end do

        call surface_fd%finalize()
        call surface_fd%set_tetragon(L=[5.0_rk, 8.0_rk], nc=[4,4])
        call surface_fd%derivative2(Xt=pt, d2Tgc=d2T0, dTgc=dT0, Tgc=T0)
        do dir = 1, 2
            pm = pt
            pp = pt
            pm(dir) = pm(dir) - h
            pp(dir) = pp(dir) + h
            call surface_fd%derivative2(Xt=pm, d2Tgc=d2Tm, dTgc=dTm, Tgc=Tm)
            call surface_fd%derivative2(Xt=pp, d2Tgc=d2Tp, dTgc=dTp, Tgc=Tp)
            cfd(:,dir) = (Tp - Tm)/(2.0_rk*h)
            cfd2(:,dir) = reshape((dTp - dTm)/(2.0_rk*h), [size(d2T0,1)])
        end do
        call surface_fd%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline surface first-derivative finite difference",&
            res      = norm2(cfd - dT0),&
            expected = 0.0_rk,&
            tol      = 1.0e-7_rk,&
            msg      = "Surface first-derivative finite difference is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0104


    subroutine forcad_nurbs_surface_0105(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_fd
        real(rk), allocatable :: Wc_fd(:), T0(:), Tm(:), Tp(:), dT0(:,:), dTm(:,:), dTp(:,:)
        real(rk), allocatable :: d2T0(:,:), d2Tm(:,:), d2Tp(:,:), cfd(:,:), cfd2(:,:)
        real(rk) :: h, pt(2), pm(2), pp(2)
        integer :: dir

        Wc_fd = [1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, &
            1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk]
        h = 1.0e-6_rk
        pt = [0.5_rk, 0.3_rk]

        call surface_fd%set_tetragon(L=[5.0_rk, 8.0_rk], nc=[4,4], Wc=Wc_fd)
        call surface_fd%derivative2(Xt=pt, d2Tgc=d2T0, dTgc=dT0, Tgc=T0)
        allocate(cfd(size(T0),2), cfd2(size(d2T0,1),size(d2T0,2)))
        do dir = 1, 2
            pm = pt
            pp = pt
            pm(dir) = pm(dir) - h
            pp(dir) = pp(dir) + h
            call surface_fd%derivative2(Xt=pm, d2Tgc=d2Tm, dTgc=dTm, Tgc=Tm)
            call surface_fd%derivative2(Xt=pp, d2Tgc=d2Tp, dTgc=dTp, Tgc=Tp)
            cfd(:,dir) = (Tp - Tm)/(2.0_rk*h)
            cfd2(:,dir) = reshape((dTp - dTm)/(2.0_rk*h), [size(d2T0,1)])
        end do

        call surface_fd%finalize()
        call surface_fd%set_tetragon(L=[5.0_rk, 8.0_rk], nc=[4,4])
        call surface_fd%derivative2(Xt=pt, d2Tgc=d2T0, dTgc=dT0, Tgc=T0)
        do dir = 1, 2
            pm = pt
            pp = pt
            pm(dir) = pm(dir) - h
            pp(dir) = pp(dir) + h
            call surface_fd%derivative2(Xt=pm, d2Tgc=d2Tm, dTgc=dTm, Tgc=Tm)
            call surface_fd%derivative2(Xt=pp, d2Tgc=d2Tp, dTgc=dTp, Tgc=Tp)
            cfd(:,dir) = (Tp - Tm)/(2.0_rk*h)
            cfd2(:,dir) = reshape((dTp - dTm)/(2.0_rk*h), [size(d2T0,1)])
        end do
        call surface_fd%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline surface second-derivative finite difference",&
            res      = norm2(cfd2 - d2T0),&
            expected = 0.0_rk,&
            tol      = 1.0e-6_rk,&
            msg      = "Surface second-derivative finite difference is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0105


    subroutine forcad_nurbs_surface_0106(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_ref
        real(rk), allocatable :: Xc_ref(:,:)
        real(rk), allocatable :: Xg_ref(:,:)
        real(rk) :: knot_ref(7), Xt_ref(4)
        integer :: ii, jj, idx

        allocate(Xc_ref(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = ii + (jj - 1)*4
                Xc_ref(idx, 1) = real(ii - 1, rk)
                Xc_ref(idx, 2) = real(jj - 1, rk)
                Xc_ref(idx, 3) = 0.1_rk*real((ii - 1)*(jj - 1), rk)
            end do
        end do
        knot_ref = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        Xt_ref = [2.0_rk, 2.4_rk, 3.1_rk, 4.0_rk]

        call surface_ref%set(knot_ref, knot_ref, Xc_ref, degree=[2, 2])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        Xg_ref = surface_ref%get_Xg()

        call surface_ref%insert_knots(1, [2.5_rk], [1])
        call surface_ref%insert_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        call surface_ref%err%print()

        call ut%test(ti)%check(&
            name     = "surface knot insertion geometry preservation",&
            res      = maxval(abs(surface_ref%get_Xg() - Xg_ref)),&
            expected = 0.0_rk,&
            tol      = 1.0e-10_rk,&
            msg      = "Surface knot insertion geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0106


    subroutine forcad_nurbs_surface_0107(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_ref
        real(rk), allocatable :: Xc_ref(:,:)
        real(rk), allocatable :: Xg_ref(:,:)
        real(rk) :: knot_ref(7), Xt_ref(4)
        integer :: ii, jj, idx

        allocate(Xc_ref(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = ii + (jj - 1)*4
                Xc_ref(idx, 1) = real(ii - 1, rk)
                Xc_ref(idx, 2) = real(jj - 1, rk)
                Xc_ref(idx, 3) = 0.1_rk*real((ii - 1)*(jj - 1), rk)
            end do
        end do
        knot_ref = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        Xt_ref = [2.0_rk, 2.4_rk, 3.1_rk, 4.0_rk]

        call surface_ref%set(knot_ref, knot_ref, Xc_ref, degree=[2, 2])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        Xg_ref = surface_ref%get_Xg()

        call surface_ref%insert_knots(1, [2.5_rk], [1])
        call surface_ref%insert_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%remove_knots(1, [2.5_rk], [1])
        call surface_ref%remove_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        call surface_ref%err%print()

        call ut%test(ti)%check(&
            name     = "surface insertion-removal geometry preservation",&
            res      = maxval(abs(surface_ref%get_Xg() - Xg_ref)),&
            expected = 0.0_rk,&
            tol      = 1.0e-10_rk,&
            msg      = "Surface insertion-removal geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0107


    subroutine forcad_nurbs_surface_0108(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_ref
        real(rk), allocatable :: Xc_ref(:,:), Xg_ref(:,:), Xt1_after(:), Xt2_after(:)
        real(rk) :: knot_ref(7), Xt_ref(4)
        integer :: ii, jj, idx

        allocate(Xc_ref(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = ii + (jj - 1)*4
                Xc_ref(idx, 1) = real(ii - 1, rk)
                Xc_ref(idx, 2) = real(jj - 1, rk)
                Xc_ref(idx, 3) = 0.1_rk*real((ii - 1)*(jj - 1), rk)
            end do
        end do
        knot_ref = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        Xt_ref = [2.0_rk, 2.4_rk, 3.1_rk, 4.0_rk]

        call surface_ref%set(knot_ref, knot_ref, Xc_ref, degree=[2, 2])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        Xg_ref = surface_ref%get_Xg()

        call surface_ref%insert_knots(1, [2.5_rk], [1])
        call surface_ref%insert_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%remove_knots(1, [2.5_rk], [1])
        call surface_ref%remove_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%elevate_degree(1, 1)
        call surface_ref%elevate_degree(2, 1)
        call surface_ref%create(res1=4, res2=4)
        Xt1_after = surface_ref%get_Xt(1)
        Xt2_after = surface_ref%get_Xt(2)
        call surface_ref%err%print()

        call ut%test(ti)%check(&
            name     = "elevated surface direction-one domain",&
            res      = [Xt1_after(1), Xt1_after(size(Xt1_after))],&
            expected = [2.0_rk, 4.0_rk],&
            tol      = 1.0e-10_rk,&
            msg      = "Elevated surface direction-one domain is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0108


    subroutine forcad_nurbs_surface_0109(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_ref
        real(rk), allocatable :: Xc_ref(:,:), Xg_ref(:,:), Xt1_after(:), Xt2_after(:)
        real(rk) :: knot_ref(7), Xt_ref(4)
        integer :: ii, jj, idx

        allocate(Xc_ref(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = ii + (jj - 1)*4
                Xc_ref(idx, 1) = real(ii - 1, rk)
                Xc_ref(idx, 2) = real(jj - 1, rk)
                Xc_ref(idx, 3) = 0.1_rk*real((ii - 1)*(jj - 1), rk)
            end do
        end do
        knot_ref = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        Xt_ref = [2.0_rk, 2.4_rk, 3.1_rk, 4.0_rk]

        call surface_ref%set(knot_ref, knot_ref, Xc_ref, degree=[2, 2])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        Xg_ref = surface_ref%get_Xg()

        call surface_ref%insert_knots(1, [2.5_rk], [1])
        call surface_ref%insert_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%remove_knots(1, [2.5_rk], [1])
        call surface_ref%remove_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%elevate_degree(1, 1)
        call surface_ref%elevate_degree(2, 1)
        call surface_ref%create(res1=4, res2=4)
        Xt1_after = surface_ref%get_Xt(1)
        Xt2_after = surface_ref%get_Xt(2)
        call surface_ref%err%print()

        call ut%test(ti)%check(&
            name     = "elevated surface direction-two domain",&
            res      = [Xt2_after(1), Xt2_after(size(Xt2_after))],&
            expected = [2.0_rk, 4.0_rk],&
            tol      = 1.0e-10_rk,&
            msg      = "Elevated surface direction-two domain is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0109


    subroutine forcad_nurbs_surface_0110(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_ref
        real(rk), allocatable :: Xc_ref(:,:), Xg_ref(:,:), Xt1_after(:), Xt2_after(:)
        real(rk) :: knot_ref(7), Xt_ref(4)
        integer :: ii, jj, idx

        allocate(Xc_ref(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = ii + (jj - 1)*4
                Xc_ref(idx, 1) = real(ii - 1, rk)
                Xc_ref(idx, 2) = real(jj - 1, rk)
                Xc_ref(idx, 3) = 0.1_rk*real((ii - 1)*(jj - 1), rk)
            end do
        end do
        knot_ref = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        Xt_ref = [2.0_rk, 2.4_rk, 3.1_rk, 4.0_rk]

        call surface_ref%set(knot_ref, knot_ref, Xc_ref, degree=[2, 2])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        Xg_ref = surface_ref%get_Xg()

        call surface_ref%insert_knots(1, [2.5_rk], [1])
        call surface_ref%insert_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%remove_knots(1, [2.5_rk], [1])
        call surface_ref%remove_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%elevate_degree(1, 1)
        call surface_ref%elevate_degree(2, 1)
        call surface_ref%create(res1=4, res2=4)
        Xt1_after = surface_ref%get_Xt(1)
        Xt2_after = surface_ref%get_Xt(2)
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        call surface_ref%err%print()

        call ut%test(ti)%check(&
            name     = "surface degree elevation geometry preservation",&
            res      = maxval(abs(surface_ref%get_Xg() - Xg_ref)),&
            expected = 0.0_rk,&
            tol      = 1.0e-10_rk,&
            msg      = "Surface degree elevation geometry preservation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0110


    subroutine forcad_nurbs_surface_0111(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface_ref
        real(rk), allocatable :: Xc_ref(:,:), Xg_ref(:,:), Xt1_after(:), Xt2_after(:)
        real(rk) :: knot_ref(7), Xt_ref(4)
        integer :: ii, jj, idx

        allocate(Xc_ref(16, 3), source=0.0_rk)
        do jj = 1, 4
            do ii = 1, 4
                idx = ii + (jj - 1)*4
                Xc_ref(idx, 1) = real(ii - 1, rk)
                Xc_ref(idx, 2) = real(jj - 1, rk)
                Xc_ref(idx, 3) = 0.1_rk*real((ii - 1)*(jj - 1), rk)
            end do
        end do
        knot_ref = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        Xt_ref = [2.0_rk, 2.4_rk, 3.1_rk, 4.0_rk]

        call surface_ref%set(knot_ref, knot_ref, Xc_ref, degree=[2, 2])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        Xg_ref = surface_ref%get_Xg()

        call surface_ref%insert_knots(1, [2.5_rk], [1])
        call surface_ref%insert_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%remove_knots(1, [2.5_rk], [1])
        call surface_ref%remove_knots(2, [3.5_rk], [1])
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)

        call surface_ref%elevate_degree(1, 1)
        call surface_ref%elevate_degree(2, 1)
        call surface_ref%create(res1=4, res2=4)
        Xt1_after = surface_ref%get_Xt(1)
        Xt2_after = surface_ref%get_Xt(2)
        call surface_ref%create(Xt1=Xt_ref, Xt2=Xt_ref)
        call surface_ref%err%print()

        call ut%test(ti)%check(&
            name     = "elevated surface degree",&
            res      = surface_ref%get_degree(),&
            expected = [3, 3],&
            msg      = "Elevated surface degree is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0111


    subroutine forcad_nurbs_surface_0112(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sh0
        type(nurbs_surface) :: shr
        type(nurbs_surface) :: shb
        real(rk), allocatable :: Xc_s(:,:)
        real(rk), allocatable :: Wc_s(:)
        real(rk), allocatable :: Xc0(:,:)
        real(rk), allocatable :: knot1_s(:)
        real(rk), allocatable :: knot2_s(:)
        real(rk), allocatable :: S1(:,:)
        real(rk), allocatable :: Bdirect(:,:)
        integer :: ncoord
        integer :: nc0
        integer :: ndof_old

        allocate(Xc_s(4,3), Wc_s(4), knot1_s(4), knot2_s(4))
        Xc_s(1,:) = [ 2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(2,:) = [-2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(3,:) = [ 2.5_rk,  2.5_rk, 0.0_rk]
        Xc_s(4,:) = [-2.5_rk,  2.5_rk, 0.0_rk]
        Wc_s = [1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk]
        knot1_s = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2_s = knot1_s

        call shr%set(knot1_s, knot2_s, Xc_s, Wc_s)
        sh0 = shr
        Xc0 = sh0%get_Xc()
        ncoord = size(Xc0,2)
        nc0 = size(Xc0,1)
        ndof_old = nc0*ncoord

        call shr%elevate_degree(1, 3, Bs=S1)
        call shb%set(sh0%get_knot(1), sh0%get_knot(2), Xc0, sh0%get_Wc())
        call shb%elevate_degree(1, 3, B=Bdirect)
        call sh0%err%print()
        call shr%err%print()
        call shb%err%print()

        call ut%test(ti)%check(&
            name     = "surface direction-one degree-elevation map",&
            res      = maxval(abs(Bdirect - kron_eye(S1, ncoord))),&
            expected = 0.0_rk,&
            tol      = 1.0e-10_rk,&
            msg      = "surface elevate dir1 B-only map",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0112


    subroutine forcad_nurbs_surface_0113(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sh0
        type(nurbs_surface) :: shr
        type(nurbs_surface) :: shb
        real(rk), allocatable :: Xc_s(:,:)
        real(rk), allocatable :: Wc_s(:)
        real(rk), allocatable :: Xc0(:,:)
        real(rk), allocatable :: knot1_s(:)
        real(rk), allocatable :: knot2_s(:)
        real(rk), allocatable :: S1(:,:)
        real(rk), allocatable :: S2(:,:)
        real(rk), allocatable :: Bdirect(:,:)
        integer :: ncoord
        integer :: nc0
        integer :: ndof_old

        allocate(Xc_s(4,3), Wc_s(4), knot1_s(4), knot2_s(4))
        Xc_s(1,:) = [ 2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(2,:) = [-2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(3,:) = [ 2.5_rk,  2.5_rk, 0.0_rk]
        Xc_s(4,:) = [-2.5_rk,  2.5_rk, 0.0_rk]
        Wc_s = [1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk]
        knot1_s = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2_s = knot1_s

        call shr%set(knot1_s, knot2_s, Xc_s, Wc_s)
        sh0 = shr
        Xc0 = sh0%get_Xc()
        ncoord = size(Xc0,2)
        nc0 = size(Xc0,1)
        ndof_old = nc0*ncoord

        call shr%elevate_degree(1, 3, Bs=S1)
        call shb%set(sh0%get_knot(1), sh0%get_knot(2), Xc0, sh0%get_Wc())
        call shb%elevate_degree(1, 3, B=Bdirect)
        call shr%elevate_degree(2, 2, Bs=S2)
        call shb%elevate_degree(2, 2, B=Bdirect)
        call sh0%err%print()
        call shr%err%print()
        call shb%err%print()

        call ut%test(ti)%check(&
            name     = "surface direction-two degree-elevation map",&
            res      = maxval(abs(Bdirect - kron_eye(S2, ncoord))),&
            expected = 0.0_rk,&
            tol      = 1.0e-10_rk,&
            msg      = "surface elevate dir2 B-only map",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0113


    subroutine forcad_nurbs_surface_0114(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sh0
        type(nurbs_surface) :: shr
        type(nurbs_surface) :: shb
        real(rk), allocatable :: Xc_s(:,:)
        real(rk), allocatable :: Wc_s(:)
        real(rk), allocatable :: Xc0(:,:)
        real(rk), allocatable :: knot1_s(:)
        real(rk), allocatable :: knot2_s(:)
        real(rk), allocatable :: S1(:,:)
        real(rk), allocatable :: S2(:,:)
        real(rk), allocatable :: S3(:,:)
        real(rk), allocatable :: Bdirect(:,:)
        real(rk), allocatable :: u1(:), u2(:)
        integer, allocatable :: r1(:), r2(:)
        integer :: ncoord
        integer :: nc0
        integer :: ndof_old

        allocate(Xc_s(4,3), Wc_s(4), knot1_s(4), knot2_s(4))
        Xc_s(1,:) = [ 2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(2,:) = [-2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(3,:) = [ 2.5_rk,  2.5_rk, 0.0_rk]
        Xc_s(4,:) = [-2.5_rk,  2.5_rk, 0.0_rk]
        Wc_s = [1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk]
        knot1_s = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2_s = knot1_s

        call shr%set(knot1_s, knot2_s, Xc_s, Wc_s)
        sh0 = shr
        Xc0 = sh0%get_Xc()
        ncoord = size(Xc0,2)
        nc0 = size(Xc0,1)
        ndof_old = nc0*ncoord

        call shr%elevate_degree(1, 3, Bs=S1)
        call shb%set(sh0%get_knot(1), sh0%get_knot(2), Xc0, sh0%get_Wc())
        call shb%elevate_degree(1, 3, B=Bdirect)
        call shr%elevate_degree(2, 2, Bs=S2)
        call shb%elevate_degree(2, 2, B=Bdirect)
        u1 = linspace(0.0_rk, 1.0_rk, 7)
        u1 = u1(2:6)
        u2 = linspace(0.0_rk, 1.0_rk, 6)
        u2 = u2(2:5)
        allocate(r1(size(u1)), source=2)
        allocate(r2(size(u2)), source=1)
        call shr%insert_knots(1, u1, r1, Bs=S3)
        call shb%insert_knots(1, u1, r1, B=Bdirect)
        call sh0%err%print()
        call shr%err%print()
        call shb%err%print()

        call ut%test(ti)%check(&
            name     = "surface direction-one knot-insertion map",&
            res      = maxval(abs(Bdirect - kron_eye(S3, ncoord))),&
            expected = 0.0_rk,&
            tol      = 1.0e-10_rk,&
            msg      = "surface insert dir1 B-only map",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0114


    subroutine forcad_nurbs_surface_0115(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sh0
        type(nurbs_surface) :: shr
        type(nurbs_surface) :: shb
        real(rk), allocatable :: Xc_s(:,:)
        real(rk), allocatable :: Wc_s(:)
        real(rk), allocatable :: Xc0(:,:)
        real(rk), allocatable :: knot1_s(:)
        real(rk), allocatable :: knot2_s(:)
        real(rk), allocatable :: S1(:,:)
        real(rk), allocatable :: S2(:,:)
        real(rk), allocatable :: S3(:,:)
        real(rk), allocatable :: S4(:,:)
        real(rk), allocatable :: Bdirect(:,:)
        real(rk), allocatable :: u1(:), u2(:)
        integer, allocatable :: r1(:), r2(:)
        integer :: ncoord
        integer :: nc0
        integer :: ndof_old

        allocate(Xc_s(4,3), Wc_s(4), knot1_s(4), knot2_s(4))
        Xc_s(1,:) = [ 2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(2,:) = [-2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(3,:) = [ 2.5_rk,  2.5_rk, 0.0_rk]
        Xc_s(4,:) = [-2.5_rk,  2.5_rk, 0.0_rk]
        Wc_s = [1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk]
        knot1_s = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2_s = knot1_s

        call shr%set(knot1_s, knot2_s, Xc_s, Wc_s)
        sh0 = shr
        Xc0 = sh0%get_Xc()
        ncoord = size(Xc0,2)
        nc0 = size(Xc0,1)
        ndof_old = nc0*ncoord

        call shr%elevate_degree(1, 3, Bs=S1)
        call shb%set(sh0%get_knot(1), sh0%get_knot(2), Xc0, sh0%get_Wc())
        call shb%elevate_degree(1, 3, B=Bdirect)
        call shr%elevate_degree(2, 2, Bs=S2)
        call shb%elevate_degree(2, 2, B=Bdirect)
        u1 = linspace(0.0_rk, 1.0_rk, 7)
        u1 = u1(2:6)
        u2 = linspace(0.0_rk, 1.0_rk, 6)
        u2 = u2(2:5)
        allocate(r1(size(u1)), source=2)
        allocate(r2(size(u2)), source=1)
        call shr%insert_knots(1, u1, r1, Bs=S3)
        call shb%insert_knots(1, u1, r1, B=Bdirect)
        call shr%insert_knots(2, u2, r2, Bs=S4)
        call shb%insert_knots(2, u2, r2, B=Bdirect)
        call sh0%err%print()
        call shr%err%print()
        call shb%err%print()

        call ut%test(ti)%check(&
            name     = "surface direction-two knot-insertion map",&
            res      = maxval(abs(Bdirect - kron_eye(S4, ncoord))),&
            expected = 0.0_rk,&
            tol      = 1.0e-10_rk,&
            msg      = "surface insert dir2 B-only map",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0115


    subroutine forcad_nurbs_surface_0116(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sh0, shr, shfd, shb
        real(rk), allocatable :: Xc_s(:,:), Wc_s(:), Xc0(:,:), Xp(:,:), Xm(:,:)
        real(rk), allocatable :: Xcp_vec(:), Xcm_vec(:), knot1_s(:), knot2_s(:)
        real(rk), allocatable :: S1(:,:), S2(:,:), S3(:,:), S4(:,:), Bs(:,:), B(:,:), Bdirect(:,:), Bfd(:,:)
        real(rk), allocatable :: u1(:), u2(:)
        integer, allocatable :: r1(:), r2(:)
        real(rk) :: rel_err
        integer :: ncoord, nc0, ndof_old, ndof_new, idx, ic, dc

        allocate(Xc_s(4,3), Wc_s(4), knot1_s(4), knot2_s(4))
        Xc_s(1,:) = [ 2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(2,:) = [-2.5_rk, -2.5_rk, 0.0_rk]
        Xc_s(3,:) = [ 2.5_rk,  2.5_rk, 0.0_rk]
        Xc_s(4,:) = [-2.5_rk,  2.5_rk, 0.0_rk]
        Wc_s = [1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk]
        knot1_s = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2_s = knot1_s

        call shr%set(knot1_s, knot2_s, Xc_s, Wc_s)
        sh0 = shr
        Xc0 = sh0%get_Xc()
        ncoord = size(Xc0,2)
        nc0 = size(Xc0,1)
        ndof_old = nc0*ncoord

        call shr%elevate_degree(1, 3, Bs=S1)
        call shb%set(sh0%get_knot(1), sh0%get_knot(2), Xc0, sh0%get_Wc())
        call shb%elevate_degree(1, 3, B=Bdirect)
        call shr%elevate_degree(2, 2, Bs=S2)
        call shb%elevate_degree(2, 2, B=Bdirect)
        u1 = linspace(0.0_rk, 1.0_rk, 7)
        u1 = u1(2:6)
        u2 = linspace(0.0_rk, 1.0_rk, 6)
        u2 = u2(2:5)
        allocate(r1(size(u1)), source=2)
        allocate(r2(size(u2)), source=1)
        call shr%insert_knots(1, u1, r1, Bs=S3)
        call shb%insert_knots(1, u1, r1, B=Bdirect)
        call shr%insert_knots(2, u2, r2, Bs=S4)
        call shb%insert_knots(2, u2, r2, B=Bdirect)
        Bs = matmul(S4, matmul(S3, matmul(S2, S1)))
        B = kron_eye(Bs, ncoord)
        ndof_new = size(shr%get_Xc(),1)*ncoord

        allocate(Xp(nc0,ncoord), Xm(nc0,ncoord), Xcp_vec(ndof_new), Xcm_vec(ndof_new), Bfd(ndof_new,ndof_old))
        do idx = 1, ndof_old
            Xp = Xc0
            Xm = Xc0
            ic = (idx - 1)/ncoord + 1
            dc = mod(idx - 1, ncoord) + 1
            Xp(ic,dc) = Xp(ic,dc) + 1.0e-5_rk
            Xm(ic,dc) = Xm(ic,dc) - 1.0e-5_rk

            call shfd%set(sh0%get_knot(1), sh0%get_knot(2), Xp, sh0%get_Wc())
            call shfd%elevate_degree(1, 3)
            call shfd%elevate_degree(2, 2)
            call shfd%insert_knots(1, u1, r1)
            call shfd%insert_knots(2, u2, r2)
            Xcp_vec = reshape(transpose(shfd%get_Xc()), [ndof_new])

            call shfd%set(sh0%get_knot(1), sh0%get_knot(2), Xm, sh0%get_Wc())
            call shfd%elevate_degree(1, 3)
            call shfd%elevate_degree(2, 2)
            call shfd%insert_knots(1, u1, r1)
            call shfd%insert_knots(2, u2, r2)
            Xcm_vec = reshape(transpose(shfd%get_Xc()), [ndof_new])

            Bfd(:,idx) = (Xcp_vec - Xcm_vec) * 5.0e4_rk
        end do
        rel_err = norm2(Bfd - B)/norm2(Bfd)
        call sh0%err%print()
        call shr%err%print()
        call shfd%err%print()
        call shb%err%print()

        call ut%test(ti)%check(&
            name     = "surface refinement-map finite difference",&
            res      = rel_err,&
            expected = 0.0_rk,&
            tol      = 1.0e-7_rk,&
            msg      = "Surface refinement-map finite difference is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0116


    subroutine forcad_nurbs_surface_0117(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: plate
        real(rk), allocatable :: Xp(:,:)

        call plate%set_tetragon([1.0_rk, 1.0_rk], [2,2])
        Xp = plate%get_Xc()
        call plate%put_to_nurbs(Xp, reshape([1, 2, 3, 4], [1,4]))
        call plate%err%print()

        call ut%test(ti)%check(&
            name     = "surface control-to-geometry projection",&
            res      = maxval(abs(plate%get_Xg() - Xp)),&
            expected = 0.0_rk,&
            tol      = 1e-10_rk,&
            msg      = "Surface control-to-geometry projection is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0117


    subroutine forcad_nurbs_surface_0118(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: plate
        real(rk), allocatable :: Xp(:,:)

        call plate%set_tetragon([1.0_rk, 1.0_rk], [2,2])
        Xp = plate%get_Xc()
        call plate%put_to_nurbs(Xp, reshape([1, 2, 3, 4], [1,4]))
        call plate%err%print()

        call ut%test(ti)%check(&
            name     = "surface projected visualization connectivity",&
            res      = shape(plate%get_elem_Xg_vis()),&
            expected = [1,4],&
            msg      = "Surface projected visualization connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0118


    subroutine forcad_nurbs_surface_0119(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sgen
        real(rk) :: Xgen(6,3)
        character(len=*), parameter :: fgen = "forcad_surface_general.iges"
        character(len=512) :: line
        integer :: unit, ios
        logical :: found

        Xgen(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xgen(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xgen(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xgen(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xgen(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xgen(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        call sgen%set([1, 1], [3, 2], Xgen)
        call sgen%export_iges(output_dir//fgen)
        found = .false.
        open(newunit=unit, file=output_dir//fgen, status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(unit, "(A)", iostat=ios) line
                if (ios /= 0) exit
                if (index(line, "128,2,1,1,1,0,0,1") > 0) then
                    found = .true.
                    exit
                end if
            end do
            close(unit)
        end if
        call sgen%err%print()

        call ut%test(ti)%check(&
            name     = "surface IGES control-net dimensions",&
            res      = found,&
            expected = .true.,&
            msg      = "Surface IGES control-net dimensions are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0119


    subroutine forcad_nurbs_surface_0120(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sproj
        real(rk) :: Xproj(4,3), Xt_out(2), Xg_out(3)

        Xproj(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xproj(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xproj(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xproj(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        call sproj%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xproj)
        call sproj%nearest_point2([0.2_rk, 0.3_rk, 0.4_rk], 1.0e-12_rk, 0, Xt_out, Xg_out)
        call sproj%err%print()

        call ut%test(ti)%check(&
            name     = "zero-iteration surface projection outputs",&
            res      = all(Xt_out >= 0.0_rk .and. Xt_out <= 1.0_rk) .and. all(ieee_is_finite(Xg_out)),&
            expected = .true.,&
            msg      = "Zero-iteration surface projection outputs are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0120


    subroutine forcad_nurbs_surface_0121(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad
        real(rk) :: Xbad(4,3)
        real(rk) :: Xnew(6,3)
        real(rk) :: Wbad(4)
        real(rk) :: Wbad6(6)
        real(rk) :: Wgood(4)

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)
        call sbad%err%print()

        call ut%test(ti)%check(&
            name     = "surface rejects nonpositive weights",&
            res      = sbad%err%ok,&
            expected = .false.,&
            msg      = "A surface must reject nonpositive weights.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0121


    subroutine forcad_nurbs_surface_0122(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad
        real(rk) :: Xbad(4,3)
        real(rk) :: Xnew(6,3)
        real(rk) :: Wbad(4)
        real(rk) :: Wbad6(6)
        real(rk) :: Wgood(4)

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)
        call sbad%err%print()

        call ut%test(ti)%check(&
            name     = "invalid-weight surface rational state",&
            res      = sbad%is_rational(),&
            expected = .false.,&
            msg      = "Invalid-weight surface rational state is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0122


    subroutine forcad_nurbs_surface_0123(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad
        type(nurbs_surface) :: smod
        real(rk) :: Xbad(4,3)
        real(rk) :: Xnew(6,3)
        real(rk) :: Wbad(4)
        real(rk) :: Wbad6(6)
        real(rk) :: Wgood(4)

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)

        call smod%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call smod%modify_Wc(0.5_rk, 1)
        call sbad%err%print()
        call smod%err%print()

        call ut%test(ti)%check(&
            name     = "modified surface rational state",&
            res      = smod%is_rational(),&
            expected = .true.,&
            msg      = "surface rational cache update",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0123


    subroutine forcad_nurbs_surface_0124(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad
        type(nurbs_surface) :: smod
        real(rk) :: Xbad(4,3)
        real(rk) :: Xnew(6,3)
        real(rk) :: Wbad(4)
        real(rk) :: Wbad6(6)
        real(rk) :: Wgood(4)

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)

        call smod%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call smod%modify_Wc(0.5_rk, 1)
        call smod%modify_Wc(1.0_rk, 1)
        call sbad%err%print()
        call smod%err%print()

        call ut%test(ti)%check(&
            name     = "restored uniform surface rational state",&
            res      = smod%is_rational(),&
            expected = .false.,&
            msg      = "surface uniform cache restore",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0124


    subroutine forcad_nurbs_surface_0125(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad
        type(nurbs_surface) :: smod
        real(rk) :: Xbad(4,3)
        real(rk) :: Xnew(6,3)
        real(rk) :: Wbad(4)
        real(rk) :: Wbad6(6)
        real(rk) :: Wgood(4)

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)

        call smod%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call smod%modify_Wc(0.5_rk, 1)
        call smod%modify_Wc(1.0_rk, 1)
        call smod%modify_Wc(-1.0_rk, 1)
        call sbad%err%print()
        call smod%err%print()

        call ut%test(ti)%check(&
            name     = "surface rejects negative weight modification",&
            res      = smod%err%ok,&
            expected = .false.,&
            msg      = "Surface rejects negative weight modification is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0125


    subroutine forcad_nurbs_surface_0126(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad
        type(nurbs_surface) :: smod
        type(nurbs_surface) :: sstate
        real(rk) :: Xbad(4,3), Xnew(6,3), Wbad(4), Wbad6(6), Wgood(4), Wstate(4)

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)

        call smod%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call smod%modify_Wc(0.5_rk, 1)
        call smod%modify_Wc(1.0_rk, 1)
        call smod%modify_Wc(-1.0_rk, 1)

        Wstate = 1.0_rk
        Wstate(2) = 0.5_rk
        call sstate%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call sstate%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad)
        call sbad%err%print()
        call smod%err%print()
        call sstate%err%print()

        call ut%test(ti)%check(&
            name     = "unweighted surface reset clears rational state",&
            res      = sstate%is_rational(),&
            expected = .false.,&
            msg      = "Unweighted surface reset clears rational state is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0126


    subroutine forcad_nurbs_surface_0127(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad
        type(nurbs_surface) :: smod
        type(nurbs_surface) :: sstate
        type(nurbs_surface) :: sdegree1
        real(rk) :: Xbad(4,3), Xnew(6,3), Wbad(4), Wbad6(6), Wgood(4), Wstate(4)

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)

        call smod%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call smod%modify_Wc(0.5_rk, 1)
        call smod%modify_Wc(1.0_rk, 1)
        call smod%modify_Wc(-1.0_rk, 1)

        Wstate = 1.0_rk
        Wstate(2) = 0.5_rk
        call sstate%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call sstate%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad)

        call sdegree1%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, degree=[1])
        call sbad%err%print()
        call smod%err%print()
        call sstate%err%print()
        call sdegree1%err%print()

        call ut%test(ti)%check(&
            name     = "surface rejects incomplete degree vector",&
            res      = sdegree1%err%ok,&
            expected = .false.,&
            msg      = "Surface rejects incomplete degree vector is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0127


    subroutine forcad_nurbs_surface_0128(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad
        type(nurbs_surface) :: smod
        type(nurbs_surface) :: sstate
        type(nurbs_surface) :: sdegree1
        type(nurbs_surface) :: sdegree2
        real(rk) :: Xbad(4,3), Xnew(6,3), Wbad(4), Wbad6(6), Wgood(4), Wstate(4)

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)

        call smod%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call smod%modify_Wc(0.5_rk, 1)
        call smod%modify_Wc(1.0_rk, 1)
        call smod%modify_Wc(-1.0_rk, 1)

        Wstate = 1.0_rk
        Wstate(2) = 0.5_rk
        call sstate%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call sstate%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad)

        call sdegree1%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, degree=[1])

        call sdegree2%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1], [-1, -1], [-1, -1])
        call sbad%err%print()
        call smod%err%print()
        call sstate%err%print()
        call sdegree1%err%print()
        call sdegree2%err%print()

        call ut%test(ti)%check(&
            name     = "surface rejects inconsistent parameter metadata",&
            res      = sdegree2%err%ok,&
            expected = .false.,&
            msg      = "Surface rejects inconsistent parameter metadata is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0128


    subroutine forcad_nurbs_surface_0129(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sbad, smod, sstate, sdegree1, sdegree2, satomic
        real(rk) :: Xbad(4,3), Xnew(6,3), Wbad(4), Wbad6(6), Wgood(4), Wstate(4)
        real(rk), allocatable :: Xkeep(:,:)
        logical :: rejected
        integer :: preserved

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad6 = 1.0_rk
        Wbad6(2) = 0.0_rk
        Wgood = 1.0_rk
        call sbad%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)

        call smod%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call smod%modify_Wc(0.5_rk, 1)
        call smod%modify_Wc(1.0_rk, 1)
        call smod%modify_Wc(-1.0_rk, 1)

        Wstate = 1.0_rk
        Wstate(2) = 0.5_rk
        call sstate%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call sstate%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad)

        call sdegree1%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, degree=[1])

        call sdegree2%set([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1], [-1, -1], [-1, -1])

        call satomic%set([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call satomic%set([0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xnew, Wbad6, degree=[2, 1])
        rejected = .not. satomic%err%ok
        call satomic%err%print()
        call satomic%err%reset()
        preserved = 0
        if (rejected .and. all(satomic%get_nc() == [2, 2]) .and. all(satomic%get_degree() == [1, 1])) then
            Xkeep = satomic%get_Xc()
            if (size(Xkeep, 1) == size(Xbad, 1) .and. size(Xkeep, 2) == size(Xbad, 2)) then
                if (maxval(abs(Xkeep - Xbad)) <= 1.0e-12_rk .and. satomic%is_rational()) preserved = 1
            end if
        end if
        call sbad%err%print()
        call smod%err%print()
        call sstate%err%print()
        call sdegree1%err%print()
        call sdegree2%err%print()
        call satomic%err%print()

        call ut%test(ti)%check(&
            name     = "failed surface reset preserves object state",&
            res      = preserved,&
            expected = 1,&
            msg      = "Failed surface reset preserves object state is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0129


    subroutine forcad_nurbs_surface_0130(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sinsert
        real(rk) :: knot_bad(4), Xc_bad(4,3)

        knot_bad = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        Xc_bad = 0.0_rk
        Xc_bad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_bad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]

        call sinsert%set(knot_bad, knot_bad, Xc_bad)
        call sinsert%insert_knots(1, [0.5_rk], [3])
        call sinsert%err%print()

        call ut%test(ti)%check(&
            name     = "surface rejects excessive knot insertion",&
            res      = sinsert%err%ok,&
            expected = .false.,&
            msg      = "surface bad insert mult",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0130


    subroutine forcad_nurbs_surface_0131(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sinsert
        type(nurbs_surface) :: sremove
        real(rk) :: knot_bad(4), Xc_bad(4,3)

        knot_bad = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        Xc_bad = 0.0_rk
        Xc_bad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_bad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]

        call sinsert%set(knot_bad, knot_bad, Xc_bad)
        call sinsert%insert_knots(1, [0.5_rk], [3])

        call sremove%set(knot_bad, knot_bad, Xc_bad)
        call sremove%remove_knots(1, [0.5_rk], [1])
        call sinsert%err%print()
        call sremove%err%print()

        call ut%test(ti)%check(&
            name     = "surface rejects absent knot removal",&
            res      = sremove%err%ok,&
            expected = .false.,&
            msg      = "surface absent remove knot",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0131


    subroutine forcad_nurbs_surface_0132(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sinsert, sremove, selev
        real(rk) :: knot_bad(4), Xc_bad(4,3)

        knot_bad = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        Xc_bad = 0.0_rk
        Xc_bad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_bad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]

        call sinsert%set(knot_bad, knot_bad, Xc_bad)
        call sinsert%insert_knots(1, [0.5_rk], [3])

        call sremove%set(knot_bad, knot_bad, Xc_bad)
        call sremove%remove_knots(1, [0.5_rk], [1])

        call selev%set(knot_bad, knot_bad, Xc_bad)
        call selev%elevate_degree(1, -1)
        call sinsert%err%print()
        call sremove%err%print()
        call selev%err%print()

        call ut%test(ti)%check(&
            name     = "surface rejects negative degree elevation",&
            res      = selev%err%ok,&
            expected = .false.,&
            msg      = "surface negative degree elevation",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0132


    subroutine forcad_nurbs_surface_0133(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)

        ivals = sempty%get_multiplicity(1)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface multiplicity getter",&
            res      = size(ivals),&
            expected = 0,&
            msg      = "surface unset mult",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0133


    subroutine forcad_nurbs_surface_0134(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface continuity getter",&
            res      = size(ivals),&
            expected = 0,&
            msg      = "surface unset cont",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0134


    subroutine forcad_nurbs_surface_0135(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "surface invalid-direction multiplicity getter",&
            res      = size(ivals),&
            expected = 0,&
            msg      = "surface bad mult dir",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0135


    subroutine forcad_nurbs_surface_0136(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "surface invalid-direction control-count getter",&
            res      = sempty%get_nc(3),&
            expected = 0,&
            msg      = "surface bad nc dir",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0136


    subroutine forcad_nurbs_surface_0137(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "surface invalid-direction degree getter",&
            res      = sempty%get_degree(3),&
            expected = 0,&
            msg      = "surface bad deg dir",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0137


    subroutine forcad_nurbs_surface_0138(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface control-net getter",&
            res      = size(rmat),&
            expected = 0,&
            msg      = "surface unset Xc",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0138


    subroutine forcad_nurbs_surface_0139(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface control-point getter",&
            res      = size(rvals),&
            expected = 0,&
            msg      = "surface unset Xci",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0139


    subroutine forcad_nurbs_surface_0140(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface control-coordinate getter",&
            res      = sempty%get_Xc(1, 1),&
            expected = 0.0_rk,&
            tol      = 1.0e-12_rk,&
            msg      = "surface unset Xcid",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0140


    subroutine forcad_nurbs_surface_0141(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface geometry getter",&
            res      = size(rmat),&
            expected = 0,&
            msg      = "surface unset Xg",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0141


    subroutine forcad_nurbs_surface_0142(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface geometry-point getter",&
            res      = size(rvals),&
            expected = 0,&
            msg      = "surface unset Xgi",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0142


    subroutine forcad_nurbs_surface_0143(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface geometry-coordinate getter",&
            res      = sempty%get_Xg(1, 1),&
            expected = 0.0_rk,&
            tol      = 1.0e-12_rk,&
            msg      = "surface unset Xgid",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0143


    subroutine forcad_nurbs_surface_0144(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface weight-vector getter",&
            res      = size(rvals),&
            expected = 0,&
            msg      = "surface unset Wc",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0144


    subroutine forcad_nurbs_surface_0145(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface weight getter",&
            res      = sempty%get_Wc(1),&
            expected = 0.0_rk,&
            tol      = 1.0e-12_rk,&
            msg      = "surface unset Wci",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0145


    subroutine forcad_nurbs_surface_0146(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface parameter-vector getter",&
            res      = size(rvals),&
            expected = 0,&
            msg      = "surface unset Xt",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0146


    subroutine forcad_nurbs_surface_0147(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "surface invalid-direction parameter getter",&
            res      = size(rvals),&
            expected = 0,&
            msg      = "surface bad Xt dir",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0147


    subroutine forcad_nurbs_surface_0148(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        rvals = sempty%get_knot(1)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface knot-vector getter",&
            res      = size(rvals),&
            expected = 0,&
            msg      = "surface unset knot",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0148


    subroutine forcad_nurbs_surface_0149(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        rvals = sempty%get_knot(1)
        rvals = sempty%get_knot(3)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "surface invalid-direction knot-vector getter",&
            res      = size(rvals),&
            expected = 0,&
            msg      = "surface bad knot dir",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0149


    subroutine forcad_nurbs_surface_0150(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        rvals = sempty%get_knot(1)
        rvals = sempty%get_knot(3)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface knot getter",&
            res      = sempty%get_knot(1, 1),&
            expected = 0.0_rk,&
            tol      = 1.0e-12_rk,&
            msg      = "surface unset knoti",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0150


    subroutine forcad_nurbs_surface_0151(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        rvals = sempty%get_knot(1)
        rvals = sempty%get_knot(3)
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "surface invalid-direction knot getter",&
            res      = sempty%get_knot(3, 1),&
            expected = 0.0_rk,&
            tol      = 1.0e-12_rk,&
            msg      = "surface bad knoti dir",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0151


    subroutine forcad_nurbs_surface_0152(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        rvals = sempty%get_knot(1)
        rvals = sempty%get_knot(3)
        rvals = sempty%cmp_Xg([0.0_rk, 0.0_rk])
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface geometry computation",&
            res      = size(rvals),&
            expected = 0,&
            msg      = "surface unset cmp_Xg",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0152


    subroutine forcad_nurbs_surface_0153(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        rvals = sempty%get_knot(1)
        rvals = sempty%get_knot(3)
        rvals = sempty%cmp_Xg([0.0_rk, 0.0_rk])
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface geometry-grid shape",&
            res      = sempty%get_ng(),&
            expected = [0, 0],&
            msg      = "surface unset ng",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0153


    subroutine forcad_nurbs_surface_0154(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        rvals = sempty%get_knot(1)
        rvals = sempty%get_knot(3)
        rvals = sempty%cmp_Xg([0.0_rk, 0.0_rk])
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface control-net shape",&
            res      = sempty%get_nc(),&
            expected = [0, 0],&
            msg      = "surface unset nc",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0154


    subroutine forcad_nurbs_surface_0155(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%get_multiplicity(1)
        ivals = sempty%get_continuity(2)
        ivals = sempty%get_multiplicity(3)

        rmat = sempty%get_Xc()
        rvals = sempty%get_Xc(1)
        rmat = sempty%get_Xg()
        rvals = sempty%get_Xg(1)
        rvals = sempty%get_Wc()
        rvals = sempty%get_Xt(1)
        rvals = sempty%get_Xt(3)
        rvals = sempty%get_knot(1)
        rvals = sempty%get_knot(3)
        rvals = sempty%cmp_Xg([0.0_rk, 0.0_rk])
        call sempty%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface degree vector",&
            res      = sempty%get_degree(),&
            expected = [0, 0],&
            msg      = "surface unset degree",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0155


    subroutine forcad_nurbs_surface_0156(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order
        type(nurbs_surface) :: bspline_order
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk), allocatable :: Dgc_order(:)

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)
        call rational_order%err%print()
        call bspline_order%err%print()

        call ut%test(ti)%check(&
            name     = "rational surface mixed derivative",&
            res      = Dgc_order,&
            expected = expected_order,&
            tol      = 512.0_rk*epsilon(1.0_rk)*magnitude,&
            msg      = "surface rational mixed deriv",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0156


    subroutine forcad_nurbs_surface_0157(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order
        type(nurbs_surface) :: bspline_order
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk), allocatable :: Dgc_order(:)
        real(rk), allocatable :: Dgc_order_vector(:,:)

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            Xt1   = [0.25_rk,0.5_rk],&
            Xt2   = [0.4_rk])
        call rational_order%err%print()
        call bspline_order%err%print()

        call ut%test(ti)%check(&
            name     = "rational surface vector derivative",&
            res      = Dgc_order_vector(1,:),&
            expected = expected_order,&
            tol      = 512.0_rk*epsilon(1.0_rk)*magnitude,&
            msg      = "surface rational vector deriv",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0157


    subroutine forcad_nurbs_surface_0158(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order
        type(nurbs_surface) :: bspline_order
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk), allocatable :: Dgc_order(:)
        real(rk), allocatable :: Dgc_order_vector(:,:)
        real(rk), allocatable :: Dgc_active(:)
        integer :: first_active(2)

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            Xt1   = [0.25_rk,0.5_rk],&
            Xt2   = [0.4_rk])

        call rational_order%derivative_order_active(&
            Xt           = [0.25_rk,0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        call rational_order%err%print()
        call bspline_order%err%print()

        call ut%test(ti)%check(&
            name     = "active rational surface mixed derivative",&
            res      = Dgc_active,&
            expected = expected_order,&
            tol      = 512.0_rk*epsilon(1.0_rk)*magnitude,&
            msg      = "surface active rational deriv",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0158


    subroutine forcad_nurbs_surface_0159(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order
        type(nurbs_surface) :: bspline_order
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk), allocatable :: Dgc_order(:)
        real(rk), allocatable :: Dgc_order_vector(:,:)
        real(rk), allocatable :: Dgc_active(:)
        integer :: first_active(2)

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            Xt1   = [0.25_rk,0.5_rk],&
            Xt2   = [0.4_rk])

        call rational_order%derivative_order_active(&
            Xt           = [0.25_rk,0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        call rational_order%err%print()
        call bspline_order%err%print()

        call ut%test(ti)%check(&
            name     = "active surface first basis indices",&
            res      = first_active,&
            expected = [1,1],&
            msg      = "surface active first indices",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0159


    subroutine forcad_nurbs_surface_0160(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order
        type(nurbs_surface) :: bspline_order
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk), allocatable :: Dgc_order(:)
        real(rk), allocatable :: Dgc_order_vector(:,:)
        real(rk), allocatable :: Dgc_active(:)
        real(rk), allocatable :: Dgc_active_vector(:,:)
        integer, allocatable :: first_vector(:,:)
        integer :: first_active(2)

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            Xt1   = [0.25_rk,0.5_rk],&
            Xt2   = [0.4_rk])

        call rational_order%derivative_order_active(&
            Xt           = [0.25_rk,0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_active,&
            Dgc          = Dgc_active)

        call rational_order%derivative_order_active(&
            Xt1          = [0.25_rk,0.5_rk],&
            Xt2          = [0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_vector,&
            Dgc          = Dgc_active_vector)
        call rational_order%err%print()
        call bspline_order%err%print()

        call ut%test(ti)%check(&
            name     = "active surface vector derivative ordering",&
            res      = Dgc_active_vector(:,1),&
            expected = expected_order,&
            tol      = 512.0_rk*epsilon(1.0_rk)*magnitude,&
            msg      = "surface active vector ordering",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0160


    subroutine forcad_nurbs_surface_0161(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order
        type(nurbs_surface) :: bspline_order
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk), allocatable :: Dgc_order(:), Dgc_order_vector(:,:), Dgc_bspline(:)
        real(rk), allocatable :: Dgc_active(:)
        real(rk), allocatable :: Dgc_active_vector(:,:)
        integer, allocatable :: first_vector(:,:)
        integer :: first_active(2)

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            Xt1   = [0.25_rk,0.5_rk],&
            Xt2   = [0.4_rk])

        call rational_order%derivative_order_active(&
            Xt           = [0.25_rk,0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_active,&
            Dgc          = Dgc_active)

        call rational_order%derivative_order_active(&
            Xt1          = [0.25_rk,0.5_rk],&
            Xt2          = [0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_vector,&
            Dgc          = Dgc_active_vector)

        call bspline_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_bspline)
        call rational_order%err%print()
        call bspline_order%err%print()

        call ut%test(ti)%check(&
            name     = "B-spline surface derivative above degree",&
            res      = Dgc_bspline,&
            expected = [0.0_rk,0.0_rk,0.0_rk,0.0_rk],&
            tol      = 32.0_rk*epsilon(1.0_rk),&
            msg      = "surface bspline high deriv",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0161


    subroutine forcad_nurbs_surface_0162(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_11(2) = [1,1]
        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order
        type(nurbs_surface) :: bspline_order
        type(nurbs_surface) :: active_surface
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk) :: Xc_active(9,3), Wc_active(9)
        real(rk), allocatable :: Dgc_order(:), Dgc_order_vector(:,:), Dgc_bspline(:)
        real(rk), allocatable :: Dgc_active(:)
        real(rk), allocatable :: Dgc_active_vector(:,:)
        real(rk), allocatable :: Dgc_dense_active(:)
        real(rk), allocatable :: Dgc_reconstructed(:)
        integer, allocatable :: first_vector(:,:)
        integer :: first_active(2), l1, l2, i1, i2

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            Xt1   = [0.25_rk,0.5_rk],&
            Xt2   = [0.4_rk])

        call rational_order%derivative_order_active(&
            Xt           = [0.25_rk,0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_active,&
            Dgc          = Dgc_active)

        call rational_order%derivative_order_active(&
            Xt1          = [0.25_rk,0.5_rk],&
            Xt2          = [0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_vector,&
            Dgc          = Dgc_active_vector)

        call bspline_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_bspline)

        Xc_active = 0.0_rk
        Wc_active = [1.0_rk,1.1_rk,0.9_rk,1.3_rk,0.8_rk,1.2_rk,0.7_rk,1.4_rk,1.05_rk]
        call active_surface%set(&
            knot1 = [0.0_rk,0.0_rk,0.35_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,0.7_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_active,&
            Wc    = Wc_active)
        call active_surface%derivative_order(&
            Xt    = [0.8_rk,0.2_rk],&
            order = surface_derivative_order_11,&
            Dgc   = Dgc_dense_active)
        call active_surface%derivative_order_active(&
            Xt           = [0.8_rk,0.2_rk],&
            order        = surface_derivative_order_11,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        allocate(Dgc_reconstructed(size(Dgc_dense_active)), source=0.0_rk)
        do l2 = 0, 1
            do l1 = 0, 1
                i1 = first_active(1) + l1
                i2 = first_active(2) + l2
                Dgc_reconstructed(i1+(i2-1)*3) = Dgc_active(l1+1+2*l2)
            end do
        end do
        call rational_order%err%print()
        call bspline_order%err%print()
        call active_surface%err%print()

        call ut%test(ti)%check(&
            name     = "active surface derivative reconstruction",&
            res      = Dgc_reconstructed,&
            expected = Dgc_dense_active,&
            tol      = 256.0_rk*epsilon(1.0_rk)*max(1.0_rk,maxval(abs(Dgc_dense_active))),&
            msg      = "surface active dense reconstruction",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0162


    subroutine forcad_nurbs_surface_0163(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_11(2) = [1,1]
        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order
        type(nurbs_surface) :: bspline_order
        type(nurbs_surface) :: active_surface
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk) :: Xc_active(9,3), Wc_active(9)
        real(rk), allocatable :: Dgc_order(:), Dgc_order_vector(:,:), Dgc_bspline(:)
        real(rk), allocatable :: Dgc_active(:)
        real(rk), allocatable :: Dgc_active_vector(:,:)
        real(rk), allocatable :: Dgc_dense_active(:)
        real(rk), allocatable :: Dgc_reconstructed(:)
        integer, allocatable :: first_vector(:,:)
        integer :: first_active(2), l1, l2, i1, i2

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            Xt1   = [0.25_rk,0.5_rk],&
            Xt2   = [0.4_rk])

        call rational_order%derivative_order_active(&
            Xt           = [0.25_rk,0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_active,&
            Dgc          = Dgc_active)

        call rational_order%derivative_order_active(&
            Xt1          = [0.25_rk,0.5_rk],&
            Xt2          = [0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_vector,&
            Dgc          = Dgc_active_vector)

        call bspline_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_bspline)

        Xc_active = 0.0_rk
        Wc_active = [1.0_rk,1.1_rk,0.9_rk,1.3_rk,0.8_rk,1.2_rk,0.7_rk,1.4_rk,1.05_rk]
        call active_surface%set(&
            knot1 = [0.0_rk,0.0_rk,0.35_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,0.7_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_active,&
            Wc    = Wc_active)
        call active_surface%derivative_order(&
            Xt    = [0.8_rk,0.2_rk],&
            order = surface_derivative_order_11,&
            Dgc   = Dgc_dense_active)
        call active_surface%derivative_order_active(&
            Xt           = [0.8_rk,0.2_rk],&
            order        = surface_derivative_order_11,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        allocate(Dgc_reconstructed(size(Dgc_dense_active)), source=0.0_rk)
        do l2 = 0, 1
            do l1 = 0, 1
                i1 = first_active(1) + l1
                i2 = first_active(2) + l2
                Dgc_reconstructed(i1+(i2-1)*3) = Dgc_active(l1+1+2*l2)
            end do
        end do
        call rational_order%err%print()
        call bspline_order%err%print()
        call active_surface%err%print()

        call ut%test(ti)%check(&
            name     = "active surface derivative storage reduction",&
            res      = size(Dgc_active) < size(Dgc_dense_active),&
            expected = .true.,&
            msg      = "surface active lower memory",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0163


    subroutine forcad_nurbs_surface_0164(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_00(2) = [0,0]
        integer, parameter :: surface_derivative_order_11(2) = [1,1]
        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(nurbs_surface) :: rational_order, bspline_order, active_surface, empty_active
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk) :: Xc_active(9,3), Wc_active(9)
        real(rk), allocatable :: Dgc_order(:), Dgc_order_vector(:,:), Dgc_bspline(:)
        real(rk), allocatable :: Dgc_active(:), Dgc_active_vector(:,:), Dgc_dense_active(:), Dgc_reconstructed(:), Dgc_empty(:)
        integer, allocatable :: first_vector(:,:)
        integer :: first_active(2), l1, l2, i1, i2

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order,&
            Wc    = Wc_order)
        call bspline_order%set(&
            knot1 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]

        call rational_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            Xt1   = [0.25_rk,0.5_rk],&
            Xt2   = [0.4_rk])

        call rational_order%derivative_order_active(&
            Xt           = [0.25_rk,0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_active,&
            Dgc          = Dgc_active)

        call rational_order%derivative_order_active(&
            Xt1          = [0.25_rk,0.5_rk],&
            Xt2          = [0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_vector,&
            Dgc          = Dgc_active_vector)

        call bspline_order%derivative_order(&
            Xt    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_bspline)

        Xc_active = 0.0_rk
        Wc_active = [1.0_rk,1.1_rk,0.9_rk,1.3_rk,0.8_rk,1.2_rk,0.7_rk,1.4_rk,1.05_rk]
        call active_surface%set(&
            knot1 = [0.0_rk,0.0_rk,0.35_rk,1.0_rk,1.0_rk],&
            knot2 = [0.0_rk,0.0_rk,0.7_rk,1.0_rk,1.0_rk],&
            Xc    = Xc_active,&
            Wc    = Wc_active)
        call active_surface%derivative_order(&
            Xt    = [0.8_rk,0.2_rk],&
            order = surface_derivative_order_11,&
            Dgc   = Dgc_dense_active)
        call active_surface%derivative_order_active(&
            Xt           = [0.8_rk,0.2_rk],&
            order        = surface_derivative_order_11,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        allocate(Dgc_reconstructed(size(Dgc_dense_active)), source=0.0_rk)
        do l2 = 0, 1
            do l1 = 0, 1
                i1 = first_active(1) + l1
                i2 = first_active(2) + l2
                Dgc_reconstructed(i1+(i2-1)*3) = Dgc_active(l1+1+2*l2)
            end do
        end do

        call empty_active%derivative_order_active(&
            Xt           = [0.5_rk,0.5_rk],&
            order        = surface_derivative_order_00,&
            first_active = first_active,&
            Dgc          = Dgc_empty)
        call rational_order%err%print()
        call bspline_order%err%print()
        call active_surface%err%print()
        call empty_active%err%print()

        call ut%test(ti)%check(&
            name     = "unset surface active derivative",&
            res      = size(Dgc_empty),&
            expected = 0,&
            msg      = "surface unset active derivative",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0164


    subroutine forcad_nurbs_surface_0165(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz Hessian diagnostic",&
            res      = surface%err%ok,&
            expected = .true.,&
            msg      = "Ansatz Hessian diagnostic is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0165


    subroutine forcad_nurbs_surface_0166(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz Hessian xx scaling",&
            res      = d2T_dX2(1,1,1),&
            expected = 0.125_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "The physical xx derivative must include the x-coordinate scaling",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0166


    subroutine forcad_nurbs_surface_0167(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz Hessian xy scaling",&
            res      = d2T_dX2(1,1,2),&
            expected = 1.0_rk/6.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Ansatz Hessian xy scaling is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0167


    subroutine forcad_nurbs_surface_0168(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz Hessian yy scaling",&
            res      = d2T_dX2(1,2,2),&
            expected = 1.0_rk/18.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "The physical yy derivative must include the y-coordinate scaling",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0168


    subroutine forcad_nurbs_surface_0169(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz Hessian symmetry",&
            res      = maxval(abs(d2T_dX2(:,1,2)-d2T_dX2(:,2,1))),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Mixed physical surface derivatives must be symmetric",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0169


    subroutine forcad_nurbs_surface_0170(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz Hessian partition",&
            res      = maxval(abs(sum(d2T_dX2,dim=1))),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Physical surface second derivatives must sum to zero",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0170


    subroutine forcad_nurbs_surface_0171(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz positive measure",&
            res      = dA > 0.0_rk,&
            expected = .true.,&
            msg      = "Ansatz positive measure is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0171


    subroutine forcad_nurbs_surface_0172(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "rational ansatz partition",&
            res      = sum(T),&
            expected = 1.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Rational surface shape functions must form a partition of unity",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0172


    subroutine forcad_nurbs_surface_0173(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "rational ansatz gradient partition",&
            res      = maxval(abs(sum(dT_dX,dim=1))),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Rational physical surface gradients must sum to zero",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0173


    subroutine forcad_nurbs_surface_0174(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "rational ansatz Hessian partition",&
            res      = maxval(abs(sum(d2T_dX2,dim=1))),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Rational physical surface second derivatives must sum to zero",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0174


    subroutine forcad_nurbs_surface_0175(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "rational ansatz Hessian symmetry",&
            res      = maxval(abs(d2T_dX2(:,1,2)-d2T_dX2(:,2,1))),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Rational mixed physical derivatives must be symmetric",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0175


    subroutine forcad_nurbs_surface_0176(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "rational ansatz x chain rule",&
            res      = sum(d2T_dX2(:,1,1)*Xc2(:,1)),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "The rational Hessian must reproduce the affine x coordinate",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0176


    subroutine forcad_nurbs_surface_0177(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6)
        real(rk) :: Xc2(9,2)
        real(rk) :: hessian_Wc(9)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "rational ansatz y chain rule",&
            res      = sum(d2T_dX2(:,2,2)*Xc2(:,2)),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "The rational Hessian must reproduce the affine y coordinate",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0177


    subroutine forcad_nurbs_surface_0178(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6), Xc2(9,2), Xc3(9,3), hessian_Wc(9), dA, u, v
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        do jj = 1, 3
            v = 0.5_rk*real(jj-1,rk)
            do ii = 1, 3
                point = (jj-1)*3 + ii
                u = 0.5_rk*real(ii-1,rk)
                Xc3(point,1) = u
                if (ii == 3) Xc3(point,1) = Xc3(point,1) + 0.25_rk
                Xc3(point,2) = v + 0.2_rk*u*v
                Xc3(point,3) = 0.0_rk
            end do
        end do
        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc3,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "embedded ansatz Hessian symmetry",&
            res      = maxval(abs(d2T_dX2(:,1,2)-d2T_dX2(:,2,1))),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Embedded-surface mixed physical derivatives must be symmetric",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0178


    subroutine forcad_nurbs_surface_0179(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6), Xc2(9,2), Xc3(9,3), hessian_Wc(9), dA, u, v
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        do jj = 1, 3
            v = 0.5_rk*real(jj-1,rk)
            do ii = 1, 3
                point = (jj-1)*3 + ii
                u = 0.5_rk*real(ii-1,rk)
                Xc3(point,1) = u
                if (ii == 3) Xc3(point,1) = Xc3(point,1) + 0.25_rk
                Xc3(point,2) = v + 0.2_rk*u*v
                Xc3(point,3) = 0.0_rk
            end do
        end do
        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc3,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "embedded ansatz normal component",&
            res      = maxval(abs(d2T_dX2(:,:,3))),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Embedded ansatz normal component is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0179


    subroutine forcad_nurbs_surface_0180(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6), Xc2(9,2), Xc3(9,3), hessian_Wc(9), dA, u, v
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        do jj = 1, 3
            v = 0.5_rk*real(jj-1,rk)
            do ii = 1, 3
                point = (jj-1)*3 + ii
                u = 0.5_rk*real(ii-1,rk)
                Xc3(point,1) = u
                if (ii == 3) Xc3(point,1) = Xc3(point,1) + 0.25_rk
                Xc3(point,2) = v + 0.2_rk*u*v
                Xc3(point,3) = 0.0_rk
            end do
        end do
        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc3,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "embedded ansatz normal symmetry",&
            res      = maxval(abs(d2T_dX2(:,3,:))),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Normal Hessian rows and columns must both vanish",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0180


    subroutine forcad_nurbs_surface_0181(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6), Xc2(9,2), Xc3(9,3), hessian_Wc(9), dA, u, v
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        do jj = 1, 3
            v = 0.5_rk*real(jj-1,rk)
            do ii = 1, 3
                point = (jj-1)*3 + ii
                u = 0.5_rk*real(ii-1,rk)
                Xc3(point,1) = u
                if (ii == 3) Xc3(point,1) = Xc3(point,1) + 0.25_rk
                Xc3(point,2) = v + 0.2_rk*u*v
                Xc3(point,3) = 0.0_rk
            end do
        end do
        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc3,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "embedded ansatz chain rule",&
            res      = maxval(abs([ sum(d2T_dX2(:,1,1)*Xc3(:,1)), sum(d2T_dX2(:,1,2)*Xc3(:,1)), sum(d2T_dX2(:,2,2)*Xc3(:,1)),&
                sum(d2T_dX2(:,1,1)*Xc3(:,2)), sum(d2T_dX2(:,1,2)*Xc3(:,2)), sum(d2T_dX2(:,2,2)*Xc3(:,2))])),&
            expected = 0.0_rk,&
            tol      = HESSIAN_TOL,&
            msg      = "Embedded ansatz chain rule is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0181


    subroutine forcad_nurbs_surface_0182(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_01(2) = [0,1]
        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        type(nurbs_surface) :: surface
        real(rk) :: hessian_knot(6), Xc2(9,2), Xc3(9,3), hessian_Wc(9), dA, u, v
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do jj = 1, 3
            do ii = 1, 3
                point = (jj-1)*3 + ii
                Xc2(point,:) = [real(ii-1,rk), 1.5_rk*real(jj-1,rk)]
                hessian_Wc(point) = 1.0_rk + 0.02_rk*real(ii-1,rk) + 0.03_rk*real(jj-1,rk)
            end do
        end do

        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc2,&
            Wc     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        do jj = 1, 3
            v = 0.5_rk*real(jj-1,rk)
            do ii = 1, 3
                point = (jj-1)*3 + ii
                u = 0.5_rk*real(ii-1,rk)
                Xc3(point,1) = u
                if (ii == 3) Xc3(point,1) = Xc3(point,1) + 0.25_rk
                Xc3(point,2) = v + 0.2_rk*u*v
                Xc3(point,3) = 0.0_rk
            end do
        end do
        call surface%finalize()
        call surface%set(&
            knot1  = hessian_knot,&
            knot2  = hessian_knot,&
            Xc     = Xc3,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_11)

        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            ngauss      = surface_quadrature_order_01)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz invalid quadrature",&
            res      = .not. surface%err%ok .and. size(T) == 0 .and. size(dT_dX) == 0 .and. size(d2T_dX2) == 0 .and. abs(dA) <= &
                tiny(1.0_rk),&
            expected = .true.,&
            msg      = "Invalid quadrature must return empty outputs and a diagnostic",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0182


    subroutine forcad_nurbs_surface_0183(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: family_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk), allocatable :: Xt1(:)
        real(rk), allocatable :: Xt2(:)
        real(rk), allocatable :: Xt_grid(:,:)
        real(rk), allocatable :: Xg_reference(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        call family_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families finite geometry",&
            res      = all(ieee_is_finite(Xg_reference)),&
            expected = .true.,&
            msg      = "Mixed knot families finite geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0183


    subroutine forcad_nurbs_surface_0184(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: family_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk), allocatable :: Xt1(:)
        real(rk), allocatable :: Xt2(:)
        real(rk), allocatable :: Xt_grid(:,:)
        real(rk), allocatable :: Xg_reference(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families create connectivity",&
            res      = size(elem,1),&
            expected = 36,&
            msg      = "A 7 by 7 visualization grid must produce 36 quadrilateral cells",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0184


    subroutine forcad_nurbs_surface_0185(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: family_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk), allocatable :: Xt1(:)
        real(rk), allocatable :: Xt2(:)
        real(rk), allocatable :: Xt_grid(:,:)
        real(rk), allocatable :: Xg_reference(:,:)
        real(rk), allocatable :: Tgrid(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families basis connectivity",&
            res      = size(elem,1),&
            expected = 36,&
            msg      = "Mixed knot families basis connectivity is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0185


    subroutine forcad_nurbs_surface_0186(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: INVARIANT_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: family_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk) :: xi(2)
        real(rk), allocatable :: Xt1(:)
        real(rk), allocatable :: Xt2(:)
        real(rk), allocatable :: Xt_grid(:,:)
        real(rk), allocatable :: Xg_reference(:,:)
        real(rk), allocatable :: active1(:)
        real(rk), allocatable :: active2(:)
        real(rk), allocatable :: T(:)
        real(rk), allocatable :: Tgrid(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()

        active1 = active_knots(family_knot1,6,2)
        active2 = active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        call family_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families partition",&
            res      = sum(T),&
            expected = 1.0_rk,&
            tol      = INVARIANT_TOL,&
            msg      = "Mixed knot families partition is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0186


    subroutine forcad_nurbs_surface_0187(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: family_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk) :: xi(2)
        real(rk), allocatable :: Xt1(:)
        real(rk), allocatable :: Xt2(:)
        real(rk), allocatable :: Xt_grid(:,:)
        real(rk), allocatable :: Xg_reference(:,:)
        real(rk), allocatable :: active1(:)
        real(rk), allocatable :: active2(:)
        real(rk), allocatable :: T(:)
        real(rk), allocatable :: Tgrid(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()

        active1 = active_knots(family_knot1,6,2)
        active2 = active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        elem = family_surface%cmp_elem()
        call family_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families element count",&
            res      = size(elem,1),&
            expected = active_span_count(family_knot1,6,2)*active_span_count(family_knot2,6,2),&
            msg      = "Mixed knot families element count is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0187


    subroutine forcad_nurbs_surface_0188(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_33(2) = [3,3]
        type(nurbs_surface) :: family_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk) :: xi(2)
        real(rk) :: dA
        real(rk), allocatable :: Xt1(:)
        real(rk), allocatable :: Xt2(:)
        real(rk), allocatable :: Xt_grid(:,:)
        real(rk), allocatable :: Xg_reference(:,:)
        real(rk), allocatable :: active1(:), active2(:), T(:), Tgrid(:,:), dT_dX(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()

        active1 = active_knots(family_knot1,6,2)
        active2 = active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        elem = family_surface%cmp_elem()
        call family_surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT_dX,&
            dA       = dA,&
            ngauss   = surface_quadrature_order_33)
        call family_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families ansatz",&
            res      = dA > 0.0_rk,&
            expected = .true.,&
            msg      = "Mixed knot families ansatz is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0188


    subroutine forcad_nurbs_surface_0189(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_33(2) = [3,3]
        real(rk), parameter :: REFINEMENT_TOL = 2.0e-10_rk
        type(nurbs_surface) :: family_surface, refined_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk) :: xi(2)
        real(rk) :: dA
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt_grid(:,:), Xg_reference(:,:), Xg_family(:,:)
        real(rk), allocatable :: active1(:), active2(:), T(:), Tgrid(:,:), dT_dX(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()

        active1 = active_knots(family_knot1,6,2)
        active2 = active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        elem = family_surface%cmp_elem()
        call family_surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT_dX,&
            dA       = dA,&
            ngauss   = surface_quadrature_order_33)

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%insert_knots(1, [xi(1)], [1])
        call refined_surface%insert_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        call family_surface%err%print()
        call refined_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families insertion",&
            res      = Xg_family,&
            expected = Xg_reference,&
            tol      = REFINEMENT_TOL,&
            msg      = "Mixed knot families insertion is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0189


    subroutine forcad_nurbs_surface_0190(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_33(2) = [3,3]
        real(rk), parameter :: REFINEMENT_TOL = 2.0e-10_rk
        type(nurbs_surface) :: family_surface, refined_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk) :: xi(2)
        real(rk) :: dA
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt_grid(:,:), Xg_reference(:,:), Xg_family(:,:)
        real(rk), allocatable :: active1(:), active2(:), T(:), Tgrid(:,:), dT_dX(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()

        active1 = active_knots(family_knot1,6,2)
        active2 = active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        elem = family_surface%cmp_elem()
        call family_surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT_dX,&
            dA       = dA,&
            ngauss   = surface_quadrature_order_33)

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%insert_knots(1, [xi(1)], [1])
        call refined_surface%insert_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        call refined_surface%remove_knots(1, [xi(1)], [1])
        call refined_surface%remove_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        call family_surface%err%print()
        call refined_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families removal",&
            res      = Xg_family,&
            expected = Xg_reference,&
            tol      = REFINEMENT_TOL,&
            msg      = "Mixed knot families removal is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0190


    subroutine forcad_nurbs_surface_0191(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_33(2) = [3,3]
        real(rk), parameter :: REFINEMENT_TOL = 2.0e-10_rk
        type(nurbs_surface) :: family_surface, refined_surface
        real(rk) :: family_knot1(9)
        real(rk) :: family_knot2(9)
        real(rk) :: family_Xc(36,3)
        real(rk) :: xi(2)
        real(rk) :: dA
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt_grid(:,:), Xg_reference(:,:), Xg_family(:,:)
        real(rk), allocatable :: active1(:), active2(:), T(:), Tgrid(:,:), dT_dX(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii
        integer :: jj
        integer :: point

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()

        active1 = active_knots(family_knot1,6,2)
        active2 = active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        elem = family_surface%cmp_elem()
        call family_surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT_dX,&
            dA       = dA,&
            ngauss   = surface_quadrature_order_33)

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%insert_knots(1, [xi(1)], [1])
        call refined_surface%insert_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        call refined_surface%remove_knots(1, [xi(1)], [1])
        call refined_surface%remove_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%elevate_degree(1,1)
        call refined_surface%elevate_degree(2,1)
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        call family_surface%err%print()
        call refined_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families elevation",&
            res      = Xg_family,&
            expected = Xg_reference,&
            tol      = REFINEMENT_TOL,&
            msg      = "Mixed knot families elevation is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0191


    subroutine forcad_nurbs_surface_0192(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_33(2) = [3,3]
        real(rk), parameter :: FIT_TOL = 3.0e-6_rk
        type(nurbs_surface) :: family_surface, refined_surface
        real(rk) :: family_knot1(9), family_knot2(9), family_Xc(36,3), xi(2), dA, fit_error
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt_grid(:,:), Xg_reference(:,:), Xg_family(:,:)
        real(rk), allocatable :: active1(:), active2(:), T(:), Tgrid(:,:), dT_dX(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii, jj, point, ndata(2)

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()

        active1 = active_knots(family_knot1,6,2)
        active2 = active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        elem = family_surface%cmp_elem()
        call family_surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT_dX,&
            dA       = dA,&
            ngauss   = surface_quadrature_order_33)

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%insert_knots(1, [xi(1)], [1])
        call refined_surface%insert_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        call refined_surface%remove_knots(1, [xi(1)], [1])
        call refined_surface%remove_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%elevate_degree(1,1)
        call refined_surface%elevate_degree(2,1)
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()

        ndata = [size(Xt1),size(Xt2)]
        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%lsq_fit_bspline(Xt_grid, Xg_reference, ndata)
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))
        call family_surface%err%print()
        call refined_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families B-spline fit",&
            res      = fit_error,&
            expected = 0.0_rk,&
            tol      = FIT_TOL,&
            msg      = "Mixed knot families B-spline fit is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0192


    subroutine forcad_nurbs_surface_0193(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_quadrature_order_33(2) = [3,3]
        real(rk), parameter :: FIT_TOL = 3.0e-6_rk
        type(nurbs_surface) :: family_surface, refined_surface
        real(rk) :: family_knot1(9), family_knot2(9), family_Xc(36,3), xi(2), dA, fit_error
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt_grid(:,:), Xg_reference(:,:), Xg_family(:,:)
        real(rk), allocatable :: active1(:), active2(:), T(:), Tgrid(:,:), dT_dX(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii, jj, point, ndata(2)

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk]
        family_knot2 = [-1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk]
        do jj = 1, 6
            do ii = 1, 6
                point = (jj-1)*6 + ii
                family_Xc(point,:) = [&
                    real(ii-1,rk),&
                    real(jj-1,rk),&
                    0.02_rk*real((ii-1)*(jj-1),rk)]
            end do
        end do

        call family_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%create(res1=7, res2=7)
        Xt1 = family_surface%get_Xt(1)
        Xt2 = family_surface%get_Xt(2)
        call ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%get_Xg()
        elem = family_surface%get_elem_Xg_vis()
        call family_surface%basis(res1=3, res2=3, Tgc=Tgrid)
        elem = family_surface%get_elem_Xg_vis()

        active1 = active_knots(family_knot1,6,2)
        active2 = active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        elem = family_surface%cmp_elem()
        call family_surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT_dX,&
            dA       = dA,&
            ngauss   = surface_quadrature_order_33)

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%insert_knots(1, [xi(1)], [1])
        call refined_surface%insert_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        call refined_surface%remove_knots(1, [xi(1)], [1])
        call refined_surface%remove_knots(2, [xi(2)], [1])
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%elevate_degree(1,1)
        call refined_surface%elevate_degree(2,1)
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()

        ndata = [size(Xt1),size(Xt2)]
        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%lsq_fit_bspline(Xt_grid, Xg_reference, ndata)
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))

        call refined_surface%set(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%lsq_fit_nurbs(&
            Xt    = Xt_grid,&
            Xdata = Xg_reference,&
            ndata = ndata,&
            maxit = 30,&
            tol   = sqrt(epsilon(1.0_rk)))
        call refined_surface%create(Xt=Xt_grid)
        Xg_family = refined_surface%get_Xg()
        fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))
        call family_surface%err%print()
        call refined_surface%err%print()

        call ut%test(ti)%check(&
            name     = "mixed knot families NURBS fit",&
            res      = fit_error,&
            expected = 0.0_rk,&
            tol      = FIT_TOL,&
            msg      = "Mixed knot families NURBS fit is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0193


    subroutine forcad_nurbs_surface_0194(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: full_break_surface
        real(rk) :: knot1_full(9), knot2_full(4), Xc_full(12,3), Wc_full(12), Xt_eval(10,2)
        real(rk) :: xline(6), zline(6), wline(6), u_eval(5), v_eval(2)
        real(rk), allocatable :: Xg_before(:,:), Xg_after(:,:)
        integer :: ii, jj, point

        knot1_full = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.5_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot2_full = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xline = [0.0_rk, 0.2_rk, 0.5_rk, 0.5_rk, 0.8_rk, 1.0_rk]
        zline = [0.0_rk, 0.8_rk, 0.0_rk, 2.0_rk, 2.8_rk, 2.0_rk]
        wline = [1.0_rk, 0.7_rk, 1.2_rk, 0.9_rk, 1.3_rk, 1.0_rk]
        u_eval = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        v_eval = [0.2_rk, 0.8_rk]
        do jj = 1, 2
            do ii = 1, 6
                point = (jj-1)*6 + ii
                Xc_full(point,:) = [xline(ii),real(jj-1,rk),zline(ii)+0.1_rk*real(jj-1,rk)]
                Wc_full(point) = wline(ii)*(1.0_rk+0.05_rk*real(jj-1,rk))
            end do
        end do
        do jj = 1, 2
            do ii = 1, 5
                point = (jj-1)*5 + ii
                Xt_eval(point,:) = [u_eval(ii),v_eval(jj)]
            end do
        end do

        call full_break_surface%set(knot1_full, knot2_full, Xc_full, Wc_full, degree=[2,1])
        call full_break_surface%create(Xt=Xt_eval)
        Xg_before = full_break_surface%get_Xg()
        call full_break_surface%elevate_degree(1,1)
        call full_break_surface%create(Xt=Xt_eval)
        Xg_after = full_break_surface%get_Xg()
        call full_break_surface%err%print()

        call ut%test(ti)%check(&
            name     = "full-break elevation geometry",&
            res      = Xg_after,&
            expected = Xg_before,&
            tol      = 2.0e-11_rk,&
            msg      = "Full-break elevation geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0194


    subroutine forcad_nurbs_surface_0195(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: full_break_surface
        real(rk) :: knot1_full(9), knot2_full(4), Xc_full(12,3), Wc_full(12), Xt_eval(10,2)
        real(rk) :: xline(6), zline(6), wline(6), u_eval(5), v_eval(2)
        real(rk), allocatable :: Xg_before(:,:), Xg_after(:,:)
        integer :: ii, jj, point

        knot1_full = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.5_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot2_full = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xline = [0.0_rk, 0.2_rk, 0.5_rk, 0.5_rk, 0.8_rk, 1.0_rk]
        zline = [0.0_rk, 0.8_rk, 0.0_rk, 2.0_rk, 2.8_rk, 2.0_rk]
        wline = [1.0_rk, 0.7_rk, 1.2_rk, 0.9_rk, 1.3_rk, 1.0_rk]
        u_eval = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        v_eval = [0.2_rk, 0.8_rk]
        do jj = 1, 2
            do ii = 1, 6
                point = (jj-1)*6 + ii
                Xc_full(point,:) = [xline(ii),real(jj-1,rk),zline(ii)+0.1_rk*real(jj-1,rk)]
                Wc_full(point) = wline(ii)*(1.0_rk+0.05_rk*real(jj-1,rk))
            end do
        end do
        do jj = 1, 2
            do ii = 1, 5
                point = (jj-1)*5 + ii
                Xt_eval(point,:) = [u_eval(ii),v_eval(jj)]
            end do
        end do

        call full_break_surface%set(knot1_full, knot2_full, Xc_full, Wc_full, degree=[2,1])
        call full_break_surface%create(Xt=Xt_eval)
        Xg_before = full_break_surface%get_Xg()
        call full_break_surface%elevate_degree(1,1)
        call full_break_surface%create(Xt=Xt_eval)
        Xg_after = full_break_surface%get_Xg()
        call full_break_surface%err%print()

        call ut%test(ti)%check(&
            name     = "full-break elevation degree",&
            res      = full_break_surface%get_degree(),&
            expected = [3,1],&
            msg      = "Full-break elevation degree is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0195


    subroutine forcad_nurbs_surface_0196(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: NGAUSS(2) = [2,2]
        real(rk), parameter :: H = 1.0e-10_rk
        type(nurbs_surface) :: tiny_surface_2d
        real(rk) :: linear_knot(4)
        real(rk) :: Xc2_tiny(4,2)
        real(rk) :: Xc3_tiny(4,3)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:)
        integer :: i1, i2, point

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        do i2 = 1, 2
            do i1 = 1, 2
                point = (i2-1)*2 + i1
                Xc2_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H]
                Xc3_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H,0.0_rk]
            end do
        end do

        call tiny_surface_2d%set(linear_knot, linear_knot, Xc2_tiny, degree=[1,1])
        call tiny_surface_2d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_2d%err%print()

        call ut%test(ti)%check(&
            name     = "tiny planar ansatz diagnostic",&
            res      = tiny_surface_2d%err%ok,&
            expected = .true.,&
            msg      = "A regular surface remains valid when its physical scale is small",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0196


    subroutine forcad_nurbs_surface_0197(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: NGAUSS(2) = [2,2]
        real(rk), parameter :: H = 1.0e-10_rk
        type(nurbs_surface) :: tiny_surface_2d
        real(rk) :: linear_knot(4)
        real(rk) :: Xc2_tiny(4,2)
        real(rk) :: Xc3_tiny(4,3)
        real(rk) :: dA
        real(rk), allocatable :: T(:), dT_dX(:,:)
        integer :: i1, i2, point

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        do i2 = 1, 2
            do i1 = 1, 2
                point = (i2-1)*2 + i1
                Xc2_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H]
                Xc3_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H,0.0_rk]
            end do
        end do

        call tiny_surface_2d%set(linear_knot, linear_knot, Xc2_tiny, degree=[1,1])
        call tiny_surface_2d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_2d%err%print()

        call ut%test(ti)%check(&
            name     = "tiny planar ansatz measure",&
            res      = dA > 0.0_rk,&
            expected = .true.,&
            msg      = "A small regular planar surface must retain positive measure",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0197


    subroutine forcad_nurbs_surface_0198(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: NGAUSS(2) = [2,2]
        real(rk), parameter :: H = 1.0e-10_rk
        type(nurbs_surface) :: tiny_surface_2d
        real(rk) :: linear_knot(4), Xc2_tiny(4,2), Xc3_tiny(4,3), area, dA
        real(rk), allocatable :: T(:), dT_dX(:,:)
        integer :: i1, i2, point

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        do i2 = 1, 2
            do i1 = 1, 2
                point = (i2-1)*2 + i1
                Xc2_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H]
                Xc3_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H,0.0_rk]
            end do
        end do

        call tiny_surface_2d%set(linear_knot, linear_knot, Xc2_tiny, degree=[1,1])
        call tiny_surface_2d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_2d%cmp_area(area, ngauss=NGAUSS)
        call tiny_surface_2d%err%print()

        call ut%test(ti)%check(&
            name     = "tiny planar area",&
            res      = area/(H*H),&
            expected = 1.0_rk,&
            tol      = 2.0e-12_rk,&
            msg      = "Area integration must be relative-scale robust",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0198


    subroutine forcad_nurbs_surface_0199(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: NGAUSS(2) = [2,2]
        real(rk), parameter :: H = 1.0e-10_rk
        type(nurbs_surface) :: tiny_surface_2d, tiny_surface_3d
        real(rk) :: linear_knot(4), Xc2_tiny(4,2), Xc3_tiny(4,3), area, dA
        real(rk), allocatable :: T(:), dT_dX(:,:)
        integer :: i1, i2, point

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        do i2 = 1, 2
            do i1 = 1, 2
                point = (i2-1)*2 + i1
                Xc2_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H]
                Xc3_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H,0.0_rk]
            end do
        end do

        call tiny_surface_2d%set(linear_knot, linear_knot, Xc2_tiny, degree=[1,1])
        call tiny_surface_2d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_2d%cmp_area(area, ngauss=NGAUSS)

        call tiny_surface_3d%set(linear_knot, linear_knot, Xc3_tiny, degree=[1,1])
        call tiny_surface_3d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_2d%err%print()
        call tiny_surface_3d%err%print()

        call ut%test(ti)%check(&
            name     = "tiny embedded ansatz diagnostic",&
            res      = tiny_surface_3d%err%ok,&
            expected = .true.,&
            msg      = "A small regular embedded surface must remain valid",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0199


    subroutine forcad_nurbs_surface_0200(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: NGAUSS(2) = [2,2]
        real(rk), parameter :: H = 1.0e-10_rk
        type(nurbs_surface) :: tiny_surface_2d, tiny_surface_3d
        real(rk) :: linear_knot(4), Xc2_tiny(4,2), Xc3_tiny(4,3), area, dA
        real(rk), allocatable :: T(:), dT_dX(:,:)
        integer :: i1, i2, point

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        do i2 = 1, 2
            do i1 = 1, 2
                point = (i2-1)*2 + i1
                Xc2_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H]
                Xc3_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H,0.0_rk]
            end do
        end do

        call tiny_surface_2d%set(linear_knot, linear_knot, Xc2_tiny, degree=[1,1])
        call tiny_surface_2d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_2d%cmp_area(area, ngauss=NGAUSS)

        call tiny_surface_3d%set(linear_knot, linear_knot, Xc3_tiny, degree=[1,1])
        call tiny_surface_3d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_2d%err%print()
        call tiny_surface_3d%err%print()

        call ut%test(ti)%check(&
            name     = "tiny embedded ansatz measure",&
            res      = dA > 0.0_rk,&
            expected = .true.,&
            msg      = "A small regular embedded surface must retain positive measure",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0200


    subroutine forcad_nurbs_surface_0201(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: NGAUSS(2) = [2,2]
        real(rk), parameter :: H = 1.0e-10_rk
        type(nurbs_surface) :: tiny_surface_2d, tiny_surface_3d
        real(rk) :: linear_knot(4), Xc2_tiny(4,2), Xc3_tiny(4,3), area, dA
        real(rk), allocatable :: T(:), dT_dX(:,:)
        integer :: i1, i2, point

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        do i2 = 1, 2
            do i1 = 1, 2
                point = (i2-1)*2 + i1
                Xc2_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H]
                Xc3_tiny(point,:) = [real(i1-1,rk)*H,real(i2-1,rk)*H,0.0_rk]
            end do
        end do

        call tiny_surface_2d%set(linear_knot, linear_knot, Xc2_tiny, degree=[1,1])
        call tiny_surface_2d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_2d%cmp_area(area, ngauss=NGAUSS)

        call tiny_surface_3d%set(linear_knot, linear_knot, Xc3_tiny, degree=[1,1])
        call tiny_surface_3d%ansatz(1, 1, T, dT_dX, dA, ngauss=NGAUSS)
        call tiny_surface_3d%cmp_area(area, ngauss=NGAUSS)
        call tiny_surface_2d%err%print()
        call tiny_surface_3d%err%print()

        call ut%test(ti)%check(&
            name     = "tiny embedded area",&
            res      = area/(H*H),&
            expected = 1.0_rk,&
            tol      = 2.0e-12_rk,&
            msg      = "Embedded area integration must be relative-scale robust",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0201


    subroutine forcad_nurbs_surface_0202(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), linear_knot(4), ring(6,2), periodic_Xc(12,3), periodic_Wc(12), ring_Wc(6)
        integer :: i1
        integer :: i2
        integer :: n

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        ring_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                periodic_Xc(n,:) = [ring(i1,1), ring(i1,2), real(i2-1,rk)]
                periodic_Wc(n) = ring_Wc(i1)
            end do
        end do

        call periodic_surface%set(&
            knot1    = periodic_knot,&
            knot2    = linear_knot,&
            Xc       = periodic_Xc,&
            Wc       = periodic_Wc,&
            degree   = [2,1],&
            wrap_parameters = [.true.,.false.])
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "periodic surface parameter wrapping",&
            res      = periodic_surface%get_parameter_wrapping(1),&
            expected = .true.,&
            msg      = "Periodic surface parameter wrapping is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0202


    subroutine forcad_nurbs_surface_0203(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), linear_knot(4), ring(6,2), periodic_Xc(12,3), periodic_Wc(12), ring_Wc(6)
        integer :: i1
        integer :: i2
        integer :: n

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        ring_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                periodic_Xc(n,:) = [ring(i1,1), ring(i1,2), real(i2-1,rk)]
                periodic_Wc(n) = ring_Wc(i1)
            end do
        end do

        call periodic_surface%set(&
            knot1    = periodic_knot,&
            knot2    = linear_knot,&
            Xc       = periodic_Xc,&
            Wc       = periodic_Wc,&
            degree   = [2,1],&
            wrap_parameters = [.true.,.false.])
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "bounded surface second direction",&
            res      = periodic_surface%get_parameter_wrapping(2),&
            expected = .false.,&
            msg      = "Enabling one surface direction must not wrap another direction",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0203


    subroutine forcad_nurbs_surface_0204(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: PERIODIC_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), linear_knot(4), ring(6,2), periodic_Xc(12,3), periodic_Wc(12), ring_Wc(6)
        integer :: i1
        integer :: i2
        integer :: n

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        ring_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                periodic_Xc(n,:) = [ring(i1,1), ring(i1,2), real(i2-1,rk)]
                periodic_Wc(n) = ring_Wc(i1)
            end do
        end do

        call periodic_surface%set(&
            knot1    = periodic_knot,&
            knot2    = linear_knot,&
            Xc       = periodic_Xc,&
            Wc       = periodic_Wc,&
            degree   = [2,1],&
            wrap_parameters = [.true.,.false.])
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "wrapped periodic NURBS surface geometry",&
            res      = periodic_surface%cmp_Xg([10.75_rk,0.35_rk]),&
            expected = periodic_surface%cmp_Xg([2.75_rk,0.35_rk]),&
            tol      = PERIODIC_TOL,&
            msg      = "Wrapped periodic NURBS surface geometry is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0204


    subroutine forcad_nurbs_surface_0205(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: PERIODIC_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), linear_knot(4), ring(6,2), periodic_Xc(12,3), periodic_Wc(12), ring_Wc(6)
        real(rk), allocatable :: T_start(:), T_wrapped(:), dT_start(:,:), dT_wrapped(:,:)
        integer :: i1
        integer :: i2
        integer :: n

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        ring_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                periodic_Xc(n,:) = [ring(i1,1), ring(i1,2), real(i2-1,rk)]
                periodic_Wc(n) = ring_Wc(i1)
            end do
        end do

        call periodic_surface%set(&
            knot1    = periodic_knot,&
            knot2    = linear_knot,&
            Xc       = periodic_Xc,&
            Wc       = periodic_Wc,&
            degree   = [2,1],&
            wrap_parameters = [.true.,.false.])
        call periodic_surface%derivative([2.75_rk,0.35_rk], dT_start, T_start)
        call periodic_surface%derivative([-1.25_rk,0.35_rk], dT_wrapped, T_wrapped)
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "wrapped periodic NURBS surface basis",&
            res      = T_wrapped,&
            expected = T_start,&
            tol      = PERIODIC_TOL,&
            msg      = "Wrapped periodic NURBS surface basis is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0205


    subroutine forcad_nurbs_surface_0206(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: PERIODIC_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), linear_knot(4), ring(6,2), periodic_Xc(12,3), periodic_Wc(12), ring_Wc(6)
        real(rk), allocatable :: T_start(:), T_wrapped(:), dT_start(:,:), dT_wrapped(:,:)
        integer :: i1
        integer :: i2
        integer :: n

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        ring_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                periodic_Xc(n,:) = [ring(i1,1), ring(i1,2), real(i2-1,rk)]
                periodic_Wc(n) = ring_Wc(i1)
            end do
        end do

        call periodic_surface%set(&
            knot1    = periodic_knot,&
            knot2    = linear_knot,&
            Xc       = periodic_Xc,&
            Wc       = periodic_Wc,&
            degree   = [2,1],&
            wrap_parameters = [.true.,.false.])
        call periodic_surface%derivative([2.75_rk,0.35_rk], dT_start, T_start)
        call periodic_surface%derivative([-1.25_rk,0.35_rk], dT_wrapped, T_wrapped)
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "wrapped periodic NURBS surface derivatives",&
            res      = dT_wrapped,&
            expected = dT_start,&
            tol      = PERIODIC_TOL,&
            msg      = "Wrapped periodic NURBS surface derivatives are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0206


    subroutine forcad_nurbs_surface_0207(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), linear_knot(4), ring(6,2), periodic_Xc(12,3), periodic_Wc(12), ring_Wc(6)
        real(rk), allocatable :: T_start(:), T_wrapped(:), dT_start(:,:), dT_wrapped(:,:)
        integer :: i1
        integer :: i2
        integer :: n

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        ring_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                periodic_Xc(n,:) = [ring(i1,1), ring(i1,2), real(i2-1,rk)]
                periodic_Wc(n) = ring_Wc(i1)
            end do
        end do

        call periodic_surface%set(&
            knot1    = periodic_knot,&
            knot2    = linear_knot,&
            Xc       = periodic_Xc,&
            Wc       = periodic_Wc,&
            degree   = [2,1],&
            wrap_parameters = [.true.,.false.])
        call periodic_surface%derivative([2.75_rk,0.35_rk], dT_start, T_start)
        call periodic_surface%derivative([-1.25_rk,0.35_rk], dT_wrapped, T_wrapped)
        call periodic_surface%insert_knots(1, [3.5_rk], [1])
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "parameter wrapping after surface refinement",&
            res      = periodic_surface%get_parameter_wrapping(1),&
            expected = .true.,&
            msg      = "Parameter wrapping after surface refinement is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0207


    subroutine forcad_nurbs_surface_0208(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: PERIODIC_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), linear_knot(4), ring(6,2), periodic_Xc(12,3), periodic_Wc(12), ring_Wc(6)
        real(rk), allocatable :: T_start(:), T_wrapped(:), dT_start(:,:), dT_wrapped(:,:)
        integer :: i1
        integer :: i2
        integer :: n

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        ring_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                periodic_Xc(n,:) = [ring(i1,1), ring(i1,2), real(i2-1,rk)]
                periodic_Wc(n) = ring_Wc(i1)
            end do
        end do

        call periodic_surface%set(&
            knot1    = periodic_knot,&
            knot2    = linear_knot,&
            Xc       = periodic_Xc,&
            Wc       = periodic_Wc,&
            degree   = [2,1],&
            wrap_parameters = [.true.,.false.])
        call periodic_surface%derivative([2.75_rk,0.35_rk], dT_start, T_start)
        call periodic_surface%derivative([-1.25_rk,0.35_rk], dT_wrapped, T_wrapped)
        call periodic_surface%insert_knots(1, [3.5_rk], [1])
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "periodic surface refinement wrapping",&
            res      = periodic_surface%cmp_Xg([10.75_rk,0.35_rk]),&
            expected = periodic_surface%cmp_Xg([2.75_rk,0.35_rk]),&
            tol      = PERIODIC_TOL,&
            msg      = "A refined periodic surface must retain repeated evaluation",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0208


    subroutine forcad_nurbs_surface_0209(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: periodic_surface
        real(rk) :: periodic_knot(9), linear_knot(4), ring(6,2), periodic_Xc(12,3), periodic_Wc(12), ring_Wc(6)
        real(rk), allocatable :: T_start(:), T_wrapped(:), dT_start(:,:), dT_wrapped(:,:)
        character(len=512) :: iges_line
        integer :: i1, i2, n, iges_unit, ios
        logical :: found

        periodic_knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk]
        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        ring_Wc = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                periodic_Xc(n,:) = [ring(i1,1), ring(i1,2), real(i2-1,rk)]
                periodic_Wc(n) = ring_Wc(i1)
            end do
        end do

        call periodic_surface%set(&
            knot1    = periodic_knot,&
            knot2    = linear_knot,&
            Xc       = periodic_Xc,&
            Wc       = periodic_Wc,&
            degree   = [2,1],&
            wrap_parameters = [.true.,.false.])
        call periodic_surface%derivative([2.75_rk,0.35_rk], dT_start, T_start)
        call periodic_surface%derivative([-1.25_rk,0.35_rk], dT_wrapped, T_wrapped)
        call periodic_surface%export_iges(output_dir//"forcad_periodic_surface.iges")
        found = .false.
        open(newunit=iges_unit, file=output_dir//"forcad_periodic_surface.iges", status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(iges_unit, "(A)", iostat=ios) iges_line
                if (ios /= 0) exit
                if (index(iges_line, "128,5,1,2,1,1,0,0,1,0") > 0) then
                    found = .true.
                    exit
                end if
            end do
            close(iges_unit)
        end if
        call periodic_surface%err%print()

        call ut%test(ti)%check(&
            name     = "periodic surface IGES properties",&
            res      = found,&
            expected = .true.,&
            msg      = "Periodic surface IGES properties are incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0209


    subroutine forcad_nurbs_surface_0210(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: export_surface, copied_surface
        real(rk) :: linear_knot(4), export_Xc(4,3)

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        export_Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        export_Xc(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        export_Xc(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        export_Xc(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]

        call export_surface%set(linear_knot, linear_knot, export_Xc, degree=[1,1])
        copied_surface = export_surface
        call export_surface%modify_Xc(5.0_rk, 1, 1)
        call export_surface%err%print()
        call copied_surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface intrinsic assignment deep copy",&
            res      = copied_surface%get_Xc(1,1),&
            expected = 0.0_rk,&
            tol      = 0.0_rk,&
            msg      = "Surface intrinsic assignment deep copy is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0210


    subroutine forcad_nurbs_surface_0211(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: vtkfile = "forcad_test_surface_Xth_in_Xg.vtk"
        character(len=*), parameter :: vtk_header = "# vtk DataFile Version 2.0"
        type(nurbs_surface) :: export_surface, copied_surface
        real(rk) :: linear_knot(4), export_Xc(4,3)
        character(len=len(vtk_header)) :: actual_header
        integer :: file_unit, io_status
        logical :: file_exists

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        export_Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        export_Xc(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        export_Xc(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        export_Xc(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]

        call export_surface%set(linear_knot, linear_knot, export_Xc, degree=[1,1])
        copied_surface = export_surface
        call export_surface%modify_Xc(5.0_rk, 1, 1)

        open(newunit=file_unit, file=output_dir//vtkfile, status="replace")
        close(file_unit, status="delete")
        call copied_surface%export_Xth_in_Xg(output_dir//vtkfile, res=3)
        actual_header = ""
        io_status = 1
        inquire(file=output_dir//vtkfile, exist=file_exists)
        if (file_exists) then
            open(&
                newunit = file_unit,&
                file    = output_dir//vtkfile,&
                access  = "stream",&
                form    = "unformatted",&
                action  = "read",&
                status  = "old",&
                iostat  = io_status)
            if (io_status == 0) then
                read(file_unit, iostat=io_status) actual_header
                close(file_unit)
            end if
        end if
        call export_surface%err%print()
        call copied_surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface export Xth in Xg",&
            res      = file_exists .and. io_status == 0 .and. actual_header == vtk_header,&
            expected = .true.,&
            msg      = "Surface export Xth in Xg is incorrect.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0211


    subroutine forcad_nurbs_surface_0212(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot1(8) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(10,3) = reshape([&
            0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [10,3])
        type(nurbs_surface) :: surface
        real(rk), allocatable :: knot_after(:), Xc_after(:,:)
        logical :: preserved

        call surface%set(knot1, knot2, Xc)
        call surface%remove_knots(1, [0.5_rk], [1])
        call surface%err%print()

        knot_after = surface%get_knot(1)
        Xc_after = surface%get_Xc()
        preserved = surface%err%ok .and. size(knot_after) == size(knot1) .and. &
            size(Xc_after,1) == size(Xc,1) .and. size(Xc_after,2) == size(Xc,2)
        if (preserved) preserved = maxval(abs(knot_after-knot1)) <= epsilon(1.0_rk) .and. &
            maxval(abs(Xc_after-Xc)) <= epsilon(1.0_rk)

        call ut%test(ti)%check(&
            name     = "surface rejects geometry-changing removal",&
            res      = preserved,&
            expected = .true.,&
            msg      = "Surface removal changed nonremovable geometry.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0212


    subroutine forcad_nurbs_surface_0213(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface

        call surface%set_tetragon([1.0_rk,1.0_rk], [2,2])
        call surface%set(&
            Xth_dir1    = [0.0_rk,0.5_rk,1.0_rk],&
            Xth_dir2    = [0.0_rk,0.5_rk,1.0_rk],&
            degree      = [2,2],&
            continuity1 = [-1,1,-1],&
            continuity2 = [-1,1,-1])
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "set2 clears old surface controls",&
            res      = size(surface%get_Xc(),1),&
            expected = 0,&
            msg      = "Omitting Xc must remove the previous surface controls.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0213


    subroutine forcad_nurbs_surface_0214(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: filename = "forcad_wrapped_open_surface.iges"
        type(nurbs_surface) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk], [4,3])
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call surface%set(&
            knot1           = knot,&
            knot2           = knot,&
            Xc              = Xc,&
            degree          = [1,1],&
            wrap_parameters = [.true.,.true.])
        call surface%export_iges(output_dir//filename)
        found = .false.
        open(newunit=iges_unit, file=output_dir//filename, status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(iges_unit, "(A)", iostat=ios) iges_line
                if (ios /= 0) exit
                if (index(iges_line, "128,1,1,1,1,0,0,1,0,0") > 0) then
                    found = .true.
                    exit
                end if
            end do
            close(iges_unit)
        end if
        open(newunit=iges_unit, file=output_dir//filename, status="old", iostat=ios)
        if (ios == 0) close(iges_unit, status="delete")
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "wrapped open surface IGES properties",&
            res      = found,&
            expected = .true.,&
            msg      = "Wrapping must not mark open surface directions closed.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0214


    subroutine forcad_nurbs_surface_0215(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: filename = "forcad_closed_ring.iges"
        type(nurbs_surface) :: surface
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call surface%set_ring([0.0_rk,0.0_rk,0.0_rk], 1.0_rk, 2.0_rk)
        call surface%export_iges(output_dir//filename)
        found = .false.
        open(newunit=iges_unit, file=output_dir//filename, status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(iges_unit, "(A)", iostat=ios) iges_line
                if (ios /= 0) exit
                if (index(iges_line, "128,6,1,2,1,1,0,0,0,0") > 0) then
                    found = .true.
                    exit
                end if
            end do
            close(iges_unit)
        end if
        open(newunit=iges_unit, file=output_dir//filename, status="old", iostat=ios)
        if (ios == 0) close(iges_unit, status="delete")
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "clamped ring IGES properties",&
            res      = found,&
            expected = .true.,&
            msg      = "A clamped ring must be closed only in its first direction.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0215


    subroutine forcad_nurbs_surface_0216(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface
        real(rk), parameter :: periodic_knot(9) = [&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: ring_Wc(6) = [1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]
        real(rk) :: ring(6,2), Xc(12,3), Wc(12)
        integer :: i1, i2, n

        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                Xc(n,:) = [ring(i1,1),ring(i1,2),real(i2-1,rk)]
                Wc(n) = ring_Wc(i1)
            end do
        end do

        call surface%set(&
            knot1  = periodic_knot,&
            knot2  = linear_knot,&
            Xc     = Xc,&
            Wc     = Wc,&
            degree = [2,1])
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface directional topology",&
            res      = surface%get_parameter_topology(1) == "periodic" .and. &
                surface%get_parameter_topology(2) == "bounded",&
            expected = .true.,&
            msg      = "Surface parameter topologies were classified incorrectly.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0216


    subroutine forcad_nurbs_surface_0217(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface
        real(rk), parameter :: periodic_knot(9) = [&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        integer, parameter :: expected_map(12) = [1,2,3,4,1,2,5,6,7,8,5,6]
        real(rk) :: ring(6,2), Xc(12,3)
        integer, allocatable :: map(:)
        integer :: i1, i2, n

        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                Xc(n,:) = [ring(i1,1),ring(i1,2),real(i2-1,rk)]
            end do
        end do

        call surface%set(&
            knot1  = periodic_knot,&
            knot2  = linear_knot,&
            Xc     = Xc,&
            degree = [2,1])
        map = surface%cmp_dof_map()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface periodic DOF map",&
            res      = map,&
            expected = expected_map,&
            msg      = "Repeated periodic surface layers were not identified.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0217


    subroutine forcad_nurbs_surface_0218(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface
        real(rk), parameter :: periodic_knot(9) = [&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: ring_Wc(6) = [1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]
        real(rk) :: ring(6,2), Xc(12,3), Wc(12)
        integer :: i1, i2, n

        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                Xc(n,:) = [ring(i1,1),ring(i1,2),real(i2-1,rk)]
                Wc(n) = ring_Wc(i1)
            end do
        end do

        call surface%set(&
            knot1  = periodic_knot,&
            knot2  = linear_knot,&
            Xc     = Xc,&
            Wc     = Wc,&
            degree = [2,1])
        call surface%elevate_degree(1, 1)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface elevated periodic topology",&
            res      = surface%get_parameter_topology(1) == "periodic",&
            expected = .true.,&
            msg      = "Surface degree elevation lost periodic topology.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0218


    subroutine forcad_nurbs_surface_0219(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 32768.0_rk*epsilon(1.0_rk)
        type(nurbs_surface) :: surface
        real(rk), parameter :: periodic_knot(9) = [&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: ring_Wc(6) = [1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]
        real(rk), parameter :: Xt(2,5) = reshape([&
            2.0_rk,0.0_rk,2.2_rk,0.3_rk,3.1_rk,0.5_rk,&
            4.4_rk,0.7_rk,6.0_rk,1.0_rk], [2,5])
        real(rk) :: ring(6,2), Xc(12,3), Wc(12)
        real(rk) :: actual(5,3), expected(5,3)
        integer :: i, i1, i2, n

        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                Xc(n,:) = [ring(i1,1),ring(i1,2),real(i2-1,rk)]
                Wc(n) = ring_Wc(i1)
            end do
        end do
        call surface%set(&
            knot1  = periodic_knot,&
            knot2  = linear_knot,&
            Xc     = Xc,&
            Wc     = Wc,&
            degree = [2,1])
        do i = 1, size(Xt,2)
            expected(i,:) = surface%cmp_Xg(Xt(:,i))
        end do
        call surface%elevate_degree(1, 1)
        do i = 1, size(Xt,2)
            actual(i,:) = surface%cmp_Xg(Xt(:,i))
        end do
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface periodic elevation geometry",&
            res      = actual,&
            expected = expected,&
            tol      = tol,&
            msg      = "Periodic degree elevation changed surface geometry.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0219


    subroutine forcad_nurbs_surface_0220(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_surface) :: surface
        real(rk), parameter :: periodic_knot(9) = [&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: ring(6,2), Xc(12,3)
        integer, allocatable :: removed(:)
        integer :: i1, i2, n

        ring(1,:) = [ 1.0_rk, 0.0_rk]
        ring(2,:) = [ 0.0_rk, 1.0_rk]
        ring(3,:) = [-1.0_rk, 0.0_rk]
        ring(4,:) = [ 0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        do i2 = 1, 2
            do i1 = 1, 6
                n = i1 + (i2-1)*6
                Xc(n,:) = [ring(i1,1),ring(i1,2),real(i2-1,rk)]
            end do
        end do

        call surface%set(&
            knot1  = periodic_knot,&
            knot2  = linear_knot,&
            Xc     = Xc,&
            degree = [2,1])
        call surface%remove_knots(1, [4.0_rk], [1],removed)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "nonremovable periodic surface preserves topology",&
            res      = surface%err%ok .and. all(removed==0) .and. surface%get_parameter_topology(1)=="periodic",&
            expected = .true.,&
            msg      = "Periodic removal must not destroy surface topology.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0220


    subroutine forcad_nurbs_surface_0221(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk], [4,2])
        integer, parameter :: degree(2) = [1,1]
        integer, parameter :: ngauss(2) = [1,1]
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Tgc(:), dTgc_dXg(:,:), d2Tgc_dXg2(:,:,:)
        real(rk) :: dA

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = degree)
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = Tgc,&
            dTgc_dXg    = dTgc_dXg,&
            dA          = dA,&
            ngauss      = ngauss,&
            d2Tgc_dXg2  = d2Tgc_dXg2,&
            strict      = .true.)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "strict surface rejects inversion",&
            res      = .not. surface%err%ok .and. abs(dA) <= tiny(1.0_rk) .and. &
                maxval(abs(dTgc_dXg)) <= tiny(1.0_rk) .and. &
                maxval(abs(d2Tgc_dXg2)) <= tiny(1.0_rk),&
            expected = .true.,&
            msg      = "Strict ansatz accepted an inverted surface map.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0221


    subroutine forcad_nurbs_surface_0222(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk], [4,2])
        integer, parameter :: degree(2) = [1,1]
        integer, parameter :: ngauss(2) = [1,1]
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Tgc(:), dTgc_dXg(:,:)
        real(rk) :: dA

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = degree)
        call surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = Tgc,&
            dTgc_dXg = dTgc_dXg,&
            dA       = dA,&
            ngauss   = ngauss)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface default measures inversion",&
            res      = surface%err%ok .and. dA > 0.0_rk .and. &
                all(ieee_is_finite(dTgc_dXg)),&
            expected = .true.,&
            msg      = "Default ansatz lost absolute surface measure.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0222


    subroutine forcad_nurbs_surface_0223(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        integer, parameter :: degree(2) = [1,1]
        integer, parameter :: ngauss(2) = [1,1]
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Tgc(:), dTgc_dXg(:,:)
        real(rk) :: dA

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = degree)
        call surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = Tgc,&
            dTgc_dXg = dTgc_dXg,&
            dA       = dA,&
            ngauss   = ngauss,&
            strict   = .true.)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "strict surface accepts orientation",&
            res      = surface%err%ok .and. dA > 0.0_rk .and. &
                all(ieee_is_finite(dTgc_dXg)),&
            expected = .true.,&
            msg      = "Strict ansatz rejected a positive surface map.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0223


    subroutine forcad_nurbs_surface_0224(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 128.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), parameter :: X(3,2) = reshape([&
            0.0_rk,1.0_rk,0.5_rk,&
            0.0_rk,0.25_rk,1.0_rk], [3,2])
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xt1(:), Xt2(:), Xg(:,:)
        integer, allocatable :: elem(:,:)
        real(rk) :: nearest_Xg(2), nearest_Xt(2)
        integer :: id

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = [1,1])
        call surface%create(res1=4, res2=3)
        call surface%put_to_nurbs(X)
        call surface%nearest_point(&
            point_Xg   = [1.0_rk,0.25_rk],&
            nearest_Xg = nearest_Xg,&
            nearest_Xt = nearest_Xt,&
            id         = id)
        Xt1 = surface%get_Xt(1)
        Xt2 = surface%get_Xt(2)
        Xg = surface%get_Xg()
        elem = surface%get_elem_Xg_vis()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "put_to_nurbs surface cache replacement",&
            res      = surface%err%ok .and. all(surface%get_ng() == [3,1]) .and. &
                size(Xt1) == 0 .and. size(Xt2) == 0 .and. &
                all(shape(Xg) == [3,2]) .and. all(shape(elem) == [0,4]) .and. &
                id == 2 .and. maxval(abs(nearest_Xt-[1.0_rk,0.25_rk])) <= tol .and. &
                maxval(abs(nearest_Xg-[1.0_rk,0.25_rk])) <= tol,&
            expected = .true.,&
            msg      = "Surface parameter tuples and geometry cache are inconsistent.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0224


    subroutine forcad_nurbs_surface_0225(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 128.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot1(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: u(9) = [&
            0.0_rk,0.125_rk,0.25_rk,0.375_rk,0.5_rk,&
            0.625_rk,0.75_rk,0.875_rk,1.0_rk]
        real(rk), parameter :: y(9) = [&
            -0.52613569629176171_rk,-2.7932097690057072_rk,&
            -0.12457766409497265_rk,-1.0921215668918383_rk,&
            -0.10431650515569141_rk,-1.1755376952645962_rk,&
            -2.2127487058295481_rk,0.02135077665918364_rk,&
            -0.26585387032100716_rk]
        type(nurbs_surface) :: surface
        real(rk) :: Xt(18,2), Xdata(18,2), Xc(8,2)
        real(rk), allocatable :: Wc(:)
        integer :: i, j, point
        logical :: fit_failed

        do j = 1, 2
            do i = 1, 9
                point = (j-1)*9 + i
                Xt(point,:) = [u(i),real(j-1,rk)]
                Xdata(point,:) = [y(i),real(j-1,rk)]
            end do
            do i = 1, 4
                point = (j-1)*4 + i
                Xc(point,:) = [real(i-1,rk),real(j-1,rk)]
            end do
        end do

        call surface%set(&
            knot1  = knot1,&
            knot2  = knot2,&
            Xc     = Xc,&
            degree = [2,1])
        call surface%lsq_fit_nurbs(&
            Xt       = Xt,&
            Xdata    = Xdata,&
            ndata    = [9,2],&
            maxit    = 2,&
            tol      = 0.0_rk,&
            mu0      = 0.0_rk,&
            reg_logw = 0.0_rk)
        fit_failed = .not. surface%err%ok
        call surface%err%print()
        call surface%err%reset()
        Wc = surface%get_Wc()

        call ut%test(ti)%check(&
            name     = "surface NURBS fit maxit rollback",&
            res      = fit_failed .and. size(Wc) == 8 .and. &
                maxval(abs(Wc-1.0_rk)) <= tol,&
            expected = .true.,&
            msg      = "Surface fit retained a pending trial after maxit.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0225


    subroutine forcad_nurbs_surface_0226(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        type(nurbs_surface) :: surface
        real(rk) :: nearest_Xt(2), nearest_Xg(2)

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = [1,1])
        call surface%nearest_point2(&
            point_Xg   = [-1.0_rk,0.37_rk],&
            tol        = tol,&
            maxit      = 5,&
            nearest_Xt = nearest_Xt,&
            nearest_Xg = nearest_Xg)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface projected boundary descent",&
            res      = surface%err%ok .and. &
                maxval(abs(nearest_Xt-[0.0_rk,0.37_rk])) <= tol .and. &
                maxval(abs(nearest_Xg-[0.0_rk,0.37_rk])) <= tol,&
            expected = .true.,&
            msg      = "An active surface bound blocked free-direction descent.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0226


    subroutine forcad_nurbs_surface_0227(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 8192.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.2_rk,-0.1_rk,0.3_rk], [4,3])
        real(rk), parameter :: Wc(4) = [1.0_rk,2.0_rk,3.0_rk,4.0_rk]
        type(nurbs_surface) :: reference, small_scale, large_scale
        real(rk), allocatable :: Xg_ref(:), Xg_small(:), Xg_large(:)
        real(rk), allocatable :: T_ref(:), T_small(:), T_large(:)
        real(rk), allocatable :: dT_ref(:,:), dT_small(:,:), dT_large(:,:)
        real(rk), allocatable :: d2T_ref(:,:), d2T_small(:,:), d2T_large(:,:)

        call reference%set(knot, knot, Xc, Wc, degree=[1,1])
        call small_scale%set(knot, knot, Xc, 1.0e-200_rk*Wc, degree=[1,1])
        call large_scale%set(knot, knot, Xc, 1.0e200_rk*Wc, degree=[1,1])
        Xg_ref = reference%cmp_Xg([0.37_rk,0.61_rk])
        Xg_small = small_scale%cmp_Xg([0.37_rk,0.61_rk])
        Xg_large = large_scale%cmp_Xg([0.37_rk,0.61_rk])
        call reference%derivative2([0.37_rk,0.61_rk], d2T_ref, dT_ref, T_ref)
        call small_scale%derivative2([0.37_rk,0.61_rk], d2T_small, dT_small, T_small)
        call large_scale%derivative2([0.37_rk,0.61_rk], d2T_large, dT_large, T_large)
        call reference%err%print()
        call small_scale%err%print()
        call large_scale%err%print()

        call ut%test(ti)%check(&
            name     = "surface projective-scale invariance",&
            res      = reference%err%ok .and. small_scale%err%ok .and. &
                large_scale%err%ok .and. all(ieee_is_finite(Xg_small)) .and. &
                all(ieee_is_finite(Xg_large)) .and. &
                maxval(abs(Xg_small-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_large-Xg_ref)) <= tol .and. &
                maxval(abs(T_small-T_ref)) <= tol .and. &
                maxval(abs(T_large-T_ref)) <= tol .and. &
                maxval(abs(dT_small-dT_ref)) <= tol .and. &
                maxval(abs(dT_large-dT_ref)) <= tol .and. &
                maxval(abs(d2T_small-d2T_ref)) <= tol .and. &
                maxval(abs(d2T_large-d2T_ref)) <= tol,&
            expected = .true.,&
            msg      = "Surface values changed under a common weight scale.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0227


    subroutine forcad_nurbs_surface_0228(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 8192.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.2_rk,-0.1_rk,0.3_rk], [4,3])
        real(rk), parameter :: Wc(4) = [1.0_rk,2.0_rk,3.0_rk,4.0_rk]
        integer, parameter :: ngauss(2) = [8,8]
        type(nurbs_surface) :: reference, small_scale, large_scale
        real(rk) :: area_ref, area_small, area_large

        call reference%set(knot, knot, Xc, Wc, degree=[1,1])
        call small_scale%set(knot, knot, Xc, 1.0e-200_rk*Wc, degree=[1,1])
        call large_scale%set(knot, knot, Xc, 1.0e200_rk*Wc, degree=[1,1])
        call reference%cmp_area(area_ref, ngauss=ngauss)
        call small_scale%cmp_area(area_small, ngauss=ngauss)
        call large_scale%cmp_area(area_large, ngauss=ngauss)
        call reference%err%print()
        call small_scale%err%print()
        call large_scale%err%print()

        call ut%test(ti)%check(&
            name     = "surface area weight-scale invariance",&
            res      = reference%err%ok .and. small_scale%err%ok .and. &
                large_scale%err%ok .and. ieee_is_finite(area_ref) .and. &
                ieee_is_finite(area_small) .and. ieee_is_finite(area_large) .and. &
                area_ref > 0.0_rk .and. abs(area_small-area_ref) <= tol .and. &
                abs(area_large-area_ref) <= tol,&
            expected = .true.,&
            msg      = "Surface area changed under a common weight scale.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0228


    subroutine forcad_nurbs_surface_0229(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 3.0e-11_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xt(5,2) = reshape([&
            0.0_rk,0.21_rk,0.5_rk,0.78_rk,1.0_rk,&
            0.0_rk,0.67_rk,0.34_rk,0.91_rk,1.0_rk], [5,2])
        real(rk), parameter :: Xc(4,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.2_rk,-0.1_rk,0.3_rk], [4,3])
        real(rk), parameter :: Wc(4) = &
            1.0e-200_rk*[1.0_rk,2.0_rk,3.0_rk,4.0_rk]
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xg_ref(:,:), Xg_insert(:,:), Xg_remove(:,:), Xg_elevate(:,:)
        real(rk), allocatable :: Wc_after(:)

        call surface%set(knot, knot, Xc, Wc, degree=[1,1])
        call surface%create(Xt=Xt)
        Xg_ref = surface%get_Xg()
        call surface%insert_knots(1, [0.5_rk], [1])
        call surface%create(Xt=Xt)
        Xg_insert = surface%get_Xg()
        call surface%remove_knots(1, [0.5_rk], [1])
        call surface%create(Xt=Xt)
        Xg_remove = surface%get_Xg()
        call surface%elevate_degree(2, 1)
        call surface%create(Xt=Xt)
        Xg_elevate = surface%get_Xg()
        Wc_after = surface%get_Wc()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface refinement preserves tiny weights",&
            res      = surface%err%ok .and. all(ieee_is_finite(Xg_elevate)) .and. &
                all(ieee_is_finite(Wc_after)) .and. all(Wc_after > 0.0_rk) .and. &
                maxval(Wc_after) < 1.0e-190_rk .and. &
                maxval(abs(Xg_insert-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_remove-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_elevate-Xg_ref)) <= tol,&
            expected = .true.,&
            msg      = "Surface refinement changed geometry or weight gauge.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0229


    subroutine forcad_nurbs_surface_0230(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: empty_Xc(:,:), nonfinite_Xc(:,:)
        type(nurbs_surface) :: empty_surface, nonfinite_surface
        logical :: rejected

        allocate(empty_Xc(4,0), nonfinite_Xc(4,2), source=0.0_rk)
        nonfinite_Xc(4,2) = ieee_value(0.0_rk,ieee_quiet_nan)
        call empty_surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = empty_Xc,&
            degree = [1,1])
        call nonfinite_surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = nonfinite_Xc,&
            degree = [1,1])
        rejected = .not. empty_surface%err%ok .and. .not. nonfinite_surface%err%ok
        call empty_surface%err%reset()
        call nonfinite_surface%err%reset()
        call empty_surface%set(Xth_dir1=[0.0_rk,1.0_rk],Xth_dir2=[0.0_rk,1.0_rk], &
            degree=[1,1],continuity1=[-1,-1],continuity2=[-1,-1],Xc=empty_Xc)
        call nonfinite_surface%set(Xth_dir1=[0.0_rk,1.0_rk],Xth_dir2=[0.0_rk,1.0_rk], &
            degree=[1,1],continuity1=[-1,-1],continuity2=[-1,-1],Xc=nonfinite_Xc)
        rejected = rejected .and. .not. empty_surface%err%ok .and. .not. nonfinite_surface%err%ok
        call empty_surface%err%print()
        call nonfinite_surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface control validation",&
            res      = rejected,&
            expected = .true.,&
            msg      = "A zero-dimensional or nonfinite surface control array was accepted.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0230


    subroutine forcad_nurbs_surface_0231(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_scale = 1.0e-8_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = geometry_scale*reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        type(nurbs_surface) :: surface
        real(rk) :: nearest_Xt(2), nearest_Xg(2)

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = [1,1])
        call surface%nearest_point2(&
            point_Xg   = geometry_scale*[0.51_rk,0.37_rk],&
            tol        = 1.0e-28_rk,&
            maxit      = 8,&
            nearest_Xt = nearest_Xt,&
            nearest_Xg = nearest_Xg)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "scaled surface nearest point",&
            res      = surface%err%ok .and. &
                maxval(abs(nearest_Xt-[0.51_rk,0.37_rk])) <= 1.0e-12_rk .and. &
                maxval(abs(nearest_Xg-geometry_scale*[0.51_rk,0.37_rk])) <= 1.0e-20_rk,&
            expected = .true.,&
            msg      = "A regular scaled surface Hessian was rejected.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0231


    subroutine forcad_nurbs_surface_0232(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,1) = reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,1])
        real(rk), parameter :: Wc(4) = [1.0_rk,2.0_rk,1.0_rk,2.0_rk]
        real(rk), parameter :: Xt(4,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), parameter :: Xdata(4,1) = reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,1])
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xc_after(:,:)
        logical :: rejected

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            Wc     = Wc,&
            degree = [1,1])
        call surface%lsq_fit_bspline(Xt, Xdata, [2,2])
        rejected = .not. surface%err%ok
        call surface%err%print()
        call surface%err%reset()
        Xc_after = surface%get_Xc()

        call ut%test(ti)%check(&
            name     = "surface rational polynomial-fit rejection",&
            res      = rejected .and. maxval(abs(Xc_after-Xc)) <= tiny(1.0_rk),&
            expected = .true.,&
            msg      = "Polynomial fitting changed a rational surface model.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0232


    subroutine forcad_nurbs_surface_0233(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: domain = 1.0e-14_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,domain,domain]
        real(rk), parameter :: Xc(4,1) = reshape([0.0_rk,0.0_rk,0.0_rk,0.0_rk], [4,1])
        real(rk), parameter :: Xt(4,2) = reshape([&
            0.0_rk,domain,0.1_rk*domain,domain,&
            0.0_rk,0.0_rk,domain,domain], [4,2])
        real(rk), parameter :: Xdata(4,1) = reshape([1.0_rk,3.0_rk,4.6_rk,10.0_rk], [4,1])
        real(rk), parameter :: expected(4,1) = reshape([1.0_rk,3.0_rk,4.0_rk,10.0_rk], [4,1])
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xc_after(:,:)

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = [1,1])
        call surface%lsq_fit_bspline(Xt, Xdata, [2,2])
        Xc_after = surface%get_Xc()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "small-domain surface grid classification",&
            res      = surface%err%ok .and. maxval(abs(Xc_after-expected)) <= 1.0e-11_rk,&
            expected = .true.,&
            msg      = "A non-Cartesian small-domain surface sample was treated as a grid.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0233


    subroutine forcad_nurbs_surface_0234(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,1) = reshape([0.0_rk,0.0_rk,0.0_rk,0.0_rk], [4,1])
        real(rk), parameter :: Xt(4,2) = reshape([&
            0.0_rk,1.0e-8_rk,0.0_rk,1.0e-8_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), parameter :: Xdata(4,1) = reshape([&
            3.0_rk,3.0_rk+2.0e-8_rk,7.0_rk,7.0_rk+2.0e-8_rk], [4,1])
        real(rk), parameter :: expected(4,1) = reshape([3.0_rk,5.0_rk,7.0_rk,9.0_rk], [4,1])
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xc_after(:,:)

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = [1,1])
        call surface%lsq_fit_bspline(Xt, Xdata, [2,2])
        Xc_after = surface%get_Xc()
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "surface directional QR fallback",&
            res      = surface%err%ok .and. maxval(abs(Xc_after-expected)) <= 2.0e-6_rk,&
            expected = .true.,&
            msg      = "Directional QR did not recover the full-rank surface fit.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0234


    subroutine forcad_nurbs_surface_0235(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: quadrature(2) = [3,2]
        integer, parameter :: quadrature_small(2) = [2,1]
        real(rk), parameter :: tol = 5.0e-10_rk
        real(rk), parameter :: knot1(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.4_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(6) = [&
            0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        type(nurbs_surface) :: surface
        integer, allocatable :: elem(:,:)
        real(rk) :: Xc(12,3), Wc(12)
        real(rk), allocatable :: T(:,:), dT(:,:,:), dA(:), Xg(:,:), d2T(:,:,:,:)
        real(rk), allocatable :: T_point(:), dT_point(:,:), d2T_point(:,:,:)
        real(rk) :: dA_point, max_error
        integer :: i, j, point, ig
        logical :: correct

        do j = 1, 3
            do i = 1, 4
                point = i + 4*(j-1)
                Xc(point,:) = [&
                    0.7_rk*real(i-1,rk),&
                    0.8_rk*real(j-1,rk),&
                    0.08_rk*real((i-1)*(j-1),rk)+0.03_rk*real((i-1)**2,rk)]
                Wc(point) = 0.7_rk + 0.12_rk*real(i,rk) + 0.05_rk*real(j,rk)
            end do
        end do

        call surface%set(&
            knot1  = knot1,&
            knot2  = knot2,&
            Xc     = Xc,&
            Wc     = Wc,&
            degree = [2,2])
        elem = surface%cmp_elem()
        call surface%ansatz_element(&
            ie          = 2,&
            Tgc         = T,&
            dTgc_dXg    = dT,&
            dA          = dA,&
            ngauss      = quadrature,&
            Xg          = Xg,&
            d2Tgc_dXg2  = d2T)

        max_error = 0.0_rk
        do ig = 1, product(quadrature)
            call surface%ansatz(&
                ie          = 2,&
                ig          = ig,&
                Tgc         = T_point,&
                dTgc_dXg    = dT_point,&
                dA          = dA_point,&
                ngauss      = quadrature,&
                d2Tgc_dXg2  = d2T_point)
            max_error = max(max_error,maxval(abs(T(:,ig)-T_point)))
            max_error = max(max_error,maxval(abs(dT(:,:,ig)-dT_point)))
            max_error = max(max_error,maxval(abs(d2T(:,:,:,ig)-d2T_point)))
            max_error = max(max_error,abs(dA(ig)-dA_point))
            max_error = max(&
                max_error,&
                maxval(abs(Xg(:,ig)-matmul(T_point,Xc(elem(2,:),:)))))
        end do
        correct = surface%err%ok .and. max_error <= tol .and. &
            maxval(abs(sum(T,dim=1)-1.0_rk)) <= tol .and. &
            maxval(abs(sum(dT,dim=1))) <= tol .and. &
            maxval(abs(sum(d2T,dim=1))) <= tol

        call surface%ansatz_element(&
            ie       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT,&
            dA       = dA,&
            ngauss   = quadrature_small)
        correct = correct .and. size(T,1) == 9 .and. size(T,2) == 2 .and. &
            size(dT,1) == 9 .and. size(dT,2) == 3 .and. size(dT,3) == 2 .and. &
            size(dA) == 2 .and. maxval(abs(sum(T,dim=1)-1.0_rk)) <= tol
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz_element surface batch parity",&
            res      = correct,&
            expected = .true.,&
            msg      = "Surface element batching differs from point evaluation.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0235


    subroutine forcad_nurbs_surface_0236(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            1.0_rk,0.0_rk,1.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        type(nurbs_surface) :: surface
        real(rk), allocatable :: T(:,:), dT(:,:,:), dA(:), Xg(:,:), d2T(:,:,:,:)

        call surface%set(&
            knot1  = knot,&
            knot2  = knot,&
            Xc     = Xc,&
            degree = [1,1])
        call surface%ansatz_element(&
            ie          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT,&
            dA          = dA,&
            Xg          = Xg,&
            d2Tgc_dXg2  = d2T,&
            strict      = .true.)
        call surface%err%print()

        call ut%test(ti)%check(&
            name     = "ansatz_element surface strict orientation",&
            res      = maxval(abs(T)) <= tiny(1.0_rk) .and. &
                maxval(abs(dT)) <= tiny(1.0_rk) .and. maxval(abs(dA)) <= tiny(1.0_rk) .and. &
                maxval(abs(Xg)) <= tiny(1.0_rk) .and. maxval(abs(d2T)) <= tiny(1.0_rk),&
            expected = .true.,&
            msg      = "Strict surface batching accepted a reversed mapping.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0236


    subroutine forcad_nurbs_surface_0237(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: linear(3,3) = reshape([&
            1.1_rk,-0.2_rk,0.1_rk,0.3_rk,0.9_rk,-0.15_rk,-0.1_rk,0.25_rk,1.2_rk], [3,3])
        real(rk), parameter :: translation(3) = [0.8_rk,-0.6_rk,1.3_rk]
        real(rk), parameter :: center(3) = [0.2_rk,-0.4_rk,0.7_rk]
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xc_before(:,:), Xc_expected(:,:)
        real(rk), allocatable :: Xg_before(:,:), Xg_expected(:,:)
        real(rk), allocatable :: Wc_before(:), knot1_before(:), knot2_before(:)
        real(rk) :: point_before(3), point_after(3), point_expected(3)
        integer :: i
        logical :: correct

        call surface%set_ring(&
            center  = [0.0_rk,0.0_rk,0.0_rk],&
            radius1 = 0.7_rk,&
            radius2 = 1.8_rk)
        call surface%create(&
            res1 = 13,&
            res2 = 5)
        Xc_before = surface%get_Xc()
        Xg_before = surface%get_Xg()
        Wc_before = surface%get_Wc()
        knot1_before = surface%get_knot(1)
        knot2_before = surface%get_knot(2)
        point_before = surface%cmp_Xg([0.37_rk,0.61_rk])
        Xc_expected = Xc_before
        Xg_expected = Xg_before
        do i = 1, size(Xc_expected,1)
            Xc_expected(i,:) = center + matmul(linear,Xc_before(i,:)-center) + translation
        end do
        do i = 1, size(Xg_expected,1)
            Xg_expected(i,:) = center + matmul(linear,Xg_before(i,:)-center) + translation
        end do
        point_expected = center + matmul(linear,point_before-center) + translation

        call surface%transform(&
            linear      = linear,&
            translation = translation,&
            center      = center)
        point_after = surface%cmp_Xg([0.37_rk,0.61_rk])
        call surface%err%print()

        correct = surface%err%ok .and. &
            maxval(abs(surface%get_Xc()-Xc_expected)) <= tol .and. &
            maxval(abs(surface%get_Xg()-Xg_expected)) <= tol .and. &
            maxval(abs(point_after-point_expected)) <= tol .and. &
            maxval(abs(surface%get_Wc()-Wc_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(surface%get_knot(1)-knot1_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(surface%get_knot(2)-knot2_before)) <= tiny(1.0_rk)

        call ut%test(ti)%check(&
            name     = "affine surface covariance and cache",&
            res      = correct,&
            expected = .true.,&
            msg      = "Surface affine transformation is inconsistent.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0237


    subroutine forcad_nurbs_surface_0238(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: bad_linear(2,2) = reshape([&
            1.0_rk,0.0_rk,0.0_rk,1.0_rk], [2,2])
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xc_before(:,:), Xg_before(:,:)

        call surface%set_ring(&
            center  = [0.0_rk,0.0_rk,0.0_rk],&
            radius1 = 0.8_rk,&
            radius2 = 1.6_rk)
        call surface%create(&
            res1 = 9,&
            res2 = 4)
        Xc_before = surface%get_Xc()
        Xg_before = surface%get_Xg()

        call surface%transform(linear = bad_linear)
        call surface%err%print()
        call surface%err%reset()

        call ut%test(ti)%check(&
            name     = "invalid surface affine shape is atomic",&
            res      = maxval(abs(surface%get_Xc()-Xc_before)) <= tiny(1.0_rk) .and. &
                maxval(abs(surface%get_Xg()-Xg_before)) <= tiny(1.0_rk),&
            expected = .true.,&
            msg      = "Rejected surface transformation changed geometry.",&
            group    = "forcad_nurbs_surface")
        ti = ti + 1

    end subroutine forcad_nurbs_surface_0238


    subroutine forcad_nurbs_surface_0239(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: controls(4,2) = reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), allocatable :: points(:,:), p1(:), p2(:), values(:,:), derivatives(:,:,:), hessians(:,:,:)
        real(rk), allocatable :: mixed(:,:), cached_basis(:,:)
        real(rk) :: nearest(2), parameter(2)
        logical :: correct

        call surface%set(knot1=knot, knot2=knot, Xc=controls)
        call surface%create(Xt1=[0.0_rk,0.5_rk,1.0_rk], Xt2=[0.0_rk,1.0_rk])
        points = surface%get_Xg()
        p1 = surface%get_Xt(1)
        p2 = surface%get_Xt(2)
        call surface%basis(Xt1=[0.1_rk,0.3_rk], Xt2=[0.2_rk,0.6_rk,0.9_rk], Tgc=values)
        call surface%derivative(res1=4, res2=5, dTgc=derivatives)
        call surface%derivative2(Xt1=[0.2_rk], Xt2=[0.4_rk,0.8_rk], d2Tgc=hessians)
        call surface%derivative_order(order=[1,1], res1=2, res2=4, Dgc=mixed)
        call surface%basis(Tgc=cached_basis)
        call surface%nearest_point(point_Xg=[1.0_rk,1.0_rk], nearest_Xg=nearest, nearest_Xt=parameter)
        correct = surface%err%ok .and. all(surface%get_ng() == [3,2]) .and. &
            all(shape(cached_basis) == [6,4]) .and. all(shape(values) == [6,4]) .and. &
            all(shape(derivatives) == [20,4,2]) .and. all(shape(hessians) == [2,8,2]) .and. &
            all(shape(mixed) == [8,4]) .and. maxval(abs(surface%get_Xt(1)-p1)) < 1.0e-14_rk .and. &
            maxval(abs(surface%get_Xt(2)-p2)) < 1.0e-14_rk .and. &
            maxval(abs(surface%get_Xg()-points)) < 1.0e-14_rk .and. &
            maxval(abs(nearest-parameter)) < 1.0e-14_rk
        call ut%test(ti)%check(name="surface grid queries preserve sampled state", res=correct, expected=.true., &
            msg="Basis query changed cached sample coordinates, parameters, or counts.", group="forcad_nurbs_surface")
        ti = ti + 1
    end subroutine forcad_nurbs_surface_0239


    subroutine forcad_nurbs_surface_0240(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        integer, allocatable :: elements(:,:), cached(:,:)
        logical :: correct

        cached = surface%get_elem()
        correct = all(shape(cached) == [0,0])
        call surface%set(degree=[1,1], nc=[2,2], Xc=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2]))
        elements = surface%cmp_elem()
        cached = surface%get_elem()
        correct = correct .and. all(shape(cached) == [0,0]) .and. all(shape(elements) == [1,4])
        call surface%set_elem(elements)
        cached = surface%get_elem()
        correct = correct .and. all(cached == elements)
        call ut%test(ti)%check(name="surface uncached connectivity is defined", res=correct, expected=.true., &
            msg="Connectivity cache getter must return an allocated empty matrix until explicitly populated.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
    end subroutine forcad_nurbs_surface_0240


    subroutine forcad_nurbs_surface_0241(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk], delta = 1.0e-9_rk
        real(rk) :: controls(4,2), measure_point, expected_hessian(4,2,2)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), hessian(:,:,:,:)
        real(rk), allocatable :: basis_point(:), gradient_point(:,:), hessian_point(:,:,:)
        logical :: correct

        controls(:,1) = [0.0_rk,1.0_rk,1.0_rk,2.0_rk]
        controls(:,2) = [0.0_rk,0.0_rk,delta,delta]
        call surface%set(knot1=knot, knot2=knot, Xc=controls)
        expected_hessian(:,1,1) = 0.0_rk
        expected_hessian(:,1,2) = [1.0_rk,-1.0_rk,-1.0_rk,1.0_rk]/delta
        expected_hessian(:,2,1) = expected_hessian(:,1,2)
        expected_hessian(:,2,2) = [-2.0_rk,2.0_rk,2.0_rk,-2.0_rk]/delta**2
        call surface%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=gradient, dA=measure, ngauss=[1,1], &
            d2Tgc_dXg2=hessian)
        correct = surface%err%ok .and. all(ieee_is_finite(hessian)) .and. all(measure > 0.0_rk)
        correct = correct .and. maxval(abs(hessian(:,:,:,1)-expected_hessian)/ &
            max(1.0_rk,abs(expected_hessian))) < 1.0e-12_rk
        call ut%test(ti)%check(name="thin planar surface batched Hessian", res=correct, expected=.true., &
            msg="Planar Hessians must use the inverse Jacobian without squaring its conditioning.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
        call surface%ansatz(ie=1, ig=1, Tgc=basis_point, dTgc_dXg=gradient_point, dA=measure_point, &
            ngauss=[1,1], d2Tgc_dXg2=hessian_point)
        correct = surface%err%ok .and. all(ieee_is_finite(hessian_point)) .and. measure_point > 0.0_rk
        correct = correct .and. maxval(abs(hessian_point-expected_hessian)/ &
            max(1.0_rk,abs(expected_hessian))) < 1.0e-12_rk
        call ut%test(ti)%check(name="thin planar surface point Hessian", res=correct, expected=.true., &
            msg="Pointwise and batched physical Hessians must agree with the exact affine result.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
    end subroutine forcad_nurbs_surface_0241


    subroutine forcad_nurbs_surface_0242(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(4,3), measure_point
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), hessian(:,:,:,:)
        real(rk), allocatable :: basis_point(:), gradient_point(:,:), hessian_point(:,:,:)
        logical :: correct

        controls(:,1) = [0.0_rk,1.0_rk,1.0_rk,2.0_rk]
        controls(:,2) = [0.0_rk,0.0_rk,1.0e-16_rk,1.0e-16_rk]
        controls(:,3) = 0.0_rk
        call surface%set(knot1=knot, knot2=knot, Xc=controls)
        call surface%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=gradient, dA=measure, ngauss=[1,1], &
            d2Tgc_dXg2=hessian)
        correct = .not. surface%err%ok .and. all(ieee_is_finite(hessian)) .and. &
            all(abs(hessian) < tiny(1.0_rk)) .and. all(abs(measure) < tiny(1.0_rk))
        call ut%test(ti)%check(name="ill conditioned embedded surface batch is diagnosed", &
            res=correct, expected=.true., msg="Rejected embedded metric must return finite zero physical data.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
        call surface%err%reset()
        call surface%ansatz(ie=1, ig=1, Tgc=basis_point, dTgc_dXg=gradient_point, dA=measure_point, &
            ngauss=[1,1], d2Tgc_dXg2=hessian_point)
        correct = .not. surface%err%ok .and. all(ieee_is_finite(hessian_point)) .and. &
            all(abs(hessian_point) < tiny(1.0_rk)) .and. abs(measure_point) < tiny(1.0_rk)
        call ut%test(ti)%check(name="ill conditioned embedded surface point is diagnosed", &
            res=correct, expected=.true., msg="Pointwise rejected embedded metric must not report successful NaNs.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
    end subroutine forcad_nurbs_surface_0242


    subroutine forcad_nurbs_surface_0243(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: controls(4,2) = reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), allocatable :: point(:)
        logical :: correct

        call surface%set(knot1=knot, knot2=knot, Xc=controls)
        point = surface%cmp_Xg([0.5_rk])
        correct = size(point) == 0
        point = surface%cmp_Xg([0.5_rk,0.5_rk,ieee_value(0.0_rk,ieee_quiet_nan)])
        correct = correct .and. size(point) == 2
        correct = correct .and. maxval(abs(point-0.5_rk)) < 1.0e-14_rk
        point = surface%cmp_Xg([0.5_rk,ieee_value(0.0_rk,ieee_quiet_nan)])
        correct = correct .and. size(point) == 0
        point = surface%cmp_Xg([0.5_rk,0.5_rk])
        correct = correct .and. surface%err%ok .and. size(point) == 2
        correct = correct .and. maxval(abs(point-0.5_rk)) < 1.0e-14_rk
        call ut%test(ti)%check(name="surface point query validates parameters", res=correct, expected=.true., &
            msg="Invalid parameter shape and nonfinite entries must return an allocated empty point.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
    end subroutine forcad_nurbs_surface_0243


    subroutine forcad_nurbs_surface_0244(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(4,2), measure_point, expected_hessian(2,2)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), hessian(:,:,:,:)
        real(rk), allocatable :: basis_point(:), gradient_point(:,:), hessian_point(:,:,:)
        logical :: correct

        controls(:,1) = [0.0_rk,1.0_rk,0.0_rk,1.0_rk]
        controls(:,2) = [0.0_rk,0.0_rk,1.0_rk,2.0_rk]
        call surface%set(knot1=knot, knot2=knot, Xc=controls)
        ! x=u, y=(1+u)*v gives R4=x*y/(1+x), with nonzero geometric correction.
        expected_hessian = reshape([-4.0_rk/9.0_rk,4.0_rk/9.0_rk,4.0_rk/9.0_rk,0.0_rk], [2,2])
        call surface%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=gradient, dA=measure, ngauss=[1,1], &
            d2Tgc_dXg2=hessian)
        call surface%ansatz(ie=1, ig=1, Tgc=basis_point, dTgc_dXg=gradient_point, dA=measure_point, &
            ngauss=[1,1], d2Tgc_dXg2=hessian_point)
        correct = surface%err%ok .and. maxval(abs(hessian(4,:,:,1)-expected_hessian)) < 1.0e-12_rk .and. &
            maxval(abs(hessian_point(4,:,:)-expected_hessian)) < 1.0e-12_rk
        call ut%test(ti)%check(name="nonaffine planar Hessian includes geometry correction", &
            res=correct, expected=.true., msg="Physical Hessians must differentiate the inverse nonaffine geometry.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
    end subroutine forcad_nurbs_surface_0244


    subroutine forcad_nurbs_surface_0245(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), allocatable :: values(:,:), derivatives(:,:,:)
        logical :: correct

        call surface%set(degree=[1,1], nc=[2,2], Xc=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2]))
        call surface%basis(Tgc=values)
        correct = .not. surface%err%ok .and. all(shape(values) == [0,0])
        call surface%err%reset()
        call surface%derivative(res1=0, res2=2, dTgc=derivatives)
        correct = correct .and. .not. surface%err%ok .and. all(shape(derivatives) == [0,0,0])
        call ut%test(ti)%check(name="surface grid queries diagnose missing and invalid parameters", &
            res=correct, expected=.true., msg="Unavailable sample parameters and nonpositive counts must not abort.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
    end subroutine forcad_nurbs_surface_0245


    subroutine forcad_nurbs_surface_0253(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), parameter :: delta = 1.0e-9_rk
        real(rk) :: controls(4,3), measure_point, expected_hessian(4,3,3)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), hessian(:,:,:,:)
        real(rk), allocatable :: basis_point(:), gradient_point(:,:), hessian_point(:,:,:)
        logical :: correct

        controls(:,1) = [0.0_rk,1.0_rk,1.0_rk,2.0_rk]
        controls(:,2) = [0.0_rk,0.0_rk,delta,delta]
        controls(:,3) = 0.0_rk
        call surface%set(degree=[1,1], nc=[2,2], Xc=controls)
        expected_hessian = 0.0_rk
        expected_hessian(:,1,2) = [1.0_rk,-1.0_rk,-1.0_rk,1.0_rk]/delta
        expected_hessian(:,2,1) = expected_hessian(:,1,2)
        expected_hessian(:,2,2) = [-2.0_rk,2.0_rk,2.0_rk,-2.0_rk]/delta**2
        call surface%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=gradient, dA=measure, ngauss=[1,1], &
            d2Tgc_dXg2=hessian)
        call surface%ansatz(ie=1, ig=1, Tgc=basis_point, dTgc_dXg=gradient_point, dA=measure_point, &
            ngauss=[1,1], d2Tgc_dXg2=hessian_point)
        correct = surface%err%ok .and. all(ieee_is_finite(hessian)) .and. &
            all(ieee_is_finite(hessian_point)) .and. &
            maxval(abs(hessian(:,:,:,1)-expected_hessian)/max(1.0_rk,abs(expected_hessian))) < 1.0e-12_rk .and. &
            maxval(abs(hessian_point-expected_hessian)/max(1.0_rk,abs(expected_hessian))) < 1.0e-12_rk
        call ut%test(ti)%check(name="thin embedded surface uses stable tangent frame", &
            res=correct, expected=.true., msg="Embedded derivatives must avoid squaring the conditioning of the tangent frame.", &
            group="forcad_nurbs_surface")
        ti = ti + 1
    end subroutine forcad_nurbs_surface_0253


    subroutine forcad_nurbs_surface_0254(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, unset
        type(debug) :: err
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), points(:,:), reference(:,:)
        real(rk), allocatable :: point_basis(:), point_gradient(:,:), invalid(:,:)
        real(rk), allocatable :: jacobian(:,:,:), point_jacobian(:,:), point(:)
        real(rk) :: point_measure
        logical :: correct

        call surface%set(degree=[1,1], nc=[2,2], &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]), &
            Wc=[1.0_rk,2.0_rk,0.7_rk,1.3_rk])
        call surface%ansatz_element(1,basis,gradient,measure,ngauss=[3,2],Xg=points)
        reference = basis
        call surface%basis(res1=0,res2=2,Tgc=invalid)
        call surface%ansatz_element(1,basis,gradient,measure,ngauss=[3,2],Xg=points,err=err,dXg_dXt=jacobian)
        correct = err%ok .and. .not. surface%err%ok
        if (correct) correct = maxval(abs(basis-reference)) < 1.0e-13_rk
        call surface%ansatz(1,1,point_basis,point_gradient,point_measure,ngauss=[3,2],err=err,Xg=point,dXg_dXt=point_jacobian)
        correct = correct .and. err%ok .and. .not. surface%err%ok
        if (correct) correct = maxval(abs(point_basis-basis(:,1))) < 1.0e-13_rk .and. &
            maxval(abs(point_gradient-gradient(:,:,1))) < 1.0e-13_rk .and. &
            abs(point_measure-measure(1)) < 1.0e-13_rk .and. &
            maxval(abs(point-points(:,1))) < 1.0e-13_rk .and. &
            maxval(abs(point_jacobian-jacobian(:,:,1))) < 1.0e-13_rk
        call ut%test(ti)%check(name="surface analysis uses caller diagnostics independently", &
            res=correct,expected=.true.,msg="Private analysis diagnostics must preserve rational data and the object error.", &
            group="forcad_nurbs_surface")
        ti=ti+1

        call surface%ansatz_element(0,basis,gradient,measure,err=err,dXg_dXt=jacobian)
        correct = .not. err%ok .and. .not. surface%err%ok .and. size(measure) == 0 .and. size(jacobian) == 0
        call unset%ansatz_element(1,basis,gradient,measure,err=err)
        correct = correct .and. .not. err%ok .and. unset%err%ok .and. size(measure) == 0
        call unset%ansatz(1,1,point_basis,point_gradient,point_measure,err=err,Xg=point,dXg_dXt=point_jacobian)
        correct = correct .and. .not. err%ok .and. unset%err%ok .and. size(point_basis) == 0 &
            .and. size(point) == 0 .and. size(point_jacobian) == 0
        call ut%test(ti)%check(name="invalid surface analysis leaves object diagnostics untouched", &
            res=correct,expected=.true.,msg="Missing geometry and invalid element indices must be recoverable per call.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0254


    subroutine forcad_nurbs_surface_0255(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(debug) :: err, area_err
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:)
        real(rk) :: reference, total, local_area
        integer :: iteration, successes
        logical :: correct

        call surface%set(degree=[1,1],nc=[2,2], &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]))
        call surface%ansatz_element(1,basis,gradient,measure,err=err)
        reference=sum(measure)
        total=0.0_rk
        successes=0
        !$omp parallel do private(iteration,basis,gradient,measure,err,area_err,local_area) reduction(+:total,successes)
        do iteration=1,8
            call surface%ansatz_element(1,basis,gradient,measure,err=err)
            call surface%cmp_area(local_area,err=area_err)
            if (err%ok .and. area_err%ok .and. abs(local_area-reference)<1.0e-13_rk) then
                successes=successes+1
                total=total+sum(measure)
            end if
        end do
        !$omp end parallel do
        correct=successes==8 .and. surface%err%ok .and. abs(total-8.0_rk*reference)<1.0e-13_rk
        call ut%test(ti)%check(name="shared surface analysis with thread-private buffers", &
            res=correct,expected=.true.,msg="Concurrent element calls must use independent diagnostics and buffers.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0255


    subroutine forcad_nurbs_surface_0256(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(debug) :: err
        real(rk), parameter :: knot2(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: first,last,knot1(6),controls(8,2),point_measure
        real(rk), allocatable :: basis(:,:),gradient(:,:,:),measure(:),point_basis(:),point_gradient(:,:)
        logical :: correct

        first=nearest(1.0_rk,1.0_rk)
        last=nearest(first,1.0_rk)
        knot1=[0.0_rk,0.0_rk,first,last,2.0_rk,2.0_rk]
        controls(:,1)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk]
        controls(:,2)=[0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk]
        call surface%set(knot1=knot1,knot2=knot2,degree=[1,1],Xc=controls)
        call surface%ansatz_element(2,basis,gradient,measure,ngauss=[1,1],err=err)
        correct=.not. err%ok .and. surface%err%ok .and. all(abs(measure)<tiny(1.0_rk))
        call surface%ansatz(2,1,point_basis,point_gradient,point_measure,ngauss=[1,1],err=err)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. size(point_basis)==0
        call surface%cmp_area(point_measure,ngauss=[1,1],err=err)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. abs(point_measure-2.0_rk)<1.0e-13_rk
        call ut%test(ti)%check(name="surface rejects quadrature rounded onto a neighboring knot", &
            res=correct,expected=.true.,msg="Unrepresentable interior Gauss points must not silently change element support.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0256


    subroutine forcad_nurbs_surface_0257(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk) :: controls(4,3), delta_controls(4,3), weights(4), delta_logweights(4)
        real(rk), parameter :: step=1.0e-6_rk, xi(2)=[0.37_rk,0.61_rk]
        real(rk), allocatable :: basis(:), point(:), plus(:), minus(:), tangent(:)
        logical :: correct

        controls=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk, &
            0.1_rk,0.2_rk,0.3_rk,-0.2_rk],[4,3])
        delta_controls=reshape([0.1_rk,0.2_rk,-0.1_rk,0.3_rk,0.2_rk,-0.1_rk,0.4_rk,-0.2_rk, &
            0.3_rk,0.1_rk,-0.2_rk,0.1_rk],[4,3])
        weights=[1.0_rk,2.0_rk,0.7_rk,1.3_rk]
        delta_logweights=[0.2_rk,-0.1_rk,0.3_rk,-0.2_rk]
        call surface%set(degree=[1,1],nc=[2,2],Xc=controls,Wc=weights)
        call surface%basis(Xt=xi,Tgc=basis)
        point=surface%cmp_Xg(xi)
        tangent=matmul(basis,delta_controls)+matmul(basis*delta_logweights,controls) &
            -point*sum(basis*delta_logweights)
        call surface%modify_Xc(Xc=controls+step*delta_controls)
        call surface%modify_Wc(Wc=weights*exp(step*delta_logweights))
        plus=surface%cmp_Xg(xi)
        call surface%modify_Xc(Xc=controls-step*delta_controls)
        call surface%modify_Wc(Wc=weights*exp(-step*delta_logweights))
        minus=surface%cmp_Xg(xi)
        correct=surface%err%ok .and. maxval(abs((plus-minus)/(2.0_rk*step)-tangent))<1.0e-9_rk
        call ut%test(ti)%check(name="surface bulk design updates match the rational shape differential", &
            res=correct,expected=.true.,msg="Control and log-weight updates must preserve the exact rational variation.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0257


    subroutine forcad_nurbs_surface_0258(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, polynomial
        real(rk) :: controls(4,2), nearest_x(2), nearest_xi(2)
        real(rk), allocatable :: axis1(:), axis2(:), points(:,:), weights(:)
        integer, allocatable :: elements(:,:)
        integer :: nearest_id
        logical :: correct

        controls=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2])
        call surface%set(degree=[1,1],nc=[2,2],Xc=controls)
        call surface%create(3,2)
        axis1=surface%get_Xt(1)
        axis2=surface%get_Xt(2)
        elements=surface%cmp_elem()
        call surface%set_elem(elements)
        call surface%modify_Xc(X=0.25_rk,num=1,dir=1)
        points=surface%get_Xg()
        correct=surface%err%ok .and. size(points)==0 .and. all(surface%get_ng()==0)
        correct=correct .and. all(surface%get_Xt(1)==axis1) .and. all(surface%get_Xt(2)==axis2) &
            .and. all(surface%get_elem()==elements) .and. size(surface%get_elem_Xg_vis())==0 &
            .and. size(surface%cmp_elem_Xg_vis())==0
        call surface%nearest_point([0.0_rk,0.0_rk],nearest_x,nearest_xi,nearest_id)
        correct=correct .and. nearest_id==0 .and. all(nearest_x==0.0_rk) .and. all(nearest_xi==0.0_rk)
        call surface%create()
        points=surface%get_Xg()
        correct=correct .and. all(surface%get_ng()==[3,2]) .and. abs(points(1,1)-0.25_rk)<1.0e-14_rk
        call surface%modify_Xc(Xc=controls+0.1_rk)
        call surface%modify_Wc(Wc=[2.0_rk,2.0_rk,2.0_rk,2.0_rk])
        correct=correct .and. .not. surface%is_rational() .and. all(surface%get_ng()==0)
        call surface%create()
        points=surface%get_Xg()
        correct=correct .and. all(surface%get_ng()==[3,2]) .and. maxval(abs(points(1,:)-0.1_rk))<1.0e-14_rk
        call polynomial%set(degree=[1,1],nc=[2,2],Xc=controls)
        call polynomial%modify_Wc(W=1.5_rk,num=0)
        correct=correct .and. .not. polynomial%err%ok
        call polynomial%err%reset()
        correct=correct .and. size(polynomial%get_Wc())==0
        call polynomial%modify_Wc(W=1.5_rk,num=2)
        weights=polynomial%get_Wc()
        correct=correct .and. polynomial%err%ok .and. polynomial%is_rational() &
            .and. all(weights==[1.0_rk,1.5_rk,1.0_rk,1.0_rk])
        call ut%test(ti)%check(name="surface design edits retain reusable parameters and clear physical samples", &
            res=correct,expected=.true.,msg="Design updates must retain topology and support create() without stale samples.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0258


    subroutine forcad_nurbs_surface_0259(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk) :: controls(4,2), weights(4), invalid_controls(4,2), invalid_weights(4), nan
        real(rk), allocatable :: points(:,:), axis1(:), axis2(:)
        integer, allocatable :: connectivity(:,:)
        integer :: request
        logical :: correct

        controls=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2])
        weights=[1.0_rk,2.0_rk,0.7_rk,1.3_rk]
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        invalid_controls=controls
        invalid_controls(4,2)=nan
        invalid_weights=weights
        invalid_weights(3)=-1.0_rk
        call surface%set(degree=[1,1],nc=[2,2],Xc=controls,Wc=weights)
        call surface%create(3,2)
        points=surface%get_Xg()
        axis1=surface%get_Xt(1)
        axis2=surface%get_Xt(2)
        connectivity=surface%get_elem_Xg_vis()
        correct=.true.
        do request=1,6
            select case(request)
            case(1)
                call surface%modify_Xc(Xc=controls(1:3,:))
            case(2)
                call surface%modify_Xc(Xc=invalid_controls)
            case(3)
                call surface%modify_Wc(Wc=weights(1:3))
            case(4)
                call surface%modify_Wc(Wc=invalid_weights)
            case(5)
                call surface%modify_Xc(X=nan,num=2,dir=1)
            case(6)
                call surface%modify_Wc(W=nan,num=2)
            case default
                error stop "Invalid atomic-update test request."
            end select
            correct=correct .and. .not. surface%err%ok
            call surface%err%reset()
            correct=correct .and. all(surface%get_Xc()==controls) .and. all(surface%get_Wc()==weights) &
                .and. all(surface%get_Xg()==points) .and. all(surface%get_ng()==[3,2]) &
                .and. all(surface%get_Xt(1)==axis1) .and. all(surface%get_Xt(2)==axis2) &
                .and. all(surface%get_elem_Xg_vis()==connectivity)
        end do
        call ut%test(ti)%check(name="rejected surface design updates preserve the full cached state", &
            res=correct,expected=.true.,msg="Shape, finiteness, and positivity failures must be atomic.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0259


    subroutine forcad_nurbs_surface_0260(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), allocatable :: points(:,:), axis1(:), axis2(:)
        integer, allocatable :: connectivity(:,:)
        logical :: correct

        call surface%set(degree=[1,1],nc=[2,2], &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]))
        call surface%create(3,2)
        points=surface%get_Xg()
        axis1=surface%get_Xt(1)
        axis2=surface%get_Xt(2)
        connectivity=surface%get_elem_Xg_vis()
        call surface%create(res1=7,res2=0)
        correct=.not. surface%err%ok
        call surface%err%reset()
        correct=correct .and. all(surface%get_Xg()==points) .and. all(surface%get_ng()==[3,2]) &
            .and. all(surface%get_Xt(1)==axis1) .and. all(surface%get_Xt(2)==axis2) &
            .and. all(surface%get_elem_Xg_vis()==connectivity)
        call surface%create(Xt1=[0.1_rk,0.9_rk],Xt2=[ieee_value(0.0_rk,ieee_quiet_nan)])
        correct=correct .and. .not. surface%err%ok
        call surface%err%reset()
        call surface%create()
        correct=correct .and. surface%err%ok .and. all(surface%get_Xg()==points) &
            .and. all(surface%get_ng()==[3,2]) .and. all(surface%get_Xt(1)==axis1) &
            .and. all(surface%get_Xt(2)==axis2)
        call ut%test(ti)%check(name="surface sampling commits only after every direction is valid", &
            res=correct,expected=.true.,msg="A later-axis failure must preserve the previous sample and reusable grid.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0260


    subroutine forcad_nurbs_surface_0261(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk) :: paired(3,3), controls(4,2)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), hessian(:,:,:), mixed(:,:)
        real(rk), allocatable :: point_basis(:), point_gradient(:,:), point_hessian(:,:), point_mixed(:), points(:,:)
        integer :: point
        logical :: correct

        controls=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2])
        paired(:,1)=[0.2_rk,0.7_rk,0.4_rk]
        paired(:,2)=[0.8_rk,0.3_rk,0.6_rk]
        paired(:,3)=ieee_value(0.0_rk,ieee_quiet_nan)
        call surface%set(degree=[1,1],nc=[2,2],Xc=controls,Wc=[1.0_rk,2.0_rk,0.7_rk,1.3_rk])
        call surface%create(3,2)
        call surface%create(res1=0,res2=0,Xt1=[ieee_value(0.0_rk,ieee_quiet_nan)],Xt=paired)
        correct=surface%err%ok .and. all(surface%get_ng()==[3,1]) &
            .and. size(surface%get_Xt(1))==0 .and. size(surface%get_Xt(2))==0
        call surface%basis(Tgc=basis)
        call surface%derivative(dTgc=gradient)
        call surface%derivative2(d2Tgc=hessian)
        call surface%derivative_order(order=[1,1],Dgc=mixed)
        correct=correct .and. surface%err%ok .and. size(basis,1)==3
        do point=1,3
            call surface%basis(Xt=paired(point,1:2),Tgc=point_basis)
            call surface%derivative(Xt=paired(point,1:2),dTgc=point_gradient)
            call surface%derivative2(Xt=paired(point,1:2),d2Tgc=point_hessian)
            call surface%derivative_order(Xt=paired(point,1:2),order=[1,1],Dgc=point_mixed)
            correct=correct .and. maxval(abs(basis(point,:)-point_basis))<1.0e-13_rk &
                .and. maxval(abs(gradient(point,:,:)-point_gradient))<1.0e-13_rk &
                .and. maxval(abs(hessian(point,:,:)-point_hessian))<1.0e-13_rk &
                .and. maxval(abs(mixed(point,:)-point_mixed))<1.0e-13_rk
        end do
        call surface%modify_Xc(Xc=controls+0.2_rk)
        call surface%create()
        points=surface%get_Xg()
        correct=correct .and. surface%err%ok .and. all(surface%get_ng()==[3,1])
        do point=1,3
            correct=correct .and. maxval(abs(points(point,:)-surface%cmp_Xg(paired(point,1:2))))<1.0e-13_rk
        end do
        call ut%test(ti)%check(name="paired surface samples override directions and drive all cached queries", &
            res=correct,expected=.true.,msg="Paired rows must survive design updates without becoming a Cartesian grid.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0261


    subroutine forcad_nurbs_surface_0262(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        real(rk), parameter :: xi(2)=[0.73_rk,0.43_rk], step=2.0e-6_rk
        real(rk) :: controls(12,2), weights(12), plus_xi(2), minus_xi(2), tolerance
        real(rk), allocatable :: hessian(:,:), gradient(:,:), basis(:), mixed(:), plus(:,:), minus(:,:), scaled(:,:)
        integer :: variant, direction, i
        logical :: correct

        controls(:,1)=[(real(mod(i-1,4),rk)/3.0_rk,i=1,12)]
        do i=0,2
            controls(4*i+1:4*i+4,2)=0.5_rk*i
        end do
        weights=[1.0_rk,0.7_rk,2.0_rk,1.3_rk,0.8_rk,1.7_rk,0.6_rk,1.1_rk,1.4_rk,0.9_rk,1.8_rk,1.2_rk]
        correct=.true.
        do variant=1,2
            if (variant==1) then
                call surface%set(degree=[2,2],nc=[4,3],Xc=controls)
            else
                call surface%set(degree=[2,2],nc=[4,3],Xc=controls,Wc=weights)
            end if
            call surface%derivative2(Xt=xi,d2Tgc=hessian,dTgc=gradient,Tgc=basis)
            tolerance=2.0e-7_rk*max(1.0_rk,maxval(abs(hessian)))
            correct=correct .and. surface%err%ok .and. abs(sum(basis)-1.0_rk)<1.0e-13_rk &
                .and. maxval(abs(sum(gradient,dim=1)))<1.0e-12_rk &
                .and. maxval(abs(sum(hessian(1:12,:),dim=1)))<1.0e-11_rk &
                .and. maxval(abs(sum(hessian(13:24,:),dim=1)))<1.0e-11_rk
            do direction=1,2
                plus_xi=xi
                minus_xi=xi
                plus_xi(direction)=plus_xi(direction)+step
                minus_xi(direction)=minus_xi(direction)-step
                call surface%derivative(Xt=plus_xi,dTgc=plus)
                call surface%derivative(Xt=minus_xi,dTgc=minus)
                correct=correct .and. maxval(abs(hessian(1:12,direction) &
                    -(plus(:,1)-minus(:,1))/(2.0_rk*step)))<tolerance &
                    .and. maxval(abs(hessian(13:24,direction) &
                    -(plus(:,2)-minus(:,2))/(2.0_rk*step)))<tolerance
            end do
            call surface%derivative_order(Xt=xi,order=[2,0],Dgc=mixed)
            correct=correct .and. maxval(abs(hessian(1:12,1)-mixed))<1.0e-12_rk
            call surface%derivative_order(Xt=xi,order=[1,1],Dgc=mixed)
            correct=correct .and. maxval(abs(hessian(13:24,1)-mixed))<1.0e-12_rk &
                .and. maxval(abs(hessian(1:12,2)-mixed))<1.0e-12_rk
            call surface%derivative_order(Xt=xi,order=[0,2],Dgc=mixed)
            correct=correct .and. maxval(abs(hessian(13:24,2)-mixed))<1.0e-12_rk
        end do
        call surface%modify_Wc(Wc=weights*scale(1.0_rk,800))
        call surface%derivative2(Xt=xi,d2Tgc=scaled)
        correct=correct .and. maxval(abs(scaled-hessian))<1.0e-12_rk
        call ut%test(ti)%check(name="shared surface Hessian kernel matches gradient differences and mixed derivatives", &
            res=correct,expected=.true.,msg="Polynomial and rational Hessians must preserve the quotient rule and weight scaling.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0262


    subroutine forcad_nurbs_surface_0263(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, unset
        integer, parameter :: selection(7)=[12,6,0,6,1,13,8], empty(0)=[integer ::]
        real(rk) :: controls(12,2), parameters(3,2), expected_hessian(14,2), expected_gradient(7,2), expected_basis(7)
        real(rk), allocatable :: full_hessian(:,:), full_gradient(:,:), full_basis(:), hessian(:,:), gradient(:,:), basis(:)
        real(rk), allocatable :: grid_hessian(:,:,:), grid_gradient(:,:,:), grid_basis(:,:), optional_hessian(:,:,:)
        integer :: i, selected, point
        logical :: correct

        controls(:,1)=[(real(mod(i-1,4),rk)/3.0_rk,i=1,12)]
        do i=0,2
            controls(4*i+1:4*i+4,2)=0.5_rk*i
        end do
        parameters(:,1)=[0.73_rk,0.11_rk,-0.2_rk]
        parameters(:,2)=[0.43_rk,0.92_rk,0.44_rk]
        call surface%set(degree=[2,2],nc=[4,3],Xc=controls, &
            Wc=[1.0_rk,0.7_rk,2.0_rk,1.3_rk,0.8_rk,1.7_rk,0.6_rk,1.1_rk,1.4_rk,0.9_rk,1.8_rk,1.2_rk])
        call surface%derivative2(Xt=parameters(1,:),d2Tgc=full_hessian,dTgc=full_gradient,Tgc=full_basis)
        expected_hessian=0.0_rk
        expected_gradient=0.0_rk
        expected_basis=0.0_rk
        do i=1,size(selection)
            selected=selection(i)
            if (selected<1 .or. selected>12) cycle
            expected_hessian(i,:)=full_hessian(selected,:)
            expected_hessian(7+i,:)=full_hessian(12+selected,:)
            expected_gradient(i,:)=full_gradient(selected,:)
            expected_basis(i)=full_basis(selected)
        end do
        call surface%derivative2(Xt=parameters(1,:),d2Tgc=hessian,elem=selection)
        correct=maxval(abs(hessian-expected_hessian))<1.0e-13_rk
        call surface%derivative2(Xt=parameters(1,:),d2Tgc=hessian,dTgc=gradient,elem=selection)
        correct=correct .and. maxval(abs(hessian-expected_hessian))<1.0e-13_rk &
            .and. maxval(abs(gradient-expected_gradient))<1.0e-13_rk
        call surface%derivative2(Xt=parameters(1,:),d2Tgc=hessian,Tgc=basis,elem=selection)
        correct=correct .and. maxval(abs(hessian-expected_hessian))<1.0e-13_rk &
            .and. maxval(abs(basis-expected_basis))<1.0e-13_rk
        call surface%derivative2(Xt=parameters(1,:),d2Tgc=hessian,dTgc=gradient,Tgc=basis,elem=selection)
        correct=correct .and. maxval(abs(hessian-expected_hessian))<1.0e-13_rk &
            .and. maxval(abs(gradient-expected_gradient))<1.0e-13_rk &
            .and. maxval(abs(basis-expected_basis))<1.0e-13_rk
        call surface%derivative2(Xt=parameters(1,:),d2Tgc=hessian,dTgc=gradient,Tgc=basis,elem=empty)
        correct=correct .and. all(shape(hessian)==[0,2]) .and. all(shape(gradient)==[0,2]) .and. size(basis)==0
        call surface%create(Xt=parameters)
        call surface%derivative2(d2Tgc=grid_hessian,dTgc=grid_gradient,Tgc=grid_basis)
        do point=1,3
            call surface%derivative2(Xt=parameters(point,:),d2Tgc=hessian,dTgc=gradient,Tgc=basis)
            correct=correct .and. maxval(abs(grid_hessian(point,:,:)-hessian))<1.0e-13_rk &
                .and. maxval(abs(grid_gradient(point,:,:)-gradient))<1.0e-13_rk &
                .and. maxval(abs(grid_basis(point,:)-basis))<1.0e-13_rk
        end do
        call surface%derivative2(d2Tgc=optional_hessian)
        correct=correct .and. maxval(abs(optional_hessian-grid_hessian))<1.0e-13_rk
        call surface%derivative2(d2Tgc=optional_hessian,dTgc=grid_gradient)
        correct=correct .and. maxval(abs(optional_hessian-grid_hessian))<1.0e-13_rk
        call surface%derivative2(d2Tgc=optional_hessian,Tgc=grid_basis)
        correct=correct .and. maxval(abs(optional_hessian-grid_hessian))<1.0e-13_rk &
            .and. surface%err%ok .and. all(surface%get_ng()==[3,1])
        call surface%derivative2(Xt=[parameters(1,:),ieee_value(0.0_rk,ieee_quiet_nan)],d2Tgc=hessian)
        correct=correct .and. maxval(abs(hessian-full_hessian))<1.0e-13_rk
        call surface%derivative2(Xt=[0.3_rk],d2Tgc=hessian,dTgc=gradient,Tgc=basis)
        correct=correct .and. .not. surface%err%ok .and. size(hessian)==0 .and. size(gradient)==0 .and. size(basis)==0
        call surface%err%reset()
        call surface%derivative2(Xt=[0.3_rk,ieee_value(0.0_rk,ieee_quiet_nan)],d2Tgc=hessian)
        correct=correct .and. .not. surface%err%ok .and. size(hessian)==0
        call unset%derivative2(Xt=[0.3_rk,0.4_rk],d2Tgc=hessian,dTgc=gradient,Tgc=basis)
        correct=correct .and. .not. unset%err%ok .and. size(hessian)==0 .and. size(gradient)==0 .and. size(basis)==0
        call ut%test(ti)%check(name="surface Hessian selection preserves global normalization and optional outputs", &
            res=correct,expected=.true.,msg="Selected, repeated, invalid, empty, and dense queries must share one normalized Hessian.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0263


    subroutine forcad_nurbs_surface_0264(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, unset
        real(rk), parameter :: step=2.0e-6_rk
        real(rk) :: controls(12,3), storage(8,6), parameters(4,2), plus(4,2), minus(4,2)
        real(rk), allocatable :: points(:,:), expected(:,:), plus_points(:,:), minus_points(:,:), point(:), basis(:)
        real(rk), allocatable :: gradient(:,:,:), invalid_gradient(:,:), cached(:,:), axis1(:), axis2(:)
        integer, allocatable :: connectivity(:,:)
        integer :: i, direction
        logical :: correct

        controls(:,1)=[(real(mod(i-1,4),rk)/3.0_rk,i=1,12)]
        do i=0,2
            controls(4*i+1:4*i+4,2)=0.5_rk*i
        end do
        controls(:,3)=controls(:,1)*controls(:,2)
        call surface%set(degree=[2,2],nc=[4,3],Xc=controls, &
            Wc=[1.0_rk,0.7_rk,2.0_rk,1.3_rk,0.8_rk,1.7_rk,0.6_rk,1.1_rk,1.4_rk,0.9_rk,1.8_rk,1.2_rk])
        call surface%create(4,3)
        cached=surface%get_Xg()
        axis1=surface%get_Xt(1)
        axis2=surface%get_Xt(2)
        connectivity=surface%get_elem_Xg_vis()
        parameters(:,1)=[0.73_rk,0.11_rk,0.49_rk,-0.2_rk]
        parameters(:,2)=[0.43_rk,0.92_rk,0.21_rk,0.44_rk]
        storage=ieee_value(0.0_rk,ieee_quiet_nan)
        storage(1:7:2,2)=parameters(:,1)
        storage(1:7:2,4)=parameters(:,2)
        points=surface%cmp_Xg(storage(1:7:2,2:6:2))
        correct=all(shape(points)==[4,3])
        allocate(expected(4,3),gradient(4,12,2))
        do i=1,4
            point=surface%cmp_Xg(parameters(i,:))
            call surface%basis(Xt=parameters(i,:),Tgc=basis)
            correct=correct .and. maxval(abs(points(i,:)-point))<1.0e-13_rk &
                .and. maxval(abs(points(i,:)-matmul(basis,controls)))<1.0e-13_rk
            call surface%derivative(Xt=parameters(i,:),dTgc=invalid_gradient)
            gradient(i,:,:)=invalid_gradient
        end do
        do direction=1,2
            plus=parameters
            minus=parameters
            plus(:,direction)=plus(:,direction)+step
            minus(:,direction)=minus(:,direction)-step
            plus_points=surface%cmp_Xg(plus)
            minus_points=surface%cmp_Xg(minus)
            do i=1,4
                expected(i,:)=matmul(gradient(i,:,direction),controls)
            end do
            correct=correct .and. maxval(abs((plus_points-minus_points)/(2.0_rk*step)-expected))<2.0e-8_rk
        end do
        points=surface%cmp_Xg(storage(1:0,2:6:2))
        correct=correct .and. all(shape(points)==[0,3])
        points=surface%cmp_Xg(storage(1:7:2,2:2))
        correct=correct .and. all(shape(points)==[0,0])
        storage(3,2)=ieee_value(0.0_rk,ieee_quiet_nan)
        points=surface%cmp_Xg(storage(1:7:2,2:6:2))
        correct=correct .and. all(shape(points)==[0,0])
        points=unset%cmp_Xg(parameters)
        correct=correct .and. all(shape(points)==[0,0]) .and. unset%err%ok .and. surface%err%ok &
            .and. all(surface%get_Xg()==cached) .and. all(surface%get_ng()==[4,3]) &
            .and. all(surface%get_Xt(1)==axis1) .and. all(surface%get_Xt(2)==axis2) &
            .and. all(surface%get_elem_Xg_vis()==connectivity)
        call surface%basis(Xt=[0.3_rk],Tgc=basis)
        correct=correct .and. .not. surface%err%ok .and. size(basis)==0
        call surface%err%reset()
        call surface%derivative(Xt=[0.3_rk,ieee_value(0.0_rk,ieee_quiet_nan)],dTgc=invalid_gradient,Tgc=basis)
        correct=correct .and. .not. surface%err%ok .and. size(invalid_gradient)==0 .and. size(basis)==0
        call ut%test(ti)%check(name="paired batch surface evaluation accepts strides and preserves the sample cache", &
            res=correct,expected=.true.,msg="Batch geometry, basis contractions, and finite differences must agree without cache writes.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0264


    subroutine forcad_nurbs_surface_0265(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: degree(2)=[2,2], nc(2)=[4,3], selection(5)=[12,6,6,0,1]
        real(rk), parameter :: knot1(7)=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(6)=[0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk], xi(2)=[0.73_rk,0.43_rk]
        real(rk), parameter :: linear_knot(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: weights(12), local_weights(5), expected_basis(5), expected_gradient(5,2), denominator, derivative
        real(rk) :: parameters(3,2)
        real(rk), allocatable :: full_basis(:), full_gradient(:,:), basis(:), gradient(:,:), polynomial(:), polynomial_gradient(:,:)
        real(rk), allocatable :: vector_basis(:,:), vector_gradient(:,:,:), function_basis(:,:)
        integer :: i, d, reverse(12)
        logical :: correct

        weights=[1.0_rk,0.7_rk,2.0_rk,1.3_rk,0.8_rk,1.7_rk,0.6_rk,1.1_rk,1.4_rk,0.9_rk,1.8_rk,1.2_rk]
        local_weights=[1.2_rk,1.7_rk,0.8_rk,2.1_rk,0.9_rk]
        call compute_dTgc(xi,knot1,knot2,degree,nc,weights,full_gradient,full_basis)
        basis=compute_Tgc(xi,knot1,knot2,degree,nc,weights)
        correct=maxval(abs(basis-full_basis))<1.0e-13_rk
        expected_basis=0.0_rk
        expected_gradient=0.0_rk
        do i=1,size(selection)
            if (selection(i)<1 .or. selection(i)>12) cycle
            expected_basis(i)=full_basis(selection(i))
            expected_gradient(i,:)=full_gradient(selection(i),:)
        end do
        call compute_dTgc(xi,knot1,knot2,degree,nc,weights,gradient,basis,selection)
        correct=correct .and. maxval(abs(basis-expected_basis))<1.0e-13_rk &
            .and. maxval(abs(gradient-expected_gradient))<1.0e-13_rk
        basis=compute_Tgc(xi,knot1,knot2,degree,nc,weights,selection)
        correct=correct .and. maxval(abs(basis-expected_basis))<1.0e-13_rk .and. abs(sum(basis)-1.0_rk)>1.0e-3_rk
        call compute_dTgc(xi,knot1,knot2,degree,nc,polynomial_gradient,polynomial,selection)
        basis=compute_Tgc(xi,knot1,knot2,degree,nc,selection)
        correct=correct .and. maxval(abs(basis-polynomial))<1.0e-13_rk
        denominator=sum(polynomial*local_weights)
        expected_basis=polynomial*local_weights/denominator
        do d=1,2
            derivative=sum(polynomial_gradient(:,d)*local_weights)
            expected_gradient(:,d)=(polynomial_gradient(:,d)*local_weights-expected_basis*derivative)/denominator
        end do
        call compute_dTgc(xi,knot1,knot2,degree,nc,local_weights,gradient,basis,selection)
        correct=correct .and. maxval(abs(basis-expected_basis))<1.0e-13_rk &
            .and. maxval(abs(gradient-expected_gradient))<1.0e-13_rk &
            .and. abs(sum(basis)-1.0_rk)<1.0e-13_rk .and. maxval(abs(sum(gradient,dim=1)))<1.0e-12_rk
        basis=compute_Tgc(xi,knot1,knot2,degree,nc,local_weights*scale(1.0_rk,800),selection)
        correct=correct .and. maxval(abs(basis-expected_basis))<1.0e-13_rk
        reverse=[(13-i,i=1,12)]
        call compute_dTgc(xi,knot1,knot2,degree,nc,weights,gradient,basis,reverse)
        correct=correct .and. maxval(abs(basis-full_basis(reverse)))<1.0e-13_rk &
            .and. maxval(abs(gradient-full_gradient(reverse,:)))<1.0e-13_rk
        parameters(:,1)=[xi(1),0.11_rk,0.4_rk]
        parameters(:,2)=[xi(2),0.92_rk,0.6_rk]
        call compute_dTgc(parameters,knot1,knot2,degree,nc,[2,1],weights,vector_gradient,vector_basis)
        function_basis=compute_Tgc(parameters,knot1,knot2,degree,nc,[2,1],weights)
        correct=correct .and. all(shape(vector_basis)==[2,12]) &
            .and. maxval(abs(function_basis-vector_basis))<1.0e-13_rk
        do i=1,2
            call compute_dTgc(parameters(i,:),knot1,knot2,degree,nc,weights,gradient,basis)
            correct=correct .and. maxval(abs(vector_basis(i,:)-basis))<1.0e-13_rk &
                .and. maxval(abs(vector_gradient(i,:,:)-gradient))<1.0e-13_rk
        end do
        call compute_dTgc(parameters,knot1,knot2,degree,nc,[2,1],vector_gradient,vector_basis)
        function_basis=compute_Tgc(parameters,knot1,knot2,degree,nc,[2,1])
        correct=correct .and. maxval(abs(function_basis-vector_basis))<1.0e-13_rk &
            .and. maxval(abs(sum(vector_basis,dim=2)-1.0_rk))<1.0e-13_rk
        basis=compute_Tgc([1.0e-200_rk,1.0e-200_rk],linear_knot,linear_knot,[1,1],[2,2], &
            [1.0e-300_rk,1.0e100_rk,1.0e100_rk,1.0e300_rk,1.0e-300_rk],[1,4,4,0,5])
        correct=correct .and. maxval(abs(basis-[1.0_rk/3,1.0_rk/3,1.0_rk/3,0.0_rk,0.0_rk]))<1.0e-13_rk
        basis=compute_Tgc([0.0_rk,0.0_rk],linear_knot,linear_knot,[1,1],[2,2], &
            [1.0e100_rk,1.0e-300_rk,1.0e100_rk,1.0e300_rk,1.0e-300_rk],[4,1,4,0,5])
        correct=correct .and. all(basis==[0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk])
        basis=compute_Tgc(xi,linear_knot,linear_knot,[1,1],[2,2],[1.0_rk,-1.0_rk],[1,4])
        correct=correct .and. all(basis==0.0_rk)
        call ut%test(ti)%check(name="exported surface basis adapters preserve local and global rational weight semantics", &
            res=correct,expected=.true.,msg="Positional scalar/vector adapters must preserve selection, local weights, and row counts.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0265


    subroutine forcad_nurbs_surface_0266(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(debug) :: err
        real(rk), parameter :: width=1.0e-9_rk
        real(rk) :: controls(6,3), weights(6), embedded(4,4), area, reference, quadrature_area
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:)
        integer :: element
        logical :: correct

        controls(:,1)=[0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.5_rk,2.0_rk]
        controls(:,2)=[0.0_rk,0.0_rk,0.0_rk,width,width,width]
        controls(:,3)=0.0_rk
        weights=[1.0_rk,1.3_rk,0.8_rk,2.0_rk,0.7_rk,1.6_rk]
        call surface%set(degree=[1,1],nc=[3,2],Xc=controls)
        call surface%cmp_area(area,err=err)
        correct=err%ok .and. abs(area/width-1.0_rk)<1.0e-12_rk
        call surface%modify_Wc(Wc=weights)
        call surface%cmp_area(reference,ngauss=[3,2],err=err)
        correct=correct .and. err%ok
        quadrature_area=0.0_rk
        do element=1,2
            call surface%ansatz_element(element,basis,gradient,measure,ngauss=[3,2],err=err)
            correct=correct .and. err%ok
            quadrature_area=quadrature_area+sum(measure)
        end do
        correct=correct .and. abs(reference-quadrature_area)/width<1.0e-12_rk
        call surface%modify_Wc(Wc=weights*scale(1.0_rk,700))
        call surface%cmp_area(area,ngauss=[3,2],err=err)
        correct=correct .and. err%ok .and. abs(area-reference)/width<1.0e-12_rk
        embedded(:,1)=[0.0_rk,1.0_rk,0.0_rk,1.0_rk]
        embedded(:,2)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        embedded(:,3)=embedded(:,1)+embedded(:,2)
        embedded(:,4)=embedded(:,1)-embedded(:,2)
        call surface%set(nc=[2,2],Xc=embedded)
        call surface%cmp_area(area,err=err)
        correct=correct .and. err%ok .and. abs(area-3.0_rk)<1.0e-12_rk
        call surface%ansatz_element(1,basis,gradient,measure,err=err)
        correct=correct .and. err%ok .and. abs(sum(measure)-area)<1.0e-12_rk
        call ut%test(ti)%check(name="thin embedded surface area shares the IGA measure and rational weight gauge", &
            res=correct,expected=.true.,msg="Conditioned area must match analytic thin geometry and the same element quadrature.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0266


    subroutine forcad_nurbs_surface_0267(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, unset
        type(debug) :: err
        real(rk) :: area, overflow(6,2)
        real(rk), allocatable :: cached(:,:), axis(:), invalid(:,:)
        integer, allocatable :: connectivity(:,:)
        logical :: correct

        call surface%set(degree=[1,1],nc=[2,2], &
            Xc=reshape([1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]))
        call surface%create(3,2)
        cached=surface%get_Xg()
        axis=surface%get_Xt(1)
        connectivity=surface%get_elem_Xg_vis()
        call surface%cmp_area(area)
        correct=surface%err%ok .and. abs(area-1.0_rk)<1.0e-13_rk
        call surface%cmp_area(area,strict=.true.,err=err)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. area==0.0_rk
        call surface%basis(res1=0,res2=2,Tgc=invalid)
        call surface%cmp_area(area,err=err)
        correct=correct .and. err%ok .and. .not. surface%err%ok .and. abs(area-1.0_rk)<1.0e-13_rk
        call surface%err%reset()
        correct=correct .and. all(surface%get_Xg()==cached) .and. all(surface%get_ng()==[3,2]) &
            .and. all(surface%get_Xt(1)==axis) .and. all(surface%get_elem_Xg_vis()==connectivity)
        call surface%cmp_area(area,ngauss=[0,2],err=err)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. area==0.0_rk
        call unset%cmp_area(area,err=err)
        correct=correct .and. .not. err%ok .and. unset%err%ok .and. area==0.0_rk
        call surface%cmp_area(area,ngauss=[1,-1])
        correct=correct .and. .not. surface%err%ok .and. area==0.0_rk
        overflow(:,1)=[0.0_rk,1.0e308_rk,0.0_rk,0.0_rk,1.0e308_rk,0.0_rk]
        overflow(:,2)=[0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        call unset%set(knot1=[0.0_rk,0.0_rk,1.0_rk,2.0_rk,2.0_rk], &
            knot2=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],Xc=overflow)
        call unset%cmp_area(area,err=err)
        correct=correct .and. .not.err%ok .and. ieee_is_finite(area) .and. area>0.0_rk
        call ut%test(ti)%check(name="surface area honors orientation, private diagnostics, cache state, and invalid inputs", &
            res=correct,expected=.true.,msg="Area integration must preserve caller state and reject invalid counts or geometry safely.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0267


    subroutine forcad_nurbs_surface_0268(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(debug) :: err
        real(rk) :: controls(12,3), weights(12), x, y, xi(2), step(2), point_measure
        real(rk), parameter :: h=2.0e-6_rk
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), points(:,:), jacobian(:,:,:), hessian(:,:,:,:)
        real(rk), allocatable :: point_basis(:), point_gradient(:,:), point(:), point_jacobian(:,:), point_hessian(:,:,:)
        real(rk), allocatable :: rule(:,:), rule_weights(:), plus(:), minus(:), cached(:,:), reference(:,:,:)
        integer :: i, j, a, ig, d
        logical :: correct

        do j=1,3
            y=real(j-1,rk)/2.0_rk
            do i=1,4
                a=i+4*(j-1)
                x=real(i-1,rk)/3.0_rk
                controls(a,:)=[x,y,x*y+0.2_rk*y*y]
                weights(a)=1.0_rk+0.1_rk*real(mod(a,4),rk)
            end do
        end do
        call surface%set(degree=[2,2],nc=[4,3],Xc=controls,Wc=weights)
        call surface%create(3,4)
        cached=surface%get_Xg()
        call surface%ansatz_element(2,basis,gradient,measure,ngauss=[3,2],Xg=points, &
            d2Tgc_dXg2=hessian,err=err,dXg_dXt=jacobian)
        correct=err%ok .and. all(shape(jacobian)==[3,2,6])
        reference=jacobian
        call gauss_leg([0.0_rk,1.0_rk],[0.0_rk,1.0_rk],[2,1],rule,rule_weights)
        do ig=1,6
            xi=[0.5_rk+0.5_rk*rule(ig,1),rule(ig,2)]
            call surface%ansatz(2,ig,point_basis,point_gradient,point_measure,ngauss=[3,2], &
                d2Tgc_dXg2=point_hessian,err=err,Xg=point,dXg_dXt=point_jacobian)
            correct=correct .and. err%ok .and. maxval(abs(point-points(:,ig)))<1.0e-13_rk &
                .and. maxval(abs(point_jacobian-jacobian(:,:,ig)))<1.0e-13_rk &
                .and. maxval(abs(point_hessian-hessian(:,:,:,ig)))<1.0e-11_rk &
                .and. maxval(abs(point_gradient-gradient(:,:,ig)))<1.0e-12_rk &
                .and. maxval(abs(point_basis-basis(:,ig)))<1.0e-13_rk &
                .and. abs(point_measure-measure(ig))<1.0e-13_rk &
                .and. maxval(abs(point-surface%cmp_Xg(xi)))<1.0e-13_rk
            do d=1,2
                step=0.0_rk
                step(d)=h
                plus=surface%cmp_Xg(xi+step)
                minus=surface%cmp_Xg(xi-step)
                correct=correct .and. maxval(abs((plus-minus)/(2.0_rk*h)-jacobian(:,d,ig)))<2.0e-9_rk
            end do
        end do
        call surface%ansatz_element(2,basis,gradient,measure,ngauss=[3,2],Xg=points,err=err,dXg_dXt=jacobian)
        correct=correct .and. err%ok .and. maxval(abs(jacobian-reference))<1.0e-13_rk &
            .and. all(surface%get_Xg()==cached) .and. all(surface%get_ng()==[3,4])
        call ut%test(ti)%check(name="surface analysis returns consistent points and raw geometry Jacobians", &
            res=correct,expected=.true.,msg="Scalar and reused element data must agree with rational geometry and finite differences.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0268


    subroutine forcad_nurbs_surface_0269(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(debug) :: err
        real(rk) :: singular_u, xi(2), point_measure
        real(rk), allocatable :: rule(:,:), rule_weights(:), basis(:,:), gradient(:,:,:), measure(:), points(:,:)
        real(rk), allocatable :: jacobian(:,:,:), hessian(:,:,:,:), point_basis(:), point_gradient(:,:), point(:)
        real(rk), allocatable :: point_jacobian(:,:), point_hessian(:,:,:), cached(:,:)
        logical :: correct

        call gauss_leg([0.0_rk,1.0_rk],[0.0_rk,1.0_rk],[1,0],rule,rule_weights)
        singular_u=rule(2,1)
        call surface%set(degree=[1,1],nc=[2,2], &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,-singular_u,1.0_rk-singular_u],[4,2]))
        call surface%create(3,2)
        cached=surface%get_Xg()
        xi=rule(1,:)
        call surface%ansatz(1,1,point_basis,point_gradient,point_measure,ngauss=[2,1], &
            err=err,Xg=point,dXg_dXt=point_jacobian)
        correct=err%ok .and. maxval(abs(point-[xi(1),(xi(1)-singular_u)*xi(2)]))<1.0e-14_rk &
            .and. maxval(abs(point_jacobian-reshape([1.0_rk,xi(2),0.0_rk,xi(1)-singular_u],[2,2])))<1.0e-14_rk
        call surface%ansatz_element(1,basis,gradient,measure,ngauss=[2,1],Xg=points, &
            d2Tgc_dXg2=hessian,err=err,dXg_dXt=jacobian)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. all(basis==0.0_rk) &
            .and. all(gradient==0.0_rk) .and. all(measure==0.0_rk) .and. all(points==0.0_rk) &
            .and. all(jacobian==0.0_rk) .and. all(hessian==0.0_rk)
        call surface%ansatz(1,2,point_basis,point_gradient,point_measure,ngauss=[2,1], &
            d2Tgc_dXg2=point_hessian,err=err,Xg=point,dXg_dXt=point_jacobian)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. all(point_basis==0.0_rk) &
            .and. all(point_gradient==0.0_rk) .and. point_measure==0.0_rk .and. all(point==0.0_rk) &
            .and. all(point_jacobian==0.0_rk) .and. all(point_hessian==0.0_rk) &
            .and. all(surface%get_Xg()==cached) .and. all(surface%get_ng()==[3,2])
        call surface%set_tetragon([3.0e-162_rk,3.0e-162_rk],[2,2])
        call surface%ansatz_element(1,basis,gradient,measure,ngauss=[2,2],err=err,dXg_dXt=jacobian)
        correct=correct .and. .not. err%ok .and. all(measure==0.0_rk) .and. all(jacobian==0.0_rk)
        call surface%ansatz(1,1,point_basis,point_gradient,point_measure,ngauss=[2,2],err=err,dXg_dXt=point_jacobian)
        correct=correct .and. .not. err%ok .and. point_measure==0.0_rk .and. all(point_jacobian==0.0_rk)
        call ut%test(ti)%check(name="surface geometry analysis clears complete outputs on a later singular point", &
            res=correct,expected=.true.,msg="A failed element must clear earlier point and Jacobian columns without changing cached data.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0269


    subroutine forcad_nurbs_surface_0270(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: geometry, reference
        real(rk), parameter :: knots(9)=[-2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.8_rk]
        real(rk), parameter :: ring(6)=[1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk]
        real(rk), parameter :: line_weights(6)=[1.0_rk,2.0_rk,0.7_rk,1.3_rk,1.0_rk,2.0_rk]
        real(rk), parameter :: insertion(2)=[1.1_rk,3.8_rk]
        real(rk) :: controls(36,3),weights(36),xi(2),expected(3),constant_controls(14,3)
        integer, allocatable :: removed(:)
        integer :: i,j,node,d,model
        logical :: correct

        do j=1,6
            do i=1,6
                node=i+6*(j-1)
                controls(node,:)=[ring(i)+0.1_rk*ring(j),ring(j)+0.1_rk*ring(i),2.0_rk+0.1_rk*ring(i)*ring(j)]
                weights(node)=line_weights(i)*line_weights(j)
            end do
        end do
        correct=.true.
        xi=[0.31_rk,0.73_rk]
        do model=1,2
            call reference%set(knot1=knots,knot2=knots,Xc=controls,Wc=weights,degree=[2,2],wrap_parameters=[.true.,.true.])
            if(model==2) call reference%modify_Wc(2.0_rk+0.0_rk*weights)
            expected=reference%cmp_Xg(xi)
            do d=1,2
                geometry=reference
                call geometry%insert_knots(d,[insertion(d)],[2])
                call geometry%remove_knots(d,[insertion(d)],[2],removed)
                correct=correct .and. geometry%err%ok .and. all(removed==2)
                if(.not.geometry%err%ok) cycle
                correct=correct .and. all(geometry%get_nc()==6)
                if(any(geometry%get_nc()/=6)) cycle
                correct=correct .and. all(geometry%get_nc()==6) &
                    .and. maxval(abs(geometry%get_Xc()-controls))<2.0e-12_rk &
                    .and. maxval(abs(geometry%get_Wc()-reference%get_Wc()))<2.0e-12_rk &
                    .and. maxval(abs(geometry%get_knot(d)-knots))<2.0e-14_rk &
                    .and. geometry%get_parameter_topology(d)=="periodic" &
                    .and. geometry%get_parameter_wrapping(d) &
                    .and. maxval(abs(geometry%cmp_Xg(xi)-expected))<2.0e-12_rk &
                    .and. maxval(abs(geometry%cmp_Xg(xi+[4.0_rk,-4.0_rk])-expected))<2.0e-12_rk
            end do
        end do
        constant_controls(:,1)=3.0_rk
        constant_controls(:,2)=5.0_rk
        constant_controls(:,3)=7.0_rk
        call geometry%set(knot1=[-0.5_rk,-0.5_rk,-0.5_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk, &
                1.0_rk,1.5_rk,1.5_rk,1.5_rk],knot2=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], &
            Xc=constant_controls,degree=[3,1])
        call geometry%remove_knots(1,[0.5_rk],[3],removed)
        correct=correct .and. geometry%err%ok .and. all(removed==3) &
            .and. all(geometry%get_nc()==[4,2]) .and. geometry%get_parameter_topology(1)=="periodic"
        call ut%test(ti)%check(name="periodic surface removes repeated nonuniform knots in every direction", &
            res=correct,expected=.true.,msg="Cyclic removal must restore controls, positive weights, active knots and wrapped geometry.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0270


    subroutine forcad_nurbs_surface_0271(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: geometry, missing, space
        integer, allocatable :: removed(:)
        real(rk), allocatable :: controls(:,:),knots(:)
        logical :: correct

        call geometry%set(degree=[1,1],nc=[2,2], &
            Xc=reshape([1.0_rk,2.0_rk,1.0_rk,2.0_rk,1.0_rk,1.0_rk,2.0_rk,2.0_rk],[4,2]))
        call geometry%insert_knots(1,[0.5_rk],[1])
        controls=geometry%get_Xc()
        knots=geometry%get_knot(1)
        call geometry%remove_knots(1,[0.5_rk,0.0_rk],[1,1],removed)
        correct=.not.geometry%err%ok .and. all(removed==0)
        call geometry%err%reset()
        correct=correct .and. all(geometry%get_Xc()==controls) .and. all(geometry%get_knot(1)==knots)
        call geometry%remove_knots(1,[0.5_rk],[1],removed)
        correct=correct .and. geometry%err%ok .and. all(removed==1)
        call missing%remove_knots(1,[0.5_rk],[1],removed)
        correct=correct .and. .not.missing%err%ok .and. all(removed==0)
        call space%set(degree=[1,1], &
            Xth_dir1=[0.0_rk,1.0_rk],continuity1=[-1,-1], &
            Xth_dir2=[0.0_rk,1.0_rk],continuity2=[-1,-1])
        call space%remove_knots(1,[0.5_rk],[1],removed)
        correct=correct .and. .not.space%err%ok .and. all(removed==0)
        call ut%test(ti)%check(name="surface knot removal reports only committed counts and validates geometry", &
            res=correct,expected=.true.,msg="A later invalid request must leave controls and counts unchanged; missing geometry is recoverable.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0271


    subroutine forcad_nurbs_surface_0272(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: geometry
        real(rk), parameter :: controls(4,1)=reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk],[4,1])
        real(rk), allocatable :: points(:,:), parameters(:), Bs(:,:), weights(:)
        logical :: correct
        integer :: i

        call geometry%set(nc=[2,2],Xc=controls)
        call geometry%create(res1=3,res2=2)
        call geometry%set_elem(geometry%cmp_elem())
        call geometry%set_elem_Xc_vis(geometry%cmp_elem_Xc_vis())
        points=geometry%get_Xg()
        parameters=geometry%get_Xt(1)
        call geometry%set(nc=[2,2],Xc=controls,Wc=[-1.0_rk,1.0_rk,1.0_rk,1.0_rk])
        correct=.not.geometry%err%ok
        call geometry%err%reset()
        correct=correct .and. all(geometry%get_Xg()==points) .and. size(geometry%get_elem())>0 .and. &
            size(geometry%get_elem_Xc_vis())>0 .and. size(geometry%get_elem_Xg_vis())>0
        call geometry%set(nc=[2,2],Xc=controls+10.0_rk)
        correct=correct .and. all(geometry%get_ng()==0) .and. size(geometry%get_Xg())==0 .and. &
            size(geometry%get_elem())==0 .and. size(geometry%get_elem_Xc_vis())==0 .and. &
            size(geometry%get_elem_Xg_vis())==0 .and. all(geometry%get_Xt(1)==parameters)
        call geometry%create()
        correct=correct .and. maxval(abs(geometry%get_Xg()-points-10.0_rk))<1.0e-13_rk
        call geometry%set_elem(geometry%cmp_elem())
        call geometry%elevate_degree(dir=1,t=1)
        correct=correct .and. all(geometry%get_degree()==[2,1]) .and. size(geometry%get_elem())==0 .and. &
            size(geometry%get_Xg())==0
        call geometry%create()
        call geometry%set_elem(geometry%cmp_elem())
        call geometry%set_elem_Xc_vis(geometry%cmp_elem_Xc_vis())
        call geometry%set(degree=[1,1],Xth_dir1=[0.0_rk,1.0_rk],continuity1=[-1,-1], &
            Xth_dir2=[0.0_rk,1.0_rk],continuity2=[-1,-1])
        correct=correct .and. geometry%err%ok .and. size(geometry%get_Xg())==0 .and. &
            size(geometry%get_elem())==0 .and. size(geometry%get_elem_Xc_vis())==0 .and. &
            size(geometry%get_elem_Xg_vis())==0 .and. all(geometry%get_Xt(1)==parameters)
        weights=[(0.1_rk*real(i,rk),i=1,4)]
        call geometry%set(nc=[2,2],Xc=controls+0.1_rk,Wc=weights)
        call geometry%create(res1=3,res2=2)
        points=geometry%get_Xg()
        call geometry%set_elem(geometry%cmp_elem())
        call geometry%insert_knots(1,[0.25_rk],[0],Bs=Bs)
        call geometry%elevate_degree(1,0)
        correct=correct .and. geometry%err%ok .and. all(geometry%get_Xc()==controls+0.1_rk) .and. &
            all(geometry%get_Wc()==weights) .and. all(geometry%get_Xg()==points) .and. size(geometry%get_elem())>0 &
            .and. all(matmul(Bs,controls)==controls)
        call ut%test(ti)%check(name="surface spline replacement clears derived caches only after validation", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0272


    subroutine forcad_nurbs_surface_0273(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(nurbs_curve) :: curve, row, plus, minus
        integer, parameter :: degree(2)=[2,3]
        real(rk), parameter :: knot1(7)=[-2.0_rk,-1.0_rk,0.0_rk,0.4_rk,1.0_rk,2.0_rk,3.0_rk]
        real(rk), parameter :: knot2(9)=[-3.0_rk,-2.0_rk,-1.0_rk,0.0_rk,0.6_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk]
        real(rk), parameter :: fixed(3)=[0.0_rk,0.31_rk,1.0_rk], parameters(5)=[0.0_rk,0.17_rk,0.43_rk,0.9_rk,1.0_rk]
        real(rk), parameter :: h=1.0e-5_rk
        real(rk) :: controls(20,4), weights(20), xi(2), expected(4), finite_difference(4), smallest
        real(rk), allocatable :: basis(:), trace_basis(:), plus_basis(:), minus_basis(:), row_controls(:,:), row_weights(:)
        integer :: i,j,node,model,dir,k,p,order(2),n
        logical :: correct

        do j=1,5
            do i=1,4
                node=i+4*(j-1)
                controls(node,:)=[i+0.1_rk*j,j+0.2_rk*i,0.1_rk*i*j,i*i+0.03_rk*j*j]
                weights(node)=1.0_rk+0.2_rk*i+0.1_rk*j+0.03_rk*i*j
            end do
        end do
        correct=.true.
        do model=1,3
            call surface%set(knot1=knot1,knot2=knot2,Xc=controls,degree=degree)
            if (model==2) call surface%modify_Wc(weights)
            if (model==3) call surface%modify_Wc(2.0_rk+0.0_rk*weights)
            do dir=1,2
                do k=1,size(fixed)
                    curve=surface%slice(dir,fixed(k))
                    correct=correct .and. curve%is_valid() .and. curve%get_degree()==degree(3-dir) .and. &
                        all(curve%get_knot()==surface%get_knot(3-dir)) .and. (curve%is_rational().eqv.(model==2))
                    if (.not.curve%err%ok) cycle
                    if (model/=2) correct=correct .and. size(curve%get_Wc())==0
                    do p=1,size(parameters)
                        xi(dir)=fixed(k)
                        xi(3-dir)=parameters(p)
                        correct=correct .and. maxval(abs(curve%cmp_Xg(parameters(p))-surface%cmp_Xg(xi)))<2.0e-12_rk
                        do n=1,3
                            order=0
                            order(3-dir)=n
                            call surface%derivative_order(xi,order,basis)
                            call curve%derivative_order(parameters(p),n,trace_basis)
                            correct=correct .and. maxval(abs(matmul(trace_basis,curve%get_Xc())- &
                                matmul(basis,controls)))<2.0e-10_rk
                        end do
                    end do
                end do
                if (dir==1) then
                    row_controls=controls(1:20:4,:)
                    row_weights=weights(1:20:4)
                else
                    row_controls=controls(1:4,:)
                    row_weights=weights(1:4)
                end if
                call row%set(knot=surface%get_knot(3-dir),Xc=row_controls,degree=degree(3-dir))
                if (model==2) call row%modify_Wc(row_weights)
                curve=surface%slice(dir,0.0_rk)
                correct=correct .and. maxval(abs(curve%cmp_Xg(0.43_rk)-row%cmp_Xg(0.43_rk)))>1.0e-3_rk
                plus=surface%slice(dir,0.31_rk+h)
                minus=surface%slice(dir,0.31_rk-h)
                call plus%derivative_order(0.43_rk,1,plus_basis)
                call minus%derivative_order(0.43_rk,1,minus_basis)
                finite_difference=(matmul(plus_basis,plus%get_Xc())-matmul(minus_basis,minus%get_Xc()))/(2*h)
                xi(dir)=0.31_rk
                xi(3-dir)=0.43_rk
                call surface%derivative_order(xi,[1,1],basis)
                expected=matmul(basis,controls)
                correct=correct .and. maxval(abs(finite_difference-expected))<2.0e-7_rk
            end do
        end do
        call surface%set(nc=[2,2],Xc=reshape([1.0e300_rk,0.0_rk,1.0e300_rk,0.0_rk],[4,1]), &
            Wc=[1.0e-300_rk,1.0e300_rk,1.0e-300_rk,1.0e300_rk])
        curve=surface%slice(1,0.5_rk)
        correct=correct .and. curve%err%ok
        if (curve%err%ok) correct=correct .and. maxval(abs(curve%get_Xc()/1.0e-300_rk-1.0_rk))<1.0e-13_rk
        smallest=nearest(0.0_rk,1.0_rk)
        call surface%set(nc=[2,2],Xc=reshape([0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,1]), &
            Wc=[smallest,2*smallest,2*smallest,2*smallest])
        curve=surface%slice(1,0.5_rk)
        correct=correct .and. curve%err%ok
        if (curve%err%ok) correct=correct .and. maxval(abs(curve%cmp_Xg(0.5_rk)-4.0_rk/7))<1.0e-13_rk
        call ut%test(ti)%check(name="surface slices preserve exact nonclamped polynomial and rational traces", &
            res=correct,expected=.true.,msg="Both directions, endpoint contraction and tangent/mixed derivatives must match the source.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0273


    subroutine forcad_nurbs_surface_0274(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(nurbs_curve) :: curve, shifted
        real(rk), parameter :: knot(9)=[-2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.8_rk]
        real(rk), parameter :: ring(6)=[1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk]
        real(rk), parameter :: line_weights(6)=[1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]
        real(rk) :: controls(36,3), weights(36), xi(2), expected(3)
        real(rk), allocatable :: points(:,:), parameters1(:), parameters2(:)
        integer :: i,j,node,dir
        logical :: correct

        do j=1,6
            do i=1,6
                node=i+6*(j-1)
                controls(node,:)=[ring(i),ring(j),0.1_rk*ring(i)*ring(j)]
                weights(node)=line_weights(i)*line_weights(j)
            end do
        end do
        call surface%set(knot1=knot,knot2=knot,Xc=controls,Wc=weights,degree=[2,2],wrap_parameters=[.true.,.true.])
        call surface%create(res1=4,res2=3)
        points=surface%get_Xg()
        parameters1=surface%get_Xt(1)
        parameters2=surface%get_Xt(2)
        correct=.true.
        do dir=1,2
            curve=surface%slice(dir,1.1_rk)
            shifted=surface%slice(dir,5.1_rk,wrap=.false.)
            correct=correct .and. shifted%err%get_code()==1167 .and. shifted%err%get_location()=="slice" .and. &
                shifted%err%get_category()=="parameterization" .and. shifted%err%has_error()
            shifted=surface%slice(dir,5.1_rk)
            correct=correct .and. curve%is_valid() .and. curve%get_parameter_wrapping() &
                .and. curve%get_parameter_topology()=="periodic"
            if (.not.curve%err%ok .or. .not.shifted%err%ok) cycle
            xi(dir)=1.1_rk
            xi(3-dir)=0.73_rk
            expected=surface%cmp_Xg(xi)
            correct=correct .and. maxval(abs(curve%cmp_Xg(4.73_rk)-expected))<1.0e-12_rk &
                .and. maxval(abs(shifted%cmp_Xg(0.73_rk)-expected))<1.0e-12_rk
            curve=surface%slice(dir,4.0_rk)
            shifted=surface%slice(dir,0.0_rk)
            correct=correct .and. maxval(abs(curve%get_Xc()-shifted%get_Xc()))<1.0e-13_rk
            call curve%modify_Xc(curve%get_Xc()+1.0_rk)
        end do
        correct=correct .and. surface%err%ok .and. all(surface%get_Xc()==controls) &
            .and. all(surface%get_Wc()==weights) .and. all(surface%get_Xg()==points) &
            .and. all(surface%get_Xt(1)==parameters1) .and. all(surface%get_Xt(2)==parameters2) &
            .and. all(surface%get_ng()==[4,3]) .and. all(surface%get_knot(1)==knot) .and. all(surface%get_knot(2)==knot)
        call ut%test(ti)%check(name="surface slices retain periodic wrapping and own independent geometry", &
            res=correct,expected=.true.,msg="Extraction and result edits must preserve every source geometry and sample array.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0274


    subroutine forcad_nurbs_surface_0275(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, missing, space
        type(nurbs_curve) :: curve
        real(rk), allocatable :: points(:,:), controls(:,:)
        logical :: correct
        integer :: dir

        call surface%set_tetragon([2.0_rk,3.0_rk],[2,2])
        call surface%create(res1=3,res2=2)
        points=surface%get_Xg()
        controls=surface%get_Xc()
        correct=.true.
        do dir=0,3,3
            curve=surface%slice(dir,0.5_rk)
            correct=correct .and. .not.curve%err%ok .and. .not.curve%is_valid() .and. surface%err%ok
        end do
        curve=surface%slice(1,ieee_value(0.0_rk,ieee_quiet_nan))
        correct=correct .and. .not.curve%err%ok .and. surface%err%ok
        curve=surface%slice(2,-0.1_rk)
        correct=correct .and. .not.curve%err%ok .and. surface%err%ok
        curve=missing%slice(1,0.5_rk)
        correct=correct .and. .not.curve%err%ok .and. missing%err%ok
        call space%set(degree=[1,1],Xth_dir1=[0.0_rk,1.0_rk],continuity1=[-1,-1], &
            Xth_dir2=[0.0_rk,1.0_rk],continuity2=[-1,-1])
        curve=space%slice(1,0.5_rk)
        correct=correct .and. .not.curve%err%ok .and. space%err%ok
        call surface%err%set(code=100,severity=1,category="slice_test",message="Retain this source diagnostic.", &
            location="slice",suggestion="Reset the source diagnostic before extraction.")
        curve=surface%slice(1,0.5_rk)
        correct=correct .and. .not.curve%err%ok .and. .not.surface%err%ok
        call surface%err%reset()
        correct=correct .and. all(surface%get_Xc()==controls) .and. all(surface%get_Xg()==points)
        call surface%set(knot1=[-huge(1.0_rk),-huge(1.0_rk),huge(1.0_rk),huge(1.0_rk)], &
            knot2=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],Xc=controls,degree=[1,1])
        curve=surface%slice(1,-huge(1.0_rk))
        correct=correct .and. .not.curve%err%ok .and. surface%err%ok &
            .and. all(surface%get_Xc()==controls) &
            .and. all(surface%get_knot(1)==[-huge(1.0_rk),-huge(1.0_rk),huge(1.0_rk),huge(1.0_rk)])
        call ut%test(ti)%check(name="surface slice failures return result diagnostics without changing the source", &
            res=correct,expected=.true.,msg="Invalid parameters, unavailable geometry and sticky diagnostics must remain recoverable.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0275


    subroutine forcad_nurbs_surface_0276(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, patch, left, right
        real(rk), parameter :: knot1(5)=[-1.0_rk,0.0_rk,0.4_rk,1.0_rk,2.0_rk]
        real(rk), parameter :: knot2(7)=[-2.0_rk,-1.0_rk,0.0_rk,0.4_rk,1.0_rk,2.0_rk,3.0_rk]
        real(rk), parameter :: samples(4)=[0.13_rk,0.29_rk,0.57_rk,0.81_rk]
        real(rk) :: controls(12,3), weights(12), xi(2)
        real(rk), allocatable :: points(:,:), parameters1(:), parameters2(:), knots(:), basis(:), restricted_basis(:), right_controls(:,:)
        integer :: i,j,node,model,dir,p,degree(2)
        logical :: correct

        do j=1,4
            do i=1,3
                node=i+3*(j-1)
                controls(node,:)=[i+0.1_rk*j,j+0.2_rk*i,0.1_rk*i*j]
                weights(node)=1.0_rk+0.2_rk*i+0.1_rk*j
            end do
        end do
        correct=.true.
        degree=[1,2]
        do model=1,2
            call surface%set(knot1=knot1,knot2=knot2,Xc=controls,degree=degree,wrap_parameters=[.true.,.true.])
            if (model==2) call surface%modify_Wc(weights)
            call surface%create(res1=4,res2=3)
            call surface%set_elem(surface%cmp_elem())
            points=surface%get_Xg()
            parameters1=surface%get_Xt(1)
            parameters2=surface%get_Xt(2)
            do dir=1,2
                patch=surface%restrict(dir,0.13_rk,0.81_rk)
                correct=correct .and. patch%is_valid()
                if (.not.patch%err%ok) cycle
                knots=patch%get_knot(dir)
                correct=correct .and. all(patch%get_degree()==degree) .and. &
                    all(knots(:degree(dir)+1)==0.13_rk) .and. all(knots(size(knots)-degree(dir):)==0.81_rk) &
                    .and. all(patch%get_knot(3-dir)==surface%get_knot(3-dir)) &
                    .and. .not.patch%get_parameter_wrapping(dir) .and. patch%get_parameter_wrapping(3-dir) &
                    .and. size(patch%get_Xg())==0 .and. size(patch%get_elem())==0
                do p=1,size(samples)
                    xi(dir)=samples(p)
                    xi(3-dir)=0.37_rk
                    correct=correct .and. maxval(abs(patch%cmp_Xg(xi)-surface%cmp_Xg(xi)))<1.0e-12_rk
                    call surface%derivative_order(xi,[1,1],basis)
                    call patch%derivative_order(xi,[1,1],restricted_basis)
                    correct=correct .and. maxval(abs(matmul(restricted_basis,patch%get_Xc())-matmul(basis,controls)))<1.0e-10_rk
                end do
                call surface%split(dir,0.53_rk,left,right)
                correct=correct .and. left%is_valid() .and. right%is_valid()
                if (.not.left%err%ok .or. .not.right%err%ok) cycle
                do p=1,3
                    xi(dir)=0.17_rk+0.36_rk*(p-1)
                    xi(3-dir)=0.37_rk
                    if (p<=2) correct=correct .and. maxval(abs(left%cmp_Xg(xi)-surface%cmp_Xg(xi)))<1.0e-12_rk
                    if (p>=2) correct=correct .and. maxval(abs(right%cmp_Xg(xi)-surface%cmp_Xg(xi)))<1.0e-12_rk
                end do
                right_controls=right%get_Xc()
                call left%modify_Xc(left%get_Xc()+1.0_rk)
                call patch%modify_Xc(patch%get_Xc()+2.0_rk)
                correct=correct .and. all(right%get_Xc()==right_controls)
            end do
            correct=correct .and. surface%err%ok .and. all(surface%get_Xc()==controls) &
                .and. all(surface%get_Xg()==points) .and. all(surface%get_Xt(1)==parameters1) &
                .and. all(surface%get_Xt(2)==parameters2) .and. all(surface%get_ng()==[4,3]) .and. size(surface%get_elem())>0
            if (model==2) correct=correct .and. all(surface%get_Wc()==weights)
        end do
        call ut%test(ti)%check(name="surface restriction and splitting preserve exact tensor geometry and independent state", &
            res=correct,expected=.true.,msg="Both directions must retain parameters, rational derivatives and the untouched source caches.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0276


    subroutine forcad_nurbs_surface_0277(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, patch, left, right, missing
        real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: line(4), xi(2), expected_left, expected_right, invalid(2,4), cuts(3)
        real(rk), allocatable :: controls(:,:), knot(:), points(:,:)
        integer :: p,dir,i,j,node,nc(2),degree(2),normal,transverse
        logical :: correct

        correct=.true.
        do p=0,1
            line=[0.0_rk,1.0_rk,10.0_rk,12.0_rk]
            knot=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk]
            if (p==0) then
                line(:2)=[2.0_rk,7.0_rk]
                knot=[0.0_rk,0.5_rk,1.0_rk]
            end if
            do dir=1,2
                degree=1
                degree(dir)=p
                nc=2
                nc(dir)=2+2*p
                if (allocated(controls)) deallocate(controls)
                allocate(controls(product(nc),1))
                do j=1,nc(2)
                    do i=1,nc(1)
                        node=i+nc(1)*(j-1)
                        normal=merge(i,j,dir==1)
                        transverse=merge(j,i,dir==1)
                        controls(node,1)=line(normal)+100*(transverse-1)
                    end do
                end do
                if (dir==1) then
                    call surface%set(knot1=knot,knot2=linear,Xc=controls,degree=degree)
                else
                    call surface%set(knot1=linear,knot2=knot,Xc=controls,degree=degree)
                end if
                call surface%split(dir,0.5_rk,left,right)
                correct=correct .and. left%is_valid() .and. right%is_valid()
                if (.not.left%err%ok .or. .not.right%err%ok) cycle
                xi(dir)=0.5_rk
                xi(3-dir)=0.25_rk
                expected_left=merge(2.0_rk,1.0_rk,p==0)+25
                expected_right=merge(7.0_rk,10.0_rk,p==0)+25
                correct=correct .and. maxval(abs(left%cmp_Xg(xi)-expected_left))<1.0e-12_rk &
                    .and. maxval(abs(right%cmp_Xg(xi)-expected_right))<1.0e-12_rk
                patch=surface%restrict(dir,0.0_rk,1.0_rk)
                correct=correct .and. patch%is_valid()
                if (.not.patch%err%ok) cycle
                xi(dir)=1.0_rk
                correct=correct .and. maxval(abs(patch%cmp_Xg(xi)-line(nc(dir))-25))<1.0e-12_rk
                if (p==0) then
                    patch=surface%restrict(dir,0.25_rk,0.75_rk)
                    correct=correct .and. patch%is_valid()
                    xi(dir)=0.25_rk
                    correct=correct .and. maxval(abs(patch%cmp_Xg(xi)-27.0_rk))<1.0e-12_rk
                    xi(dir)=0.75_rk
                    correct=correct .and. maxval(abs(patch%cmp_Xg(xi)-32.0_rk))<1.0e-12_rk
                end if
            end do
        end do
        call surface%create(res1=3,res2=2)
        points=surface%get_Xg()
        invalid(:,1)=[-0.1_rk,0.8_rk]
        invalid(:,2)=[0.8_rk,0.2_rk]
        invalid(:,3)=[0.5_rk,0.5_rk]
        invalid(:,4)=[0.0_rk,ieee_value(0.0_rk,ieee_quiet_nan)]
        do i=1,size(invalid,2)
            patch=surface%restrict(1,invalid(1,i),invalid(2,i))
            correct=correct .and. .not.patch%err%ok .and. surface%err%ok
        end do
        cuts=[0.0_rk,1.0_rk,ieee_value(0.0_rk,ieee_quiet_nan)]
        do i=1,size(cuts)
            call surface%split(1,cuts(i),left,right)
            correct=correct .and. .not.left%err%ok .and. .not.right%err%ok .and. surface%err%ok
            call left%err%reset()
            call right%err%reset()
            correct=correct .and. size(left%get_Xc())==0 .and. size(right%get_Xc())==0
        end do
        patch=surface%restrict(0,0.0_rk,0.5_rk)
        correct=correct .and. .not.patch%err%ok
        patch=missing%restrict(1,0.0_rk,0.5_rk)
        correct=correct .and. .not.patch%err%ok .and. missing%err%ok
        correct=correct .and. all(surface%get_Xc()==controls) .and. all(surface%get_Xg()==points)
        call surface%err%set(code=100,severity=1,category="restrict_test",message="Retain this source diagnostic.", &
            location="split",suggestion="Reset the source diagnostic before extraction.")
        call surface%split(1,0.5_rk,left,right)
        correct=correct .and. .not.left%err%ok .and. .not.right%err%ok .and. .not.surface%err%ok
        call surface%err%reset()
        call ut%test(ti)%check(name="surface splitting preserves discontinuous and degree-zero traces and rejects invalid intervals", &
            res=correct,expected=.true.,msg="Endpoints use one-sided traces; invalid split outputs must both be empty without source edits.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0277


    subroutine forcad_nurbs_surface_0278(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, reversed, mapped, roundtrip
        real(rk), parameter :: knot1(8)=[-2.0_rk,-1.0_rk,0.0_rk,0.25_rk,0.25_rk,1.0_rk,2.0_rk,3.0_rk]
        real(rk), parameter :: knot2(5)=[-1.0_rk,0.0_rk,0.5_rk,1.0_rk,2.0_rk]
        integer, parameter :: degree(2)=[2,1], orders(2,3)=reshape([1,1,2,1,1,2],[2,3])
        real(rk) :: controls(15,3), weights(15), active_weights(15), xi(2), source_xi(2), mapped_xi(2)
        real(rk), allocatable :: basis(:), transformed_basis(:), knots(:), points(:,:), parameters1(:), parameters2(:)
        integer :: i,j,node,dir,model,k,order(15)
        logical :: correct

        do j=1,3
            do i=1,5
                node=i+5*(j-1)
                controls(node,:)=[i+0.2_rk*j,j+0.1_rk*i,0.1_rk*i*j]
                weights(node)=1.0_rk+0.07_rk*i+0.11_rk*j
            end do
        end do
        correct=.true.
        do model=1,4
            call surface%set(knot1=knot1,knot2=knot2,Xc=controls,degree=degree)
            active_weights=weights
            if (model==3) active_weights=1.3_rk
            if (model==4) active_weights=[(2.0_rk+4*epsilon(1.0_rk)*mod(i,3),i=1,15)]
            if (model>1) call surface%modify_Wc(active_weights)
            call surface%create(res1=4,res2=3)
            points=surface%get_Xg()
            parameters1=surface%get_Xt(1)
            parameters2=surface%get_Xt(2)
            call surface%cmp_nc()
            call surface%cmp_degree()
            do dir=1,2
                reversed=surface%reverse(dir)
                mapped=surface%reparameterize(dir,-3.0_rk,5.0_rk)
                correct=correct .and. reversed%is_valid() .and. mapped%is_valid()
                if (.not.reversed%err%ok .or. .not.mapped%err%ok) cycle
                if (dir==1) then
                    order=[5,4,3,2,1, 10,9,8,7,6, 15,14,13,12,11]
                else
                    order=[11,12,13,14,15, 6,7,8,9,10, 1,2,3,4,5]
                end if
                knots=surface%get_knot(dir)
                correct=correct .and. all(reversed%get_Xc()==controls(order,:)) .and. all(mapped%get_Xc()==controls) &
                    .and. all(reversed%get_knot(dir)==1.0_rk-knots(size(knots):1:-1)) &
                    .and. all(mapped%get_knot(dir)==-3.0_rk+8*knots) .and. all(mapped%get_degree()==degree) &
                    .and. all(mapped%get_nc()==[5,3]) .and. all(mapped%get_ng()==0) .and. size(reversed%get_Xg())==0
                if (model>1) then
                    correct=correct .and. all(reversed%get_Wc()==active_weights(order)) .and. all(mapped%get_Wc()==active_weights)
                else
                    correct=correct .and. size(reversed%get_Wc())==0 .and. size(mapped%get_Wc())==0
                end if
                xi=[0.37_rk,0.63_rk]
                source_xi=xi
                source_xi(dir)=1-xi(dir)
                mapped_xi=xi
                mapped_xi(dir)=-3+8*xi(dir)
                correct=correct .and. maxval(abs(reversed%cmp_Xg(xi)-surface%cmp_Xg(source_xi)))<1.0e-12_rk &
                    .and. maxval(abs(mapped%cmp_Xg(mapped_xi)-surface%cmp_Xg(xi)))<1.0e-12_rk
                do k=1,size(orders,2)
                    call reversed%derivative_order(xi,orders(:,k),transformed_basis)
                    call surface%derivative_order(source_xi,orders(:,k),basis)
                    correct=correct .and. maxval(abs(matmul(transformed_basis,reversed%get_Xc())- &
                        (-1)**orders(dir,k)*matmul(basis,controls)))<2.0e-10_rk
                    call mapped%derivative_order(mapped_xi,orders(:,k),transformed_basis)
                    call surface%derivative_order(xi,orders(:,k),basis)
                    correct=correct .and. maxval(abs(matmul(transformed_basis,mapped%get_Xc())- &
                        8.0_rk**(-orders(dir,k))*matmul(basis,controls)))<2.0e-10_rk
                end do
                do k=0,1
                    xi(dir)=real(k,rk)
                    source_xi=xi
                    source_xi(dir)=1-xi(dir)
                    correct=correct .and. maxval(abs(reversed%cmp_Xg(xi)-surface%cmp_Xg(source_xi)))<1.0e-12_rk
                end do
                roundtrip=reversed%reverse(dir)
                correct=correct .and. all(roundtrip%get_Xc()==controls) .and. all(roundtrip%get_knot(dir)==knots)
                roundtrip=mapped%reparameterize(dir,0.0_rk,1.0_rk)
                correct=correct .and. all(roundtrip%get_knot(dir)==knots)
                call reversed%modify_Xc(reversed%get_Xc()+1.0_rk)
            end do
            correct=correct .and. surface%err%ok .and. all(surface%get_Xc()==controls) .and. all(surface%get_Xg()==points) &
                .and. all(surface%get_Xt(1)==parameters1) .and. all(surface%get_Xt(2)==parameters2) &
                .and. all(surface%get_degree()==degree) .and. all(surface%get_nc()==[5,3])
        end do
        call ut%test(ti)%check(name="surface parameter maps preserve full knots, exact weights and mixed derivative transformations", &
            res=correct,expected=.true.,msg="Reversal and affine scaling must preserve rational geometry and leave source samples untouched.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0278


    subroutine forcad_nurbs_surface_0279(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, reversed, mapped, missing
        real(rk), parameter :: knot(9)=[-2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.8_rk]
        real(rk), parameter :: ring(6)=[1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk]
        real(rk), parameter :: line_weights(6)=[1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]
        real(rk) :: controls(36,3), weights(36), xi(2), source_xi(2), mapped_xi(2), bad(2,3), data(2,2)
        real(rk), allocatable :: points(:,:)
        integer :: i,j,node,dir
        logical :: correct

        do j=1,6
            do i=1,6
                node=i+6*(j-1)
                controls(node,:)=[ring(i),ring(j),0.1_rk*ring(i)*ring(j)]
                weights(node)=line_weights(i)*line_weights(j)
            end do
        end do
        call surface%set(knot1=knot,knot2=knot,Xc=controls,Wc=weights,degree=[2,2],wrap_parameters=[.true.,.true.])
        call surface%create(res1=4,res2=3)
        points=surface%get_Xg()
        correct=.true.
        do dir=1,2
            reversed=surface%reverse(dir)
            mapped=surface%reparameterize(dir,-2.0_rk,6.0_rk)
            correct=correct .and. reversed%is_valid() .and. mapped%is_valid() &
                .and. reversed%get_parameter_wrapping(dir) .and. mapped%get_parameter_wrapping(dir) &
                .and. reversed%get_parameter_topology(dir)=="periodic" .and. mapped%get_parameter_topology(dir)=="periodic"
            if (.not.reversed%err%ok .or. .not.mapped%err%ok) cycle
            xi=[0.73_rk,1.1_rk]
            source_xi=xi
            source_xi(dir)=4-xi(dir)
            mapped_xi=xi
            mapped_xi(dir)=-2+2*xi(dir)+8
            xi(dir)=xi(dir)+4
            correct=correct .and. maxval(abs(reversed%cmp_Xg(xi)-surface%cmp_Xg(source_xi)))<1.0e-12_rk
            xi(dir)=xi(dir)-4
            correct=correct .and. maxval(abs(mapped%cmp_Xg(mapped_xi)-surface%cmp_Xg(xi)))<1.0e-12_rk
        end do
        correct=correct .and. all(surface%get_Xc()==controls) .and. all(surface%get_Xg()==points)
        call surface%set(knot1=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk], &
            knot2=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=[1,1], &
            Xc=reshape([0.0_rk,1.0_rk,10.0_rk,12.0_rk,100.0_rk,101.0_rk,110.0_rk,112.0_rk],[8,1]))
        reversed=surface%reverse(1)
        correct=correct .and. maxval(abs(reversed%cmp_Xg([0.5_rk,0.25_rk])-26.0_rk))<1.0e-12_rk
        reversed=surface%reverse(0)
        correct=correct .and. .not.reversed%err%ok .and. surface%err%ok
        mapped=missing%reparameterize(1,0.0_rk,1.0_rk)
        correct=correct .and. .not.mapped%err%ok .and. missing%err%ok
        bad(:,1)=[1.0_rk,0.0_rk]
        bad(:,2)=[0.0_rk,0.0_rk]
        bad(:,3)=[ieee_value(0.0_rk,ieee_quiet_nan),1.0_rk]
        do i=1,size(bad,2)
            mapped=surface%reparameterize(1,bad(1,i),bad(2,i))
            correct=correct .and. .not.mapped%err%ok .and. surface%err%ok
        end do
        mapped=surface%reparameterize(1,1.0_rk,nearest(1.0_rk,1.0_rk))
        correct=correct .and. .not.mapped%err%ok
        call mapped%err%reset()
        correct=correct .and. size(mapped%get_Xc())==0
        call surface%set(knot1=[-2.0_rk,-1.0_rk,0.0_rk,0.5_rk,1.0_rk,2.0_rk,3.0_rk], &
            knot2=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],Xc=surface%get_Xc(),degree=[2,1])
        mapped=surface%reparameterize(1,0.75_rk*huge(1.0_rk),huge(1.0_rk))
        correct=correct .and. .not.mapped%err%ok .and. surface%err%ok
        call surface%create(res1=3,res2=2)
        points=surface%get_Xg()
        data(:,1)=[0.0_rk,1.0_rk]
        data(:,2)=[0.0_rk,ieee_value(0.0_rk,ieee_quiet_nan)]
        call surface%put_to_nurbs(data)
        correct=correct .and. .not.surface%err%ok
        call surface%err%reset()
        correct=correct .and. all(surface%get_Xg()==points)
        call surface%err%set(code=100,severity=1,category="parameter_test",message="Retain this source diagnostic.", &
            location="reverse",suggestion="Reset the source diagnostic before parameter mapping.")
        reversed=surface%reverse(1)
        mapped=surface%reparameterize(1,0.0_rk,1.0_rk)
        correct=correct .and. .not.reversed%err%ok .and. .not.mapped%err%ok .and. .not.surface%err%ok
        call ut%test(ti)%check(name="surface parameter maps retain periodic traces and reject numerical loss atomically", &
            res=correct,expected=.true.,msg="Wrapping, discontinuities, invalid intervals and failed affine samples must remain consistent.", &
            group="forcad_nurbs_surface")
        ti=ti+1

        ! The u axis has two independent linear segments and v has periodic quadratic control layers.
        do j=1,6
            do i=1,4
                node=i+4*(j-1)
                controls(node,:)=[real(i,rk),ring(j),ring(j)*i]
                weights(node)=(1.0_rk+0.1_rk*i)*line_weights(j)
            end do
        end do
        call surface%err%reset()
        call surface%set(knot1=[-2.0_rk,-2.0_rk,1.0_rk,1.0_rk,3.0_rk,3.0_rk],knot2=knot, &
            Xc=controls(:24,:),Wc=weights(:24),degree=[1,2],wrap_parameters=[.false.,.true.])
        call surface%create(res1=4,res2=3)
        points=surface%get_Xg()
        mapped=surface%reparameterize(axes=[2,-1])
        correct=mapped%is_valid()
        if (correct) then
            correct=all(mapped%get_degree()==[2,1]) .and. all(mapped%get_nc()==[6,4]) .and. &
                mapped%get_parameter_topology(1)=="periodic" .and. mapped%get_parameter_wrapping(1) .and. &
                .not.mapped%get_parameter_wrapping(2) .and. size(mapped%get_Xg())==0 .and. all(mapped%get_knot(1)==knot)
            ! The reflected discontinuity is at -2+3-1=0; v=4.73 wraps to 0.73.
            do i=-1,1,2
                correct=correct .and. maxval(abs(mapped%cmp_Xg([4.73_rk,0.0_rk],side=[0,i]) &
                    -surface%cmp_Xg([1.0_rk,0.73_rk],side=[-i,0])))<2.0e-12_rk
            end do
            call mapped%modify_Xc(99.0_rk,num=1,dir=1)
            correct=correct .and. all(surface%get_Xg()==points) .and. all(surface%get_Xc()==controls(:24,:))
        end if
        mapped=surface%reparameterize(axes=[-1,1])
        correct=correct .and. .not.mapped%err%ok .and. surface%is_valid()
        ! The second axis cannot be reflected without merging two distinct knots near one.
        call surface%set(knot1=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],knot2=[0.0_rk,0.0_rk,2.0_rk**(-56),1.0_rk,1.0_rk], &
            Xc=controls(:6,:),degree=[1,1])
        mapped=surface%reparameterize(axes=[2,1])
        correct=correct .and. mapped%is_valid()
        mapped=surface%reparameterize(axes=[-2,1])
        correct=correct .and. .not.mapped%err%ok .and. surface%is_valid()
        call mapped%err%reset()
        correct=correct .and. size(mapped%get_Xc())==0 .and. size(mapped%get_knot(1))==0 .and. size(mapped%get_knot(2))==0
        call ut%test(ti)%check(name="Surface axes carry the periodic direction and exchange one-sided traces at a reflected break", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0279


    subroutine forcad_nurbs_surface_0280(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(debug) :: err
        real(rk), parameter :: controls(6,3)=reshape([0.0_rk,0.5_rk,1.0_rk,0.0_rk,0.5_rk,1.0_rk, &
            0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk],[6,3])
        real(rk), parameter :: query(3)=[1.0e-6_rk,0.0_rk,0.5_rk]
        real(rk) :: parameter(2), point(3), expected
        logical :: correct

        call surface%set(nc=[3,2],Xc=controls)
        expected=(0.5e-6_rk)**(1.0_rk/3)
        call surface%nearest_point2(query,1.0e-12_rk,80,parameter,point,initial_Xt=[0.0_rk,0.0_rk],err=err)
        correct=err%ok .and. surface%err%ok .and. maxval(abs(parameter-[expected,0.0_rk]))<1.0e-8_rk
        correct=correct .and. maxval(abs(point-surface%cmp_Xg(parameter)))<1.0e-13_rk
        call surface%nearest_point2(query,1.0e-12_rk,80,parameter,point,err=err)
        correct=correct .and. err%ok .and. maxval(abs(parameter-[expected,0.0_rk]))<1.0e-8_rk
        call ut%test(ti)%check(name="surface projection escapes a singular objective Hessian on a regular parabola", &
            res=correct,expected=.true.,msg="A singular distance Hessian must not reject a full-rank surface with a feasible descent direction.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0280


    subroutine forcad_nurbs_surface_0281(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: source, surface
        type(debug) :: err
        real(rk), parameter :: controls(4,4)=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[4,4])
        real(rk), parameter :: weights(4)=[1.0_rk,2.0_rk,3.0_rk,6.0_rk], scales(4)=[1.0e-150_rk,1.0e-3_rk,1.0_rk,1.0e150_rk]
        real(rk) :: parameter(2), point(4), target(4), query(4), scale_
        real(rk), allocatable :: points(:,:), parameters1(:), parameters2(:)
        integer :: i
        logical :: correct

        correct=.true.
        do i=1,size(scales)
            scale_=scales(i)
            call source%set(nc=[2,2],Xc=scale_*controls,Wc=weights)
            surface=source%reparameterize(1,-2.0_rk,6.0_rk)
            call surface%create(res1=3,res2=4)
            points=surface%get_Xg()
            parameters1=surface%get_Xt(1)
            parameters2=surface%get_Xt(2)
            target=surface%cmp_Xg([0.48_rk,0.67_rk])
            query=target+scale_*[0.0_rk,0.0_rk,0.4_rk,-0.3_rk]
            call surface%nearest_point2(query,1.0e-12_rk,60,parameter,point,initial_Xt=[-1.5_rk,0.1_rk],err=err)
            correct=correct .and. err%ok .and. maxval(abs(parameter-[0.48_rk,0.67_rk]))<1.0e-9_rk &
                .and. maxval(abs(point/scale_-target/scale_))<1.0e-10_rk
            call surface%nearest_point2(scale_*[-0.2_rk,0.5_rk,0.4_rk,-0.3_rk],1.0e-12_rk,60,parameter,point, &
                initial_Xt=[0.0_rk,0.9_rk],err=err)
            correct=correct .and. err%ok .and. maxval(abs(parameter-[-2.0_rk,0.25_rk]))<1.0e-9_rk &
                .and. maxval(abs(point/scale_-[0.0_rk,0.5_rk,0.0_rk,0.0_rk]))<1.0e-10_rk
            call surface%err%set(code=100,severity=1,category="projection_test",message="Retain this source diagnostic.", &
                location="nearest_point2",suggestion="Use a caller-owned diagnostic for this projection.")
            call surface%nearest_point2(query,1.0e-12_rk,60,parameter,point,initial_Xt=[0.0_rk,0.5_rk],err=err)
            correct=correct .and. err%ok .and. .not.surface%err%ok &
                .and. maxval(abs(parameter-[0.48_rk,0.67_rk]))<1.0e-9_rk
            call surface%err%reset()
            correct=correct .and. all(surface%get_Xg()==points) .and. all(surface%get_Xt(1)==parameters1) &
                .and. all(surface%get_Xt(2)==parameters2) .and. all(surface%get_ng()==[3,4]) &
                .and. all(surface%get_Xc()==scale_*controls) .and. all(surface%get_Wc()==weights)
        end do
        call ut%test(ti)%check(name="surface projection supports rational boundaries, warm starts and caller-owned diagnostics across scales", &
            res=correct,expected=.true.,msg="Normalized parameter solves must preserve four-coordinate rational geometry and source caches.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0281


    subroutine forcad_nurbs_surface_0282(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, samples, missing
        type(debug) :: err
        real(rk), parameter :: scales(2)=[1.0e200_rk,1.0e-200_rk]
        real(rk) :: parameter(2), point(3), wrong_point(2), sample_point(2), scale_, initial(2)
        integer :: i,id
        logical :: correct

        call surface%set_tetragon([1.0_rk,1.0_rk],[2,2])
        call missing%nearest_point2([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,point,err=err)
        correct=.not.err%ok .and. missing%err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        call surface%nearest_point2([0.3_rk],1.0e-12_rk,10,parameter,point,err=err)
        correct=correct .and. .not.err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        call surface%nearest_point2([0.3_rk,0.7_rk,ieee_value(0.0_rk,ieee_quiet_nan)],1.0e-12_rk,10,parameter,point,err=err)
        correct=correct .and. .not.err%ok .and. all(point==0.0_rk)
        call surface%nearest_point2([0.3_rk,0.7_rk,0.2_rk],-1.0_rk,10,parameter,point,err=err)
        correct=correct .and. .not.err%ok .and. surface%err%ok
        call surface%nearest_point2([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,-1,parameter,point,err=err)
        correct=correct .and. .not.err%ok .and. surface%err%ok
        call surface%nearest_point2([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,wrong_point,err=err)
        correct=correct .and. .not.err%ok .and. all(wrong_point==0.0_rk)
        call surface%nearest_point2([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,point,initial_Xt=[0.5_rk],err=err)
        correct=correct .and. .not.err%ok
        do i=1,2
            initial=[1.1_rk,0.5_rk]
            if (i==2) initial(1)=ieee_value(0.0_rk,ieee_quiet_nan)
            call surface%nearest_point2([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,point,initial_Xt=initial,err=err)
            correct=correct .and. .not.err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        end do
        call surface%nearest_point2([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,0,parameter,point, &
            initial_Xt=[0.1_rk,0.2_rk],err=err)
        correct=correct .and. .not.err%ok .and. all(parameter==[0.1_rk,0.2_rk]) &
            .and. maxval(abs(point-surface%cmp_Xg(parameter)))<1.0e-13_rk
        call surface%err%set(code=100,severity=1,category="projection_test",message="Retain this source diagnostic.", &
            location="nearest_point2",suggestion="Reset before projection or provide a caller-owned diagnostic.")
        call surface%nearest_point2([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,point)
        correct=correct .and. .not.surface%err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        call surface%err%reset()
        ! Query-relative control differences must not erase a small regular tangent.
        call surface%set(nc=[2,2],Xc=reshape([0.0_rk,1.0e-20_rk,0.0_rk,1.0e-20_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[4,3]))
        call surface%nearest_point2([1.0_rk,0.0_rk,0.0_rk],1.0e-12_rk,10,parameter,point, &
            initial_Xt=[0.0_rk,0.0_rk],err=err)
        correct=correct .and. err%ok .and. maxval(abs(parameter-[1.0_rk,0.0_rk]))<1.0e-12_rk &
            .and. maxval(abs(point/[1.0e-20_rk,1.0_rk,1.0_rk]-[1.0_rk,0.0_rk,0.0_rk]))<1.0e-12_rk
        do i=1,size(scales)
            scale_=scales(i)
            call samples%set(nc=[2,2],Xc=reshape([-scale_,scale_,-scale_,scale_],[4,1]))
            call samples%create(Xt=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk],[2,2]))
            call samples%nearest_point([0.9_rk*scale_,99.0_rk],sample_point,parameter,id)
            correct=correct .and. id==2 .and. all(parameter==[1.0_rk,0.0_rk]) &
                .and. sample_point(1)==scale_ .and. sample_point(2)==0.0_rk
            call samples%nearest_point([0.0_rk,99.0_rk],sample_point,parameter,id)
            correct=correct .and. id==1
            call samples%nearest_point([ieee_value(0.0_rk,ieee_quiet_nan),0.0_rk],sample_point,parameter,id)
            correct=correct .and. id==0 .and. all(sample_point==0.0_rk) .and. all(parameter==0.0_rk)
        end do
        call samples%err%set(code=100,severity=1,category="projection_test",message="Retain this source diagnostic.", &
            location="nearest_point",suggestion="Reset before cached sample queries.")
        call samples%nearest_point([0.0_rk,0.0_rk],sample_point,parameter,id)
        correct=correct .and. id==0 .and. all(sample_point==0.0_rk) .and. all(parameter==0.0_rk)
        call missing%nearest_point([0.0_rk,0.0_rk],sample_point,parameter,id)
        correct=correct .and. id==0 .and. all(sample_point==0.0_rk)
        call samples%err%reset()
        call samples%nearest_point([real(rk)::],nearest_Xt=parameter,id=id)
        correct=correct .and. id==0 .and. all(parameter==0.0_rk)
        call ut%test(ti)%check(name="surface nearest queries validate inputs and preserve candidates and distance ordering", &
            res=correct,expected=.true.,msg="Bad input must clear outputs; scaled distances, padding, ties and zero-iteration candidates must remain defined.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0282


    subroutine forcad_nurbs_surface_0283(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: source, coarse
        real(rk), parameter :: delta=0.125_rk
        real(rk) :: knots(5,2), controls(6,2), weights(6), xi(2), points(9,2), gauge, bound, observed
        real(rk), allocatable :: cached(:,:)
        integer :: nc(2), index_(2)
        integer, allocatable :: removed(:)
        integer :: d, model, i, j, node, sample, other
        logical :: correct

        correct=.true.
        do d=1,2
            do model=1,3
                nc=2
                nc(d)=3
                do i=1,2
                    knots(:,i)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
                end do
                knots(:,d)=[0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk]
                gauge=1.0_rk
                if(model==1) gauge=1.0e-200_rk
                if(model==2) gauge=1.0e200_rk
                other=3-d
                do j=1,nc(2)
                    do i=1,nc(1)
                        node=i+nc(1)*(j-1)
                        index_=[i,j]
                        controls(node,:)=[merge(delta,0.0_rk,index_(d)==2),delta*real(index_(other)-1,rk)]
                        weights(node)=gauge
                        if(model<3 .and. index_(d)==2) weights(node)=2.0_rk*gauge
                    end do
                end do
                call source%set(knot1=knots(1:nc(1)+2,1),knot2=knots(1:nc(2)+2,2),Xc=controls,Wc=weights,degree=[1,1])
                call source%create(res1=3,res2=2)
                cached=source%get_Xg()
                do sample=1,9
                    xi=[0.37_rk,0.63_rk]
                    xi(d)=real(sample-1,rk)/8.0_rk
                    points(sample,:)=source%cmp_Xg(xi)
                end do
                coarse=source
                call coarse%remove_knots(d,[0.5_rk],[1],removed,tol=delta/2.0_rk,error_bound=bound)
                correct=correct .and. coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk &
                    .and. all(coarse%get_Xc()==controls) .and. all(coarse%get_Xg()==cached)
                call coarse%remove_knots(d,[0.5_rk],[1],removed,tol=4.0_rk*delta,error_bound=bound)
                correct=correct .and. coarse%err%ok .and. all(removed==1) .and. all(coarse%get_nc()==2)
                if(coarse%err%ok .and. all(coarse%get_nc()==2)) then
                    observed=0.0_rk
                    do sample=1,9
                        xi=[0.37_rk,0.63_rk]
                        xi(d)=real(sample-1,rk)/8.0_rk
                        observed=max(observed,norm2(points(sample,:)-coarse%cmp_Xg(xi)))
                    end do
                    correct=correct .and. abs(observed-delta)<1.0e-12_rk .and. observed<=bound+1.0e-12_rk &
                        .and. bound<=4.0_rk*delta .and. size(coarse%get_Xg())==0
                end if
                coarse=source
                call coarse%remove_knots(d,[0.5_rk],[1],removed,tol=-1.0_rk,error_bound=bound)
                correct=correct .and. .not.coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk
                call coarse%err%reset()
                correct=correct .and. all(coarse%get_Xc()==controls) .and. all(coarse%get_Xg()==cached) &
                    .and. source%err%ok .and. all(source%get_Xg()==cached)
            end do
        end do
        call ut%test(ti)%check(name="surface physical knot removal covers every direction, polynomial nets and rational weight gauges", &
            res=correct,expected=.true.,msg="The Euclidean error of a separable rational kink is delta in every tensor direction.", &
            group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0283


    subroutine forcad_nurbs_surface_0284(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: source, piece
        type(nurbs_surface), allocatable :: pieces(:)
        type(debug) :: err
        real(rk), parameter :: knot1(7)=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(5)=[0.0_rk,0.0_rk,0.3_rk,1.0_rk,1.0_rk]
        integer, parameter :: orders(2,3)=reshape([0,0,1,1,2,1],[2,3])
        real(rk) :: controls(12,3), weights(12), gauge, homogeneous(12,4), xi(2), t(2), h(2)
        real(rk) :: quadratic(3,3), expected_C(6,6), b1(3), b2(2), bernstein(6)
        real(rk), allocatable :: C(:,:), bounds(:,:), cached(:,:), parameters1(:), parameters2(:)
        real(rk), allocatable :: expected(:,:), actual(:,:), values(:), piece_values(:), piece_weights(:), piece_controls(:,:)
        real(rk), allocatable :: independent(:,:)
        integer, allocatable :: ids(:), elements(:,:), display(:,:)
        integer :: i,j,node,model,ie,e1,e2,a,b,d,order_index,expected_ids(6)
        logical :: correct

        do j=1,3
            do i=1,4
                node=i+4*(j-1)
                controls(node,:)=[i+0.2_rk*j,j-0.1_rk*i,0.3_rk*i*j]
            end do
        end do
        correct=.true.
        do model=1,4
            call source%set(knot1=knot1,knot2=knot2,Xc=controls,degree=[2,1])
            gauge=1.0_rk
            weights=1.3_rk
            if (model==3) gauge=1.0e-200_rk
            if (model==4) gauge=1.0e200_rk
            if (model>=3) weights=gauge*[(1.0_rk+0.07_rk*i,i=1,12)]
            if (model>1) call source%modify_Wc(weights)
            call source%create(res1=4,res2=3)
            call source%set_elem(source%cmp_elem())
            cached=source%get_Xg()
            parameters1=source%get_Xt(1)
            parameters2=source%get_Xt(2)
            elements=source%get_elem()
            display=source%get_elem_Xg_vis()
            call source%bezier(pieces,err=err)
            correct=correct .and. err%ok .and. size(pieces)==4
            if (.not.err%ok .or. size(pieces)/=4) cycle
            do ie=1,size(pieces)
                e1=mod(ie-1,2)+1
                e2=(ie-1)/2+1
                call source%bezier(ie,piece,C=C,ids=ids,bounds=bounds,err=err)
                correct=correct .and. err%ok .and. piece%is_valid() .and. pieces(ie)%is_valid()
                if (.not.err%ok) cycle
                quadratic=0.0_rk
                quadratic(2,2)=1.0_rk
                if (e1==1) then
                    quadratic(1,1)=1.0_rk
                    quadratic(2,3)=0.5_rk
                    quadratic(3,3)=0.5_rk
                else
                    quadratic(1,1)=0.5_rk
                    quadratic(2,1)=0.5_rk
                    quadratic(3,3)=1.0_rk
                end if
                expected_C=0.0_rk
                do j=1,2
                    expected_C(3*j-2:3*j,3*j-2:3*j)=quadratic
                    do i=1,3
                        expected_ids(i+3*(j-1))=e1+i-1+4*(e2+j-2)
                    end do
                end do
                correct=correct .and. all(shape(C)==[6,6]) .and. all(shape(bounds)==[2,2]) &
                    .and. maxval(abs(C-expected_C))<1.0e-13_rk .and. all(ids==expected_ids) &
                    .and. all(ids==elements(ie,:)) .and. all(piece%get_degree()==[2,1]) &
                    .and. all(piece%get_nc()==[3,2]) .and. all(piece%get_ng()==0) .and. size(piece%get_Xg())==0 &
                    .and. .not.piece%get_parameter_wrapping(1) .and. .not.piece%get_parameter_wrapping(2)
                correct=correct .and. all(bounds(:,1)==[0.5_rk*(e1-1),0.5_rk*e1]) &
                    .and. all(bounds(:,2)==knot2(e2+1:e2+2))
                piece_controls=piece%get_Xc()
                if (model==1) then
                    correct=correct .and. size(piece%get_Wc())==0 &
                        .and. maxval(abs(piece_controls-matmul(transpose(C),controls(ids,:))))<1.0e-12_rk
                else
                    homogeneous(:,4)=weights/maxval(weights)
                    do d=1,3
                        homogeneous(:,d)=controls(:,d)*homogeneous(:,4)
                    end do
                    expected=matmul(transpose(C),homogeneous(ids,:))
                    expected=expected/maxval(expected(:,4))
                    actual=expected
                    piece_weights=piece%get_Wc()
                    if (size(piece_weights)==0) then
                        piece_weights=[(1.0_rk,i=1,6)]
                    else
                        piece_weights=piece_weights/maxval(piece_weights)
                    end if
                    actual(:,4)=piece_weights
                    do d=1,3
                        actual(:,d)=piece_controls(:,d)*piece_weights
                    end do
                    correct=correct .and. maxval(abs(actual-expected))<1.0e-11_rk
                end if
                t=[0.37_rk,0.63_rk]
                h=bounds(2,:)-bounds(1,:)
                xi=bounds(1,:)+t*h
                correct=correct .and. maxval(abs(piece%cmp_Xg(xi)-source%cmp_Xg(xi)))<1.0e-12_rk &
                    .and. maxval(abs(pieces(ie)%cmp_Xg(xi)-source%cmp_Xg(xi)))<1.0e-12_rk
                do order_index=1,3
                    call source%derivative_order(xi,orders(:,order_index),values)
                    call piece%derivative_order(xi,orders(:,order_index),piece_values)
                    correct=correct .and. maxval(abs(matmul(values,controls) &
                        -matmul(piece_values,piece_controls)))<1.0e-9_rk
                    if (model==1) then
                        b1=surface_bezier_test_jet(2,t(1),orders(1,order_index),h(1))
                        b2=surface_bezier_test_jet(1,t(2),orders(2,order_index),h(2))
                        do b=1,2
                            do a=1,3
                                bernstein(a+3*(b-1))=b1(a)*b2(b)
                            end do
                        end do
                        correct=correct .and. maxval(abs(values(ids)-matmul(C,bernstein)))<1.0e-11_rk
                    end if
                end do
            end do
            independent=pieces(2)%get_Xc()
            call pieces(1)%modify_Xc(pieces(1)%get_Xc()+10.0_rk)
            correct=correct .and. all(pieces(2)%get_Xc()==independent) .and. source%err%ok &
                .and. all(source%get_Xc()==controls) .and. all(source%get_Xg()==cached) &
                .and. all(source%get_Xt(1)==parameters1) .and. all(source%get_Xt(2)==parameters2) &
                .and. all(source%get_elem()==elements) .and. all(source%get_elem_Xg_vis()==display)
            if (model>1) correct=correct .and. all(source%get_Wc()==weights)
        end do
        call ut%test(ti)%check(name="surface Bezier extraction reconstructs tensor basis jets and homogeneous geometry", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0284


    subroutine forcad_nurbs_surface_0285(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: source, piece
        type(nurbs_surface), allocatable :: pieces(:)
        real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: knot(:), line(:), controls(:,:), weights(:), bounds(:,:), values(:), piece_values(:)
        integer, allocatable :: ids(:), elements(:,:)
        integer :: model,dir,p,nc(2),degree(2),i,j,node,normal,transverse,ie
        real(rk) :: xi(2)
        logical :: correct, wrapping(2)

        correct=.true.
        do model=1,4
            select case(model)
            case(1)
                p=0
                knot=[0.0_rk,0.5_rk,1.0_rk]
                line=[2.0_rk,7.0_rk]
            case(2)
                p=1
                knot=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk]
                line=[0.0_rk,1.0_rk,10.0_rk,12.0_rk]
            case(3)
                p=2
                knot=[-2.0_rk,-1.0_rk,0.0_rk,0.4_rk,1.0_rk,2.0_rk,3.0_rk]
                line=[0.0_rk,1.0_rk,2.0_rk,4.0_rk]
            case default
                p=2
                knot=[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk]
                line=[1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk]
            end select
            do dir=1,2
                nc=2
                nc(dir)=size(line)
                degree=1
                degree(dir)=p
                wrapping=.false.
                wrapping(dir)=model==4
                if (allocated(controls)) deallocate(controls,weights)
                allocate(controls(product(nc),3),weights(product(nc)))
                do j=1,nc(2)
                    do i=1,nc(1)
                        node=i+nc(1)*(j-1)
                        normal=merge(i,j,dir==1)
                        transverse=merge(j,i,dir==1)
                        controls(node,:)=[line(normal),real(transverse-1,rk),0.1_rk*line(normal)*transverse]
                        weights(node)=1.0_rk+0.1_rk*line(normal)+0.03_rk*transverse
                    end do
                end do
                if (dir==1) then
                    call source%set(knot1=knot,knot2=linear,Xc=controls,Wc=weights,degree=degree,wrap_parameters=wrapping)
                else
                    call source%set(knot1=linear,knot2=knot,Xc=controls,Wc=weights,degree=degree,wrap_parameters=wrapping)
                end if
                if (model==4) correct=correct .and. source%get_parameter_topology(dir)=="periodic"
                elements=source%cmp_elem()
                call source%bezier(pieces)
                correct=correct .and. source%err%ok .and. size(pieces)==size(elements,1)
                do ie=1,size(pieces)
                    call source%bezier(ie,piece,ids=ids,bounds=bounds)
                    correct=correct .and. piece%is_valid()
                    if (.not.piece%err%ok) cycle
                    correct=correct .and. all(piece%get_nc()==degree+1) .and. all(piece%get_degree()==degree) &
                        .and. all(ids==elements(ie,:)) .and. .not.piece%get_parameter_wrapping(1) &
                        .and. .not.piece%get_parameter_wrapping(2)
                    xi=bounds(1,:)+[0.37_rk,0.63_rk]*(bounds(2,:)-bounds(1,:))
                    correct=correct .and. maxval(abs(piece%cmp_Xg(xi)-source%cmp_Xg(xi)))<1.0e-12_rk
                    call source%derivative_order(xi,[1,1],values)
                    call piece%derivative_order(xi,[1,1],piece_values)
                    correct=correct .and. maxval(abs(matmul(values,controls) &
                        -matmul(piece_values,piece%get_Xc())))<1.0e-10_rk
                end do
                if (model<=2 .and. size(pieces)==2) then
                    xi=[0.25_rk,0.25_rk]
                    xi(dir)=0.5_rk
                    values=pieces(1)%cmp_Xg(xi)
                    piece_values=pieces(2)%cmp_Xg(xi)
                    correct=correct .and. abs(values(1)-merge(2.0_rk,1.0_rk,p==0))<1.0e-12_rk &
                        .and. abs(piece_values(1)-merge(7.0_rk,10.0_rk,p==0))<1.0e-12_rk
                end if
            end do
        end do
        call ut%test(ti)%check(name="surface Bezier elements retain literal discontinuous and periodic traces in both directions", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0285


    subroutine forcad_nurbs_surface_0286(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: source, missing, piece
        type(nurbs_surface), allocatable :: pieces(:)
        type(debug) :: err
        real(rk), parameter :: controls(4,2)=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2])
        real(rk), allocatable :: cached(:,:), parameters1(:), parameters2(:), C(:,:), bounds(:,:)
        integer, allocatable :: ids(:), elements(:,:), display(:,:)
        integer :: ie
        logical :: correct

        call source%set(nc=[2,2],Xc=controls,Wc=[1.0_rk,2.0_rk,3.0_rk,4.0_rk])
        call source%create(res1=3,res2=2)
        call source%set_elem(source%cmp_elem())
        cached=source%get_Xg()
        parameters1=source%get_Xt(1)
        parameters2=source%get_Xt(2)
        elements=source%get_elem()
        display=source%get_elem_Xg_vis()
        correct=.true.
        do ie=-1,2
            if (ie==1) cycle
            call source%bezier(ie,piece,C=C,ids=ids,bounds=bounds,err=err)
            correct=correct .and. .not.err%ok .and. .not.piece%err%ok .and. source%err%ok &
                .and. all(shape(C)==[0,0]) .and. size(ids)==0 .and. all(shape(bounds)==[0,0])
        end do
        call missing%bezier(1,piece,C=C,ids=ids,bounds=bounds,err=err)
        correct=correct .and. .not.err%ok .and. missing%err%ok .and. size(C)==0 .and. size(ids)==0
        call missing%bezier(pieces,err=err)
        correct=correct .and. .not.err%ok .and. size(pieces)==0 .and. missing%err%ok
        call source%err%set(code=100,severity=1,category="bezier_test",message="Retain the source diagnostic.", &
            location="bezier",suggestion="Use a private diagnostic to query preserved geometry.")
        call source%bezier(1,piece,C=C,ids=ids,bounds=bounds)
        correct=correct .and. .not.piece%err%ok .and. .not.source%err%ok .and. size(C)==0 .and. size(ids)==0
        call source%bezier(pieces)
        correct=correct .and. size(pieces)==0 .and. .not.source%err%ok
        call source%bezier(1,piece,C=C,ids=ids,bounds=bounds,err=err)
        correct=correct .and. err%ok .and. piece%is_valid() .and. .not.source%err%ok
        call source%bezier(pieces,err=err)
        correct=correct .and. err%ok .and. size(pieces)==1 .and. .not.source%err%ok
        call source%err%reset()
        correct=correct .and. all(source%get_Xc()==controls) .and. all(source%get_Xg()==cached) &
            .and. all(source%get_Wc()==[1.0_rk,2.0_rk,3.0_rk,4.0_rk]) &
            .and. all(source%get_Xt(1)==parameters1) .and. all(source%get_Xt(2)==parameters2) &
            .and. all(source%get_elem()==elements) .and. all(source%get_elem_Xg_vis()==display)
        call source%bezier(1,err=err)
        call ut%test(ti)%check(name="surface Bezier validation clears failed outputs and preserves sampled source state", &
            res=correct.and.err%ok,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0286


    pure function surface_bezier_test_jet(p,t,order,h) result(values)
        integer, intent(in) :: p,order
        real(rk), intent(in) :: t,h
        real(rk) :: values(p+1)

        values=0.0_rk
        select case(p)
        case(0)
            if (order==0) values=1.0_rk
        case(1)
            if (order==0) values=[1.0_rk-t,t]
            if (order==1) values=[-1.0_rk,1.0_rk]/h
        case(2)
            if (order==0) values=[(1.0_rk-t)**2,2.0_rk*t*(1.0_rk-t),t*t]
            if (order==1) values=[-2.0_rk*(1.0_rk-t),2.0_rk-4.0_rk*t,2.0_rk*t]/h
            if (order==2) values=[2.0_rk,-4.0_rk,2.0_rk]/h**2
        case default
            return
        end select
    end function surface_bezier_test_jet


    subroutine forcad_nurbs_surface_0287(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: source, target, coarse
        real(rk) :: controls(9,3), expected(6,3), weights(9), target_weights(6), left(3), right(3)
        real(rk) :: wl,wr,gauge,bound,xi(2)
        real(rk), allocatable :: values(:), target_values(:)
        integer :: dir,other,line,i,node,indices(2),nt(2),reduced,model,order(2)
        logical :: correct

        correct=.true.
        do dir=1,2
            other=3-dir
            nt=3
            nt(dir)=2
            do model=1,3
                gauge=1.0_rk
                if (model==2) gauge=1.0e-200_rk
                if (model==3) gauge=1.0e200_rk
                do line=1,3
                    left=[0.0_rk,0.3_rk*line,0.1_rk*line*line]
                    right=[1.0_rk,0.5_rk+0.2_rk*line,0.3_rk*line]
                    wl=1.0_rk
                    wr=1.0_rk
                    if (model>1) then
                        wl=1+0.1_rk*line
                        wr=2+0.03_rk*line*line
                    end if
                    do i=1,2
                        indices(dir)=i
                        indices(other)=line
                        node=indices(1)+nt(1)*(indices(2)-1)
                        if (i==1) expected(node,:)=left
                        if (i==2) expected(node,:)=right
                        target_weights(node)=gauge*merge(wl,wr,i==1)
                    end do
                    do i=1,3
                        indices(dir)=i
                        indices(other)=line
                        node=indices(1)+3*(indices(2)-1)
                        if (i==1) controls(node,:)=left
                        if (i==2) controls(node,:)=(wl*left+wr*right)/(wl+wr)
                        if (i==3) controls(node,:)=right
                        weights(node)=gauge*(wl+(i-1)*(wr-wl)/2)
                    end do
                end do
                call source%set(nc=[3,3],Xc=controls)
                call target%set(nc=nt,Xc=expected)
                if (model>1) then
                    call source%modify_Wc(weights)
                    call target%modify_Wc(target_weights)
                end if
                coarse=source
                call coarse%reduce_degree(dir,1,1.0e-10_rk,reduced,bound)
                correct=correct .and. coarse%err%ok .and. reduced==1 .and. all(coarse%get_degree()==nt-1) &
                    .and. all(coarse%get_nc()==nt) .and. bound<=1.0e-10_rk
                if (.not.coarse%err%ok .or. reduced/=1) cycle
                correct=correct .and. all(coarse%get_knot(other)==source%get_knot(other))
                xi=[0.37_rk,0.63_rk]
                correct=correct .and. maxval(abs(coarse%cmp_Xg(xi)-target%cmp_Xg(xi)))<1.0e-10_rk
                order=[1,1]
                call coarse%derivative_order(xi,order,values)
                call target%derivative_order(xi,order,target_values)
                correct=correct .and. maxval(abs(matmul(values,coarse%get_Xc()) &
                    -matmul(target_values,expected)))<1.0e-9_rk
            end do
        end do
        call ut%test(ti)%check(name="surface degree reduction recovers independent nonseparable homogeneous targets in both axes", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0287


    subroutine forcad_nurbs_surface_0288(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: source, coarse
        real(rk), parameter :: delta=0.125_rk
        real(rk) :: controls(9,1),weights(9),bound,observed,xi(2)
        real(rk), allocatable :: cached(:,:),parameters(:),knots(:)
        integer, allocatable :: elements(:,:),display(:,:)
        integer :: dir,other,node,indices(2),i,reduced
        logical :: correct

        correct=.true.
        do dir=1,2
            other=3-dir
            controls=0.0_rk
            weights=1.0_rk
            indices=3
            indices(dir)=2
            node=indices(1)+3*(indices(2)-1)
            controls(node,1)=delta
            weights(node)=2.0_rk
            call source%set(nc=[3,3],Xc=controls,Wc=weights)
            call source%create(res1=3,res2=4)
            call source%set_elem(source%cmp_elem())
            cached=source%get_Xg()
            parameters=source%get_Xt(dir)
            knots=source%get_knot(dir)
            elements=source%get_elem()
            display=source%get_elem_Xg_vis()
            coarse=source
            call coarse%reduce_degree(dir,1,delta/16,reduced,bound)
            correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
                .and. all(coarse%get_Xc()==controls) .and. all(coarse%get_Wc()==weights) &
                .and. all(coarse%get_Xg()==cached) .and. all(coarse%get_elem()==elements) &
                .and. all(coarse%get_elem_Xg_vis()==display)
            call coarse%reduce_degree(dir,1,4*delta,reduced,bound)
            correct=correct .and. coarse%err%ok .and. reduced==1 .and. bound<=4*delta
            if (coarse%err%ok .and. reduced==1) then
                observed=0.0_rk
                do i=0,100
                    xi=1.0_rk
                    xi(dir)=real(i,rk)/100
                    observed=max(observed,maxval(abs(coarse%cmp_Xg(xi)-source%cmp_Xg(xi))))
                end do
                correct=correct .and. abs(observed-2*delta/3)<1.0e-12_rk .and. observed<=bound+1.0e-12_rk &
                    .and. size(coarse%get_Xg())==0 .and. size(coarse%get_elem())==0 &
                    .and. all(coarse%get_Xt(dir)==parameters) &
                    .and. all(coarse%get_knot(other)==source%get_knot(other))
            end if
            correct=correct .and. all(source%get_Xg()==cached) .and. all(source%get_knot(dir)==knots)
        end do
        call ut%test(ti)%check(name="surface reduction enforces one physical budget over every orthogonal control line", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0288


    subroutine forcad_nurbs_surface_0289(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: source,coarse,missing
        real(rk) :: bound,tol
        real(rk), allocatable :: cached(:,:),controls(:,:),parameters(:),knots(:)
        integer, allocatable :: elements(:,:)
        integer :: i,dir,t,reduced
        logical :: correct

        call source%set(nc=[3,2],Xc=reshape([(real(i,rk),i=1,6)],[6,1]))
        call source%create(res1=4,res2=3)
        call source%set_elem(source%cmp_elem())
        cached=source%get_Xg()
        controls=source%get_Xc()
        parameters=source%get_Xt(1)
        knots=source%get_knot(1)
        elements=source%get_elem()
        correct=.true.
        do i=1,6
            coarse=source
            dir=1
            t=1
            tol=1.0_rk
            if (i==1) dir=0
            if (i==2) dir=3
            if (i==3) t=-1
            if (i==4) t=3
            if (i==5) tol=-1.0_rk
            if (i==6) tol=ieee_value(0.0_rk,ieee_quiet_nan)
            call coarse%reduce_degree(dir,t,tol,reduced,bound)
            correct=correct .and. .not.coarse%err%ok .and. reduced==0 .and. bound==0.0_rk
            call coarse%err%reset()
            correct=correct .and. all(coarse%get_Xc()==controls) .and. all(coarse%get_Xg()==cached) &
                .and. all(coarse%get_Xt(1)==parameters) .and. all(coarse%get_knot(1)==knots) &
                .and. all(coarse%get_elem()==elements)
        end do
        call coarse%reduce_degree(1,0,0.0_rk,reduced,bound)
        correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
            .and. all(coarse%get_Xg()==cached) .and. all(coarse%get_elem()==elements)
        call missing%reduce_degree(1,1,1.0_rk,reduced,bound)
        correct=correct .and. .not.missing%err%ok .and. reduced==0 .and. bound==0.0_rk
        call ut%test(ti)%check(name="surface degree reduction validates direction, degree and tolerance before any state change", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0289


    pure real(rk) function surface_geometry_test_power(x,p,k) result(value_)
        real(rk), intent(in) :: x
        integer, intent(in) :: p,k
        integer :: i
        value_=0.0_rk
        if (k>p) return
        value_=x**(p-k)
        do i=0,k-1
            value_=value_*(p-i)
        end do
    end function surface_geometry_test_power


    subroutine forcad_nurbs_surface_0290(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        integer, parameter :: orders(2,6)=reshape([0,0,1,0,1,1,2,1,1,2,3,0],[2,6])
        integer, parameter :: rational_orders(2,4)=reshape([0,0,1,0,1,1,2,3],[2,4])
        real(rk) :: controls(9,3),corner(4,1),weights(4),buffer(8,4),xi(2),expected(4,3)
        real(rk) :: gauge,value_,factorial_,hu,hv
        real(rk), allocatable :: actual(:,:),scalar(:),legacy(:,:)
        integer :: i,j,node,a,b,oi,s,model,n,k
        logical :: correct

        buffer=ieee_value(0.0_rk,ieee_quiet_nan)
        buffer(1::2,1)=[0.0_rk,0.25_rk,0.67_rk,1.0_rk]
        buffer(1::2,3)=[0.1_rk,0.73_rk,0.37_rk,0.9_rk]
        do j=0,2
            do i=0,2
                node=1+i+3*j
                controls(node,:)=[merge(real(j,rk)/2,0.0_rk,i==2), &
                    merge(real(i,rk)/2,0.0_rk,j==2),real(i*j,rk)/4]
            end do
        end do
        call surface%set(nc=[3,3],Xc=controls)
        correct=.true.
        do oi=1,size(orders,2)
            a=orders(1,oi)
            b=orders(2,oi)
            do s=1,4
                xi=buffer(2*s-1,1:3:2)
                expected(s,:)=[surface_geometry_test_power(xi(1),2,a)*surface_geometry_test_power(xi(2),1,b), &
                    surface_geometry_test_power(xi(1),1,a)*surface_geometry_test_power(xi(2),2,b), &
                    surface_geometry_test_power(xi(1),1,a)*surface_geometry_test_power(xi(2),1,b)]
                scalar=surface%cmp_Xg(xi,order=orders(:,oi))
                correct=correct .and. size(scalar)==3
                if (size(scalar)==3) correct=correct .and. maxval(abs(scalar-expected(s,:)))<1.0e-11_rk
            end do
            actual=surface%cmp_Xg(buffer(1::2,1:3:2),order=orders(:,oi))
            correct=correct .and. all(shape(actual)==[4,3])
            if (all(shape(actual)==[4,3])) correct=correct .and. maxval(abs(actual-expected))<1.0e-11_rk
        end do
        do j=0,1
            do i=0,1
                node=1+i+2*j
                weights(node)=1+i+2*j
                corner(node,1)=1/weights(node)
            end do
        end do
        do model=1,2
            gauge=1.0e-200_rk
            if (model==2) gauge=1.0e200_rk
            call surface%set(nc=[2,2],Xc=corner,Wc=gauge*weights)
            legacy=surface%cmp_Xg(buffer(1::2,1:3:2))
            actual=surface%cmp_Xg(buffer(1::2,1:3:2),order=[0,0])
            correct=correct .and. all(shape(actual)==shape(legacy))
            if (all(shape(actual)==shape(legacy))) correct=correct .and. all(actual==legacy)
            do oi=1,size(rational_orders,2)
                a=rational_orders(1,oi)
                b=rational_orders(2,oi)
                n=a+b
                factorial_=1.0_rk
                do k=1,n
                    factorial_=factorial_*k
                end do
                actual=surface%cmp_Xg(buffer(1::2,1:3:2),order=rational_orders(:,oi))
                correct=correct .and. all(shape(actual)==[4,1])
                do s=1,4
                    xi=buffer(2*s-1,1:3:2)
                    value_=(-1.0_rk)**n*factorial_*2.0_rk**b/(1+xi(1)+2*xi(2))**(n+1)
                    scalar=surface%cmp_Xg(xi,order=rational_orders(:,oi))
                    correct=correct .and. size(scalar)==1
                    if (size(scalar)==1) correct=correct .and. abs(scalar(1)-value_)<1.0e-10_rk*max(1.0_rk,abs(value_))
                    if (all(shape(actual)==[4,1])) correct=correct .and. &
                        abs(actual(s,1)-value_)<1.0e-10_rk*max(1.0_rk,abs(value_))
                end do
            end do
        end do
        do j=0,1
            do i=0,1
                node=1+i+2*j
                weights(node)=real((1+i)*(1+2*j),rk)
                corner(node,1)=2.0_rk**50+i*j
            end do
        end do
        call surface%set(nc=[2,2],Xc=corner,Wc=weights)
        xi=[0.37_rk,0.63_rk]
        scalar=surface%cmp_Xg(xi,order=[2,3])
        value_=-288.0_rk/((1+xi(1))**3*(1+2*xi(2))**4)
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. abs(scalar(1)-value_)<1.0e-10_rk
        hu=1.0e-200_rk
        hv=1.0e200_rk
        call surface%set(knot1=[0.0_rk,0.0_rk,hu,hu],knot2=[0.0_rk,0.0_rk,hv,hv], &
            degree=[1,1],Xc=reshape([0.0_rk,0.0_rk,0.0_rk,1.0_rk],[4,1]))
        scalar=surface%cmp_Xg([0.37_rk*hu,0.63_rk*hv],order=[1,1])
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. abs(scalar(1)-1.0_rk)<1.0e-12_rk
        call ut%test(ti)%check(name="surface geometry derivatives match independent polynomial and mixed rational formulas", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0290


    subroutine forcad_nurbs_surface_0291(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface,unwrapped
        real(rk), parameter :: g(6)=[0.0_rk,0.0_rk,1.0_rk,10.0_rk,10.5_rk,13.0_rk]
        real(rk) :: controls(12,2),points(5,2)
        real(rk), allocatable :: actual(:,:),scalar(:),cached(:,:),u(:),v(:)
        integer, allocatable :: elements(:,:),display(:,:)
        integer :: i,j,node
        logical :: correct

        do j=1,6
            do i=0,1
                node=1+i+2*(j-1)
                controls(node,:)=[i*g(j),i+g(j)]
            end do
        end do
        call surface%set(knot1=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk], &
            knot2=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk], &
            degree=[1,2],Xc=controls,wrap_parameters=[.false.,.true.])
        call surface%create(res1=3,res2=4)
        call surface%set_elem(surface%cmp_elem())
        cached=surface%get_Xg()
        u=surface%get_Xt(1)
        v=surface%get_Xt(2)
        elements=surface%get_elem()
        display=surface%get_elem_Xg_vis()
        points(:,1)=[0.37_rk,0.37_rk,0.37_rk,0.37_rk,1.2_rk]
        points(:,2)=[0.25_rk,0.5_rk,0.75_rk,1.0_rk,0.25_rk]
        actual=surface%cmp_Xg(points,order=[1,1])
        correct=all(shape(actual)==[5,2])
        if (all(shape(actual)==[5,2])) correct=correct .and. &
            maxval(abs(actual(:,1)-[2.0_rk,2.0_rk,6.0_rk,0.0_rk,0.0_rk]))<1.0e-12_rk &
            .and. maxval(abs(actual(:,2)))<1.0e-12_rk
        points(1,2)=nearest(0.5_rk,-1.0_rk)
        actual=surface%cmp_Xg(points(1:2,:),order=[1,2])
        correct=correct .and. all(shape(actual)==[2,2])
        if (all(shape(actual)==[2,2])) correct=correct .and. &
            maxval(abs(actual(:,1)-[8.0_rk,16.0_rk]))<1.0e-12_rk .and. maxval(abs(actual(:,2)))<1.0e-12_rk
        call unwrapped%set(knot1=surface%get_knot(1),knot2=surface%get_knot(2),degree=[1,2],Xc=controls)
        scalar=unwrapped%cmp_Xg([0.37_rk,1.0_rk],order=[1,1])
        correct=correct .and. size(scalar)==2
        if (size(scalar)==2) correct=correct .and. maxval(abs(scalar-[10.0_rk,0.0_rk]))<1.0e-12_rk
        correct=correct .and. surface%err%ok .and. all(surface%get_Xc()==controls) &
            .and. all(surface%get_Xg()==cached) .and. all(surface%get_Xt(1)==u) .and. all(surface%get_Xt(2)==v) &
            .and. all(surface%get_elem()==elements) .and. all(surface%get_elem_Xg_vis()==display)
        call ut%test(ti)%check(name="surface geometry derivatives preserve paired traces, wrapping and populated caches", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0291


    subroutine forcad_nurbs_surface_0292(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface,missing,extreme
        real(rk), allocatable :: scalar(:),actual(:,:),empty(:,:),cached(:,:)
        integer, allocatable :: badorder(:)
        real(rk) :: nan
        integer :: i,node_
        logical :: correct

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call surface%set(nc=[2,2],Xc=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]))
        call surface%create(res1=3,res2=3)
        cached=surface%get_Xg()
        correct=.true.
        do i=0,3
            badorder=[(0,node_=1,i)]
            if (i==2) badorder=[-1,0]
            scalar=surface%cmp_Xg([0.3_rk,0.7_rk],order=badorder)
            actual=surface%cmp_Xg(reshape([0.3_rk,0.7_rk],[1,2]),order=badorder)
            correct=correct .and. size(scalar)==0 .and. all(shape(actual)==0)
        end do
        scalar=surface%cmp_Xg([0.3_rk],order=[1,0])
        correct=correct .and. size(scalar)==0
        actual=surface%cmp_Xg(reshape([0.3_rk],[1,1]),order=[1,0])
        correct=correct .and. all(shape(actual)==0)
        scalar=surface%cmp_Xg([0.3_rk,nan],order=[1,0])
        correct=correct .and. size(scalar)==0
        scalar=surface%cmp_Xg([0.3_rk,0.7_rk,nan],order=[1,0])
        correct=correct .and. size(scalar)==2
        if (size(scalar)==2) correct=correct .and. maxval(abs(scalar-[1.0_rk,0.0_rk]))<1.0e-12_rk
        scalar=missing%cmp_Xg([0.3_rk,0.7_rk],order=[1,0])
        correct=correct .and. size(scalar)==0 .and. missing%err%ok
        allocate(empty(0,2), source=0.0_rk)
        actual=surface%cmp_Xg(empty,order=[1,0])
        correct=correct .and. all(shape(actual)==[0,2])
        actual=surface%cmp_Xg(empty,order=[1])
        correct=correct .and. all(shape(actual)==0) .and. surface%err%ok
        call surface%err%set(code=100,severity=1,category="derivative_test",message="Preserve this diagnostic.", &
            location="cmp_Xg",suggestion="Reset before querying.")
        scalar=surface%cmp_Xg([0.3_rk,0.7_rk],order=[1,0])
        correct=correct .and. size(scalar)==0 .and. .not.surface%err%ok
        call surface%err%reset()
        correct=correct .and. all(surface%get_Xg()==cached)
        call extreme%set(nc=[2,2],Xc=reshape([-1.0e308_rk,1.0e308_rk,-1.0e308_rk,1.0e308_rk],[4,1]))
        scalar=extreme%cmp_Xg([0.5_rk,0.5_rk],order=[1,0])
        correct=correct .and. size(scalar)==0
        actual=extreme%cmp_Xg(reshape([0.5_rk,-0.1_rk,0.5_rk,0.5_rk],[2,2]),order=[1,0])
        correct=correct .and. all(shape(actual)==0)
        scalar=extreme%cmp_Xg([0.5_rk,0.5_rk],order=[2,0])
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. scalar(1)==0.0_rk
        scalar=extreme%cmp_Xg([-0.1_rk,0.5_rk],order=[1,0])
        correct=correct .and. size(scalar)==1 .and. extreme%err%ok
        if (size(scalar)==1) correct=correct .and. scalar(1)==0.0_rk
        call ut%test(ti)%check(name="surface geometry derivatives validate order shapes and reject numeric failures atomically", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0292


    subroutine forcad_nurbs_surface_0293(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface, unset
        real(rk), parameter :: knots(9)=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: u(6)=[1.0_rk,0.5_rk,0.0_rk,0.5_rk,1.25_rk,0.125_rk], v(3)=[0.75_rk,0.0_rk,1.0_rk]
        real(rk) :: controls(12,3), weights(12), nan
        real(rk), allocatable :: parameters(:,:), expected(:,:), actual(:,:)
        integer :: i, model, trace
        logical :: correct

        do i=1,12
            controls(i,:)=[real(i,rk),real(mod(i,3),rk),real(i*i,rk)]
            weights(i)=0.5_rk+real(mod(i,4),rk)
        end do
        call ndgrid(u,v,parameters)
        do model=1,2
            call surface%set(knot1=knots,knot2=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=[2,1],Xc=controls, &
                wrap_parameters=[.true.,.false.])
            if (model==2) call surface%modify_Wc(weights)
            correct=surface%err%ok .and. (surface%is_rational().eqv.(model==2))
            do trace=-1,1
                expected=surface%cmp_Xg(parameters,side=[trace,0])
                actual=surface%cmp_Xg(Xt1=u,Xt2=v,side=[trace,0])
                if (any(shape(actual)/=[size(u)*size(v),3]) .or. any(shape(actual)/=shape(expected))) then
                    correct=.false.
                else
                    correct=correct .and. all(abs(actual-expected)<=epsilon(1.0_rk)*max(1.0_rk,abs(expected)))
                end if
            end do
            if (model==1) then
                call ut%test(ti)%check(name="polynomial surface grid matches paired evaluation and knot traces", &
                    res=correct,expected=.true.,group="forcad_nurbs_surface")
            else
                call ut%test(ti)%check(name="rational surface grid matches paired evaluation and knot traces", &
                    res=correct,expected=.true.,group="forcad_nurbs_surface")
            end if
            ti=ti+1
        end do
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        actual=surface%cmp_Xg(u(:0),v)
        correct=all(shape(actual)==[0,3])
        actual=surface%cmp_Xg(u,v(:0))
        correct=correct .and. all(shape(actual)==[0,3])
        actual=surface%cmp_Xg(u,[nan])
        correct=correct .and. all(shape(actual)==0)
        actual=surface%cmp_Xg(u,v,side=[2,0])
        correct=correct .and. all(shape(actual)==0)
        actual=unset%cmp_Xg(u,v)
        correct=correct .and. all(shape(actual)==0)
        call ut%test(ti)%check(name="surface grid preserves empty dimensions and rejects invalid input", &
            res=correct,expected=.true.,group="forcad_nurbs_surface")
        ti=ti+1
    end subroutine forcad_nurbs_surface_0293


    subroutine run_nurbs_surface_tests(ut, ti, export_directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: export_directory

        output_dir = export_directory

        call forcad_nurbs_surface_0001(ut, ti)
        call forcad_nurbs_surface_0003(ut, ti)
        call forcad_nurbs_surface_0004(ut, ti)
        call forcad_nurbs_surface_0005(ut, ti)
        call forcad_nurbs_surface_0006(ut, ti)
        call forcad_nurbs_surface_0007(ut, ti)
        call forcad_nurbs_surface_0008(ut, ti)
        call forcad_nurbs_surface_0009(ut, ti)
        call forcad_nurbs_surface_0010(ut, ti)
        call forcad_nurbs_surface_0011(ut, ti)
        call forcad_nurbs_surface_0012(ut, ti)
        call forcad_nurbs_surface_0013(ut, ti)
        call forcad_nurbs_surface_0014(ut, ti)
        call forcad_nurbs_surface_0015(ut, ti)
        call forcad_nurbs_surface_0016(ut, ti)
        call forcad_nurbs_surface_0017(ut, ti)
        call forcad_nurbs_surface_0018(ut, ti)
        call forcad_nurbs_surface_0019(ut, ti)
        call forcad_nurbs_surface_0020(ut, ti)
        call forcad_nurbs_surface_0021(ut, ti)
        call forcad_nurbs_surface_0022(ut, ti)
        call forcad_nurbs_surface_0023(ut, ti)
        call forcad_nurbs_surface_0024(ut, ti)
        call forcad_nurbs_surface_0025(ut, ti)
        call forcad_nurbs_surface_0026(ut, ti)
        call forcad_nurbs_surface_0027(ut, ti)
        call forcad_nurbs_surface_0028(ut, ti)
        call forcad_nurbs_surface_0029(ut, ti)
        call forcad_nurbs_surface_0030(ut, ti)
        call forcad_nurbs_surface_0031(ut, ti)
        call forcad_nurbs_surface_0032(ut, ti)
        call forcad_nurbs_surface_0033(ut, ti)
        call forcad_nurbs_surface_0034(ut, ti)
        call forcad_nurbs_surface_0035(ut, ti)
        call forcad_nurbs_surface_0036(ut, ti)
        call forcad_nurbs_surface_0037(ut, ti)
        call forcad_nurbs_surface_0038(ut, ti)
        call forcad_nurbs_surface_0039(ut, ti)
        call forcad_nurbs_surface_0040(ut, ti)
        call forcad_nurbs_surface_0041(ut, ti)
        call forcad_nurbs_surface_0042(ut, ti)
        call forcad_nurbs_surface_0043(ut, ti)
        call forcad_nurbs_surface_0044(ut, ti)
        call forcad_nurbs_surface_0045(ut, ti)
        call forcad_nurbs_surface_0046(ut, ti)
        call forcad_nurbs_surface_0047(ut, ti)
        call forcad_nurbs_surface_0048(ut, ti)
        call forcad_nurbs_surface_0049(ut, ti)
        call forcad_nurbs_surface_0050(ut, ti)
        call forcad_nurbs_surface_0051(ut, ti)
        call forcad_nurbs_surface_0052(ut, ti)
        call forcad_nurbs_surface_0053(ut, ti)
        call forcad_nurbs_surface_0054(ut, ti)
        call forcad_nurbs_surface_0055(ut, ti)
        call forcad_nurbs_surface_0056(ut, ti)
        call forcad_nurbs_surface_0057(ut, ti)
        call forcad_nurbs_surface_0058(ut, ti)
        call forcad_nurbs_surface_0059(ut, ti)
        call forcad_nurbs_surface_0060(ut, ti)
        call forcad_nurbs_surface_0061(ut, ti)
        call forcad_nurbs_surface_0062(ut, ti)
        call forcad_nurbs_surface_0063(ut, ti)
        call forcad_nurbs_surface_0064(ut, ti)
        call forcad_nurbs_surface_0065(ut, ti)
        call forcad_nurbs_surface_0066(ut, ti)
        call forcad_nurbs_surface_0067(ut, ti)
        call forcad_nurbs_surface_0068(ut, ti)
        call forcad_nurbs_surface_0069(ut, ti)
        call forcad_nurbs_surface_0070(ut, ti)
        call forcad_nurbs_surface_0071(ut, ti)
        call forcad_nurbs_surface_0072(ut, ti)
        call forcad_nurbs_surface_0073(ut, ti)
        call forcad_nurbs_surface_0074(ut, ti)
        call forcad_nurbs_surface_0075(ut, ti)
        call forcad_nurbs_surface_0076(ut, ti)
        call forcad_nurbs_surface_0077(ut, ti)
        call forcad_nurbs_surface_0078(ut, ti)
        call forcad_nurbs_surface_0079(ut, ti)
        call forcad_nurbs_surface_0080(ut, ti)
        call forcad_nurbs_surface_0081(ut, ti)
        call forcad_nurbs_surface_0082(ut, ti)
        call forcad_nurbs_surface_0083(ut, ti)
        call forcad_nurbs_surface_0084(ut, ti)
        call forcad_nurbs_surface_0085(ut, ti)
        call forcad_nurbs_surface_0086(ut, ti)
        call forcad_nurbs_surface_0087(ut, ti)
        call forcad_nurbs_surface_0088(ut, ti)
        call forcad_nurbs_surface_0089(ut, ti)
        call forcad_nurbs_surface_0090(ut, ti)
        call forcad_nurbs_surface_0091(ut, ti)
        call forcad_nurbs_surface_0092(ut, ti)
        call forcad_nurbs_surface_0093(ut, ti)
        call forcad_nurbs_surface_0094(ut, ti)
        call forcad_nurbs_surface_0095(ut, ti)
        call forcad_nurbs_surface_0096(ut, ti)
        call forcad_nurbs_surface_0097(ut, ti)
        call forcad_nurbs_surface_0098(ut, ti)
        call forcad_nurbs_surface_0099(ut, ti)
        call forcad_nurbs_surface_0100(ut, ti)
        call forcad_nurbs_surface_0101(ut, ti)
        call forcad_nurbs_surface_0102(ut, ti)
        call forcad_nurbs_surface_0103(ut, ti)
        call forcad_nurbs_surface_0104(ut, ti)
        call forcad_nurbs_surface_0105(ut, ti)
        call forcad_nurbs_surface_0106(ut, ti)
        call forcad_nurbs_surface_0107(ut, ti)
        call forcad_nurbs_surface_0108(ut, ti)
        call forcad_nurbs_surface_0109(ut, ti)
        call forcad_nurbs_surface_0110(ut, ti)
        call forcad_nurbs_surface_0111(ut, ti)
        call forcad_nurbs_surface_0112(ut, ti)
        call forcad_nurbs_surface_0113(ut, ti)
        call forcad_nurbs_surface_0114(ut, ti)
        call forcad_nurbs_surface_0115(ut, ti)
        call forcad_nurbs_surface_0116(ut, ti)
        call forcad_nurbs_surface_0117(ut, ti)
        call forcad_nurbs_surface_0118(ut, ti)
        call forcad_nurbs_surface_0119(ut, ti)
        call forcad_nurbs_surface_0120(ut, ti)
        call forcad_nurbs_surface_0121(ut, ti)
        call forcad_nurbs_surface_0122(ut, ti)
        call forcad_nurbs_surface_0123(ut, ti)
        call forcad_nurbs_surface_0124(ut, ti)
        call forcad_nurbs_surface_0125(ut, ti)
        call forcad_nurbs_surface_0126(ut, ti)
        call forcad_nurbs_surface_0127(ut, ti)
        call forcad_nurbs_surface_0128(ut, ti)
        call forcad_nurbs_surface_0129(ut, ti)
        call forcad_nurbs_surface_0130(ut, ti)
        call forcad_nurbs_surface_0131(ut, ti)
        call forcad_nurbs_surface_0132(ut, ti)
        call forcad_nurbs_surface_0133(ut, ti)
        call forcad_nurbs_surface_0134(ut, ti)
        call forcad_nurbs_surface_0135(ut, ti)
        call forcad_nurbs_surface_0136(ut, ti)
        call forcad_nurbs_surface_0137(ut, ti)
        call forcad_nurbs_surface_0138(ut, ti)
        call forcad_nurbs_surface_0139(ut, ti)
        call forcad_nurbs_surface_0140(ut, ti)
        call forcad_nurbs_surface_0141(ut, ti)
        call forcad_nurbs_surface_0142(ut, ti)
        call forcad_nurbs_surface_0143(ut, ti)
        call forcad_nurbs_surface_0144(ut, ti)
        call forcad_nurbs_surface_0145(ut, ti)
        call forcad_nurbs_surface_0146(ut, ti)
        call forcad_nurbs_surface_0147(ut, ti)
        call forcad_nurbs_surface_0148(ut, ti)
        call forcad_nurbs_surface_0149(ut, ti)
        call forcad_nurbs_surface_0150(ut, ti)
        call forcad_nurbs_surface_0151(ut, ti)
        call forcad_nurbs_surface_0152(ut, ti)
        call forcad_nurbs_surface_0153(ut, ti)
        call forcad_nurbs_surface_0154(ut, ti)
        call forcad_nurbs_surface_0155(ut, ti)
        call forcad_nurbs_surface_0156(ut, ti)
        call forcad_nurbs_surface_0157(ut, ti)
        call forcad_nurbs_surface_0158(ut, ti)
        call forcad_nurbs_surface_0159(ut, ti)
        call forcad_nurbs_surface_0160(ut, ti)
        call forcad_nurbs_surface_0161(ut, ti)
        call forcad_nurbs_surface_0162(ut, ti)
        call forcad_nurbs_surface_0163(ut, ti)
        call forcad_nurbs_surface_0164(ut, ti)
        call forcad_nurbs_surface_0165(ut, ti)
        call forcad_nurbs_surface_0166(ut, ti)
        call forcad_nurbs_surface_0167(ut, ti)
        call forcad_nurbs_surface_0168(ut, ti)
        call forcad_nurbs_surface_0169(ut, ti)
        call forcad_nurbs_surface_0170(ut, ti)
        call forcad_nurbs_surface_0171(ut, ti)
        call forcad_nurbs_surface_0172(ut, ti)
        call forcad_nurbs_surface_0173(ut, ti)
        call forcad_nurbs_surface_0174(ut, ti)
        call forcad_nurbs_surface_0175(ut, ti)
        call forcad_nurbs_surface_0176(ut, ti)
        call forcad_nurbs_surface_0177(ut, ti)
        call forcad_nurbs_surface_0178(ut, ti)
        call forcad_nurbs_surface_0179(ut, ti)
        call forcad_nurbs_surface_0180(ut, ti)
        call forcad_nurbs_surface_0181(ut, ti)
        call forcad_nurbs_surface_0182(ut, ti)
        call forcad_nurbs_surface_0183(ut, ti)
        call forcad_nurbs_surface_0184(ut, ti)
        call forcad_nurbs_surface_0185(ut, ti)
        call forcad_nurbs_surface_0186(ut, ti)
        call forcad_nurbs_surface_0187(ut, ti)
        call forcad_nurbs_surface_0188(ut, ti)
        call forcad_nurbs_surface_0189(ut, ti)
        call forcad_nurbs_surface_0190(ut, ti)
        call forcad_nurbs_surface_0191(ut, ti)
        call forcad_nurbs_surface_0192(ut, ti)
        call forcad_nurbs_surface_0193(ut, ti)
        call forcad_nurbs_surface_0194(ut, ti)
        call forcad_nurbs_surface_0195(ut, ti)
        call forcad_nurbs_surface_0196(ut, ti)
        call forcad_nurbs_surface_0197(ut, ti)
        call forcad_nurbs_surface_0198(ut, ti)
        call forcad_nurbs_surface_0199(ut, ti)
        call forcad_nurbs_surface_0200(ut, ti)
        call forcad_nurbs_surface_0201(ut, ti)
        call forcad_nurbs_surface_0202(ut, ti)
        call forcad_nurbs_surface_0203(ut, ti)
        call forcad_nurbs_surface_0204(ut, ti)
        call forcad_nurbs_surface_0205(ut, ti)
        call forcad_nurbs_surface_0206(ut, ti)
        call forcad_nurbs_surface_0207(ut, ti)
        call forcad_nurbs_surface_0208(ut, ti)
        call forcad_nurbs_surface_0209(ut, ti)
        call forcad_nurbs_surface_0210(ut, ti)
        call forcad_nurbs_surface_0211(ut, ti)
        call forcad_nurbs_surface_0212(ut, ti)
        call forcad_nurbs_surface_0213(ut, ti)
        call forcad_nurbs_surface_0214(ut, ti)
        call forcad_nurbs_surface_0215(ut, ti)
        call forcad_nurbs_surface_0216(ut, ti)
        call forcad_nurbs_surface_0217(ut, ti)
        call forcad_nurbs_surface_0218(ut, ti)
        call forcad_nurbs_surface_0219(ut, ti)
        call forcad_nurbs_surface_0220(ut, ti)
        call forcad_nurbs_surface_0221(ut, ti)
        call forcad_nurbs_surface_0222(ut, ti)
        call forcad_nurbs_surface_0223(ut, ti)
        call forcad_nurbs_surface_0224(ut, ti)
        call forcad_nurbs_surface_0225(ut, ti)
        call forcad_nurbs_surface_0226(ut, ti)
        call forcad_nurbs_surface_0227(ut, ti)
        call forcad_nurbs_surface_0228(ut, ti)
        call forcad_nurbs_surface_0229(ut, ti)
        call forcad_nurbs_surface_0230(ut, ti)
        call forcad_nurbs_surface_0231(ut, ti)
        call forcad_nurbs_surface_0232(ut, ti)
        call forcad_nurbs_surface_0233(ut, ti)
        call forcad_nurbs_surface_0234(ut, ti)
        call forcad_nurbs_surface_0235(ut, ti)
        call forcad_nurbs_surface_0236(ut, ti)
        call forcad_nurbs_surface_0237(ut, ti)
        call forcad_nurbs_surface_0238(ut, ti)
        call forcad_nurbs_surface_0239(ut, ti)
        call forcad_nurbs_surface_0240(ut, ti)
        call forcad_nurbs_surface_0241(ut, ti)
        call forcad_nurbs_surface_0242(ut, ti)
        call forcad_nurbs_surface_0243(ut, ti)
        call forcad_nurbs_surface_0244(ut, ti)
        call forcad_nurbs_surface_0245(ut, ti)
        call forcad_nurbs_surface_0253(ut, ti)
        call forcad_nurbs_surface_0254(ut, ti)
        call forcad_nurbs_surface_0255(ut, ti)
        call forcad_nurbs_surface_0256(ut, ti)
        call forcad_nurbs_surface_0257(ut, ti)
        call forcad_nurbs_surface_0258(ut, ti)
        call forcad_nurbs_surface_0259(ut, ti)
        call forcad_nurbs_surface_0260(ut, ti)
        call forcad_nurbs_surface_0261(ut, ti)
        call forcad_nurbs_surface_0262(ut, ti)
        call forcad_nurbs_surface_0263(ut, ti)
        call forcad_nurbs_surface_0264(ut, ti)
        call forcad_nurbs_surface_0265(ut, ti)
        call forcad_nurbs_surface_0266(ut, ti)
        call forcad_nurbs_surface_0267(ut, ti)
        call forcad_nurbs_surface_0268(ut, ti)
        call forcad_nurbs_surface_0269(ut, ti)
        call forcad_nurbs_surface_0270(ut, ti)
        call forcad_nurbs_surface_0271(ut, ti)
        call forcad_nurbs_surface_0272(ut, ti)
        call forcad_nurbs_surface_0273(ut, ti)
        call forcad_nurbs_surface_0274(ut, ti)
        call forcad_nurbs_surface_0275(ut, ti)
        call forcad_nurbs_surface_0276(ut, ti)
        call forcad_nurbs_surface_0277(ut, ti)
        call forcad_nurbs_surface_0278(ut, ti)
        call forcad_nurbs_surface_0279(ut, ti)
        call forcad_nurbs_surface_0280(ut, ti)
        call forcad_nurbs_surface_0281(ut, ti)
        call forcad_nurbs_surface_0282(ut, ti)
        call forcad_nurbs_surface_0283(ut, ti)
        call forcad_nurbs_surface_0284(ut, ti)
        call forcad_nurbs_surface_0285(ut, ti)
        call forcad_nurbs_surface_0286(ut, ti)
        call forcad_nurbs_surface_0287(ut, ti)
        call forcad_nurbs_surface_0288(ut, ti)
        call forcad_nurbs_surface_0289(ut, ti)
        call forcad_nurbs_surface_0290(ut, ti)
        call forcad_nurbs_surface_0291(ut, ti)
        call forcad_nurbs_surface_0292(ut, ti)
        call forcad_nurbs_surface_0293(ut, ti)



    end subroutine run_nurbs_surface_tests

end module forcad_test_nurbs_surface
