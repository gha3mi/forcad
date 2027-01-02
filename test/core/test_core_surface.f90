module test_core_surface
    use test_core_fixtures, only: quarter_turn, affine_points
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use forcad_core, only: diagnostic, rk, curve_t => curve, surface_t => surface, cad_grid => grid, algebra, splines, &
        cad_integration => integration
    use forunittest, only: unit_tests

    implicit none(type, external)

    private
    integer, parameter, public :: surface_checks = 336
    public :: run_surface_tests

    character(:), allocatable, private :: output_dir

    real(rk), parameter :: reference_points(4, 3) = reshape( &
        real([0, 5, 0, 5, 0, 0, 5, 5, 0, 0, 0, 0], rk), [4, 3])
    real(rk), parameter :: unit_points(4, 2) = reference_points(:, 1:2) / 5.0_rk
    real(rk), parameter :: reference_weights(4) = [1.0_rk, 0.9_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: reference_knots(4) = real([0, 0, 1, 1], rk)
    real(rk), parameter :: reference_tol = 4096.0_rk * epsilon(1.0_rk)

contains

    subroutine check_definition(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(surface_t) :: patch
        real(rk), parameter :: breaks(2) = [0.0_rk, 1.0_rk]
        real(rk), parameter :: grid(5) = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        real(rk), allocatable :: expected(:, :)

        call patch%define(reference_knots, reference_knots, reference_points, weights)
        call patch%sample(counts=[5, 5])
        expected = patch%samples()

        call ut%test(ti)%check(name=label//" degree", group="core_surface", &
            res=patch%degree(), expected=[1, 1])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control count", group="core_surface", &
            res=patch%control_count(), expected=[2, 2])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" sample count", group="core_surface", &
            res=patch%sample_count(), expected=[5, 5])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" knot vector", group="core_surface", &
            res=patch%knots(1), expected=reference_knots, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" last knot", group="core_surface", &
            res=patch%knots(1, 4), expected=1.0_rk, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" end multiplicities", group="core_surface", &
            res=patch%multiplicity(1), expected=[2, 2])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" end continuity", group="core_surface", &
            res=patch%continuity(1), expected=[-1, -1])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" first directional degree", group="core_surface", &
            res=patch%degree(1), expected=1)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control net", group="core_surface", &
            res=patch%control_points(), expected=reference_points, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control point", group="core_surface", &
            res=patch%control_points(2), expected=reference_points(2, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control coordinate", group="core_surface", &
            res=patch%control_points(2, 1), expected=reference_points(2, 1), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" last sample", group="core_surface", &
            res=patch%samples(25), expected=reference_points(4, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" sample coordinate", group="core_surface", &
            res=patch%samples(25, 1), expected=reference_points(4, 1), tol=reference_tol)
        ti = ti + 1
        if (present(weights)) then
            call ut%test(ti)%check(name=label//" stored weights", group="core_surface", &
                res=patch%stored_weights(), expected=weights, tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" indexed weight", group="core_surface", &
                res=patch%weight(2), expected=weights(2), tol=reference_tol)
            ti = ti + 1
        end if

        call patch%define(degree=[1, 1], counts=[2, 2], points=reference_points, weights=weights)
        call patch%sample(counts=[5, 5])
        call ut%test(ti)%check(name=label//" uniform definition", group="core_surface", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%define(breaks, breaks, [1, 1], [-1, -1], [-1, -1], &
            reference_points, weights)
        call patch%sample(counts=[5, 5])
        call ut%test(ti)%check(name=label//" breakpoint definition", group="core_surface", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%define([2, 2], reference_points, weights)
        call patch%sample(counts=[5, 5])
        call ut%test(ti)%check(name=label//" Bezier definition", group="core_surface", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%sample(u=grid, v=grid)
        call ut%test(ti)%check(name=label//" explicit grid", group="core_surface", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1
        call patch%infer_control_count()
        call ut%test(ti)%check(name=label//" inferred control count", group="core_surface", &
            res=patch%control_count(), expected=[2, 2])
        ti = ti + 1
    end subroutine check_definition

    subroutine check_measure_and_projection(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(surface_t) :: patch
        real(rk), parameter :: query(3) = [0.0_rk, 0.0_rk, 0.5_rk]
        real(rk) :: measure, nearest(3), parameter_value(2)
        integer :: id

        call patch%define(reference_knots, reference_knots, reference_points, weights)
        call patch%sample(counts=[5, 5])
        call patch%area(measure)
        call ut%test(ti)%check(name=label//" area", group="core_surface", &
            res=measure, expected=25.0_rk, tol=1.0e-5_rk)
        ti = ti + 1

        call patch%nearest_sample(query, nearest, parameter_value, id)
        call ut%test(ti)%check(name=label//" nearest sample", group="core_surface", &
            res=nearest, expected=reference_points(1, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" nearest sample parameters", group="core_surface", &
            res=parameter_value, expected=[0.0_rk, 0.0_rk], tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" nearest sample index", group="core_surface", &
            res=id, expected=1)
        ti = ti + 1

        call patch%closest_point(query, 1.0e-10_rk, 10, parameter_value, nearest)
        call ut%test(ti)%check(name=label//" closest point", group="core_surface", &
            res=nearest, expected=reference_points(1, :), tol=1.0e-5_rk)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" closest point parameters", group="core_surface", &
            res=parameter_value, expected=[0.0_rk, 0.0_rk], tol=1.0e-5_rk)
        ti = ti + 1
    end subroutine check_measure_and_projection

    subroutine check_control_edits(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(surface_t) :: patch
        real(rk), allocatable :: before(:, :)

        call patch%define(reference_knots, reference_knots, reference_points, weights)
        call patch%sample(counts=[5, 5])
        before = patch%samples()
        call patch%set_control_points(3.0_rk, 1, 1)
        if (present(weights)) call patch%set_weights(2.0_rk, 1)
        call patch%sample()
        call ut%test(ti)%check(name=label//" control edit moves sampled endpoint", group="core_surface", &
            res=patch%samples(1, 1), expected=3.0_rk, tol=reference_tol)
        ti = ti + 1
        if (present(weights)) then
            call ut%test(ti)%check(name=label//" weight edit", group="core_surface", &
                res=patch%weight(1), expected=2.0_rk, tol=reference_tol)
            ti = ti + 1
            call patch%set_weights(weights(1), 1)
        end if
        call patch%set_control_points(reference_points(1, 1), 1, 1)
        call patch%sample()
        call ut%test(ti)%check(name=label//" restored control net", group="core_surface", &
            res=patch%samples(), expected=before, tol=reference_tol)
        ti = ti + 1
    end subroutine check_control_edits

    subroutine check_basis_partition(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(surface_t) :: patch
        real(rk), parameter :: grid(5) = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        real(rk), allocatable :: basis(:, :), gradient(:, :, :), hessian(:, :, :)
        real(rk), allocatable :: values(:), local(:), first(:, :), second(:, :)

        call patch%define(reference_knots, reference_knots, reference_points, weights)

        call patch%basis(parameters=[0.0_rk, 0.0_rk], Tgc=values)
        call ut%test(ti)%check(name=label//" basis at first corner", group="core_surface", &
            res=sum(values), expected=1.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%basis(parameters=[0.0_rk, 0.0_rk], Tgc=local, elem=[1, 2, 3])
        call ut%test(ti)%check(name=label//" corner basis subset", group="core_surface", &
            res=local, expected=values(1:3), tol=reference_tol)
        ti = ti + 1

        call patch%basis(parameters=[0.25_rk, 0.5_rk], Tgc=values)
        call patch%basis(parameters=[0.25_rk, 0.5_rk], Tgc=local, elem=[1, 4])
        call ut%test(ti)%check(name=label//" interior basis subset", group="core_surface", &
            res=local, expected=values([1, 4]), tol=reference_tol)
        ti = ti + 1

        call patch%basis(counts=[5, 5], Tgc=basis)
        call ut%test(ti)%check(name=label//" uniform partition of unity", group="core_surface", &
            res=maxval(abs(sum(basis, dim=2) - 1.0_rk)), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(counts=[5, 5], dTgc=gradient)
        call ut%test(ti)%check(name=label//" uniform derivative sum", group="core_surface", &
            res=maxval(abs(sum(gradient, dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(counts=[5, 5], d2Tgc=hessian)
        call ut%test(ti)%check(name=label//" uniform Hessian sums", group="core_surface", &
            res=maxval(abs(sum(reshape(hessian, [25, 4, 4]), dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1

        call patch%basis(u=grid, v=grid, Tgc=basis)
        call ut%test(ti)%check(name=label//" explicit partition of unity", group="core_surface", &
            res=maxval(abs(sum(basis, dim=2) - 1.0_rk)), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(u=grid, v=grid, dTgc=gradient)
        call ut%test(ti)%check(name=label//" explicit derivative sum", group="core_surface", &
            res=maxval(abs(sum(gradient, dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(u=grid, v=grid, d2Tgc=hessian)
        call ut%test(ti)%check(name=label//" explicit Hessian sums", group="core_surface", &
            res=maxval(abs(sum(reshape(hessian, [25, 4, 4]), dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1

        call patch%derivative(parameters=[0.0_rk, 0.0_rk], dTgc=first)
        call ut%test(ti)%check(name=label//" corner derivatives", group="core_surface", &
            res=maxval(abs(sum(first, dim=1))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(parameters=[0.0_rk, 0.0_rk], dTgc=first, elem=[1, 2, 3])
        call ut%test(ti)%check(name=label//" local derivative selection", group="core_surface", &
            res=maxval(abs(first - gradient(1, 1:3, :))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(parameters=[0.0_rk, 0.0_rk], d2Tgc=second)
        call ut%test(ti)%check(name=label//" corner Hessian", group="core_surface", &
            res=maxval(abs(second - hessian(1, :, :))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
    end subroutine check_basis_partition

    subroutine check_rigid_transforms(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(surface_t) :: patch
        character, parameter :: axes(3) = ["X", "Y", "Z"]
        real(rk), parameter :: shift(3) = [2.0_rk, -3.0_rk, 5.0_rk]
        real(rk) :: angles(3), controls(4, 3)
        real(rk), allocatable :: samples(:, :)
        integer :: axis

        ! Offset the fixture so every axis changes its coordinates.
        controls = reference_points + spread(shift, 1, 4)
        call patch%define(reference_knots, reference_knots, controls, weights)
        call patch%sample(counts=[5, 5])
        samples = patch%samples()
        do axis = 1, 3
            angles = 0.0_rk
            angles(axis) = acos(-1.0_rk) / 2.0_rk
            call patch%transform(angles=angles)
            call ut%test(ti)%check(name=label//" rotated controls about "//axes(axis), group="core_surface", &
                res=patch%control_points(), expected=quarter_turn(controls, axis), tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" rotated samples about "//axes(axis), group="core_surface", &
                res=patch%samples(), expected=quarter_turn(samples, axis), tol=reference_tol)
            ti = ti + 1
            call patch%transform(angles=-angles)
            call ut%test(ti)%check(name=label//" restored controls about "//axes(axis), group="core_surface", &
                res=patch%control_points(), expected=controls, tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" restored samples about "//axes(axis), group="core_surface", &
                res=patch%samples(), expected=samples, tol=reference_tol)
            ti = ti + 1
        end do

        call patch%transform(offset=-shift)
        call ut%test(ti)%check(name=label//" translated controls", group="core_surface", &
            res=patch%control_points(), expected=reference_points, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" translated samples", group="core_surface", &
            res=patch%samples(), expected=samples - spread(shift, 1, size(samples, 1)), tol=reference_tol)
        ti = ti + 1
        call patch%transform(offset=shift)
        call ut%test(ti)%check(name=label//" restored controls after translation", group="core_surface", &
            res=patch%control_points(), expected=controls, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" restored samples after translation", group="core_surface", &
            res=patch%samples(), expected=samples, tol=reference_tol)
        ti = ti + 1
    end subroutine check_rigid_transforms

    subroutine check_refinement_sequence(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(surface_t) :: patch
        real(rk), parameter :: inserted(2) = [0.25_rk, 0.75_rk]
        real(rk), allocatable :: expected(:, :)
        integer :: axis

        call patch%define(reference_knots, reference_knots, reference_points, weights)
        call patch%sample(counts=[5, 5])
        expected = patch%samples()

        do axis = 1, 2
            call patch%insert_knots(axis, inserted, [1, 1])
        end do
        call patch%sample()
        call ut%test(ti)%check(name=label//" control count after insertion", group="core_surface", &
            res=patch%control_count(), expected=[4, 4])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" geometry after insertion", group="core_surface", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1

        do axis = 1, 2
            call patch%elevate_degree(axis, 2)
        end do
        call patch%sample()
        call ut%test(ti)%check(name=label//" degree after elevation", group="core_surface", &
            res=patch%degree(), expected=[3, 3])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" geometry after elevation", group="core_surface", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1

        do axis = 1, 2
            call patch%remove_knots(axis, inserted, [2, 1])
        end do
        call patch%sample()
        call ut%test(ti)%check(name=label//" geometry after removal", group="core_surface", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1
    end subroutine check_refinement_sequence

    subroutine check_surface_primitives(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: patch
        real(rk), parameter :: center(3) = 0.0_rk

        call patch%rectangle([2.0_rk, 3.0_rk], [3, 2])
        call ut%test(ti)%check(name="Rectangle control counts", group="core_surface", &
            res=patch%control_count(), expected=[3, 2])
        ti = ti + 1
        call ut%test(ti)%check(name="Rectangle upper corner", group="core_surface", &
            res=patch%control_points(6), expected=[2.0_rk, 3.0_rk, 0.0_rk], tol=reference_tol)
        ti = ti + 1
        call patch%rectangle([2.0_rk, 2.0_rk], [2, 2], [1.0_rk, 1.0_rk, 0.9_rk, 0.9_rk])
        call ut%test(ti)%check(name="Weighted rectangle is rational", group="core_surface", &
            res=patch%is_rational(), expected=.true.)
        ti = ti + 1
        call patch%ring(center, 1.0_rk, 2.0_rk)
        call ut%test(ti)%check(name="Ring control counts", group="core_surface", &
            res=patch%control_count(), expected=[7, 2])
        ti = ti + 1
        call ut%test(ti)%check(name="Ring is rational", group="core_surface", &
            res=patch%is_rational(), expected=.true.)
        ti = ti + 1
        call patch%half_ring(center, 0.5_rk, 1.0_rk)
        call ut%test(ti)%check(name="Half-ring is rational", group="core_surface", &
            res=patch%is_rational(), expected=.true.)
        ti = ti + 1
        call patch%c_shape(center, 1.0_rk, 2.0_rk)
        call ut%test(ti)%check(name="C-shaped surface controls", group="core_surface", &
            res=patch%control_count(), expected=[5, 2])
        ti = ti + 1
    end subroutine check_surface_primitives

    subroutine check_visualization_cells(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: patch
        real(rk), parameter :: points(4, 2) = reshape(real([0, 1, 0, 1, 0, 0, 1, 1], rk), [4, 2])
        integer, parameter :: mapped(1, 4) = reshape([4, 3, 2, 1], [1, 4])
        integer :: invalid(1, 4)
        integer, allocatable :: cells(:, :)
        logical :: correct

        call patch%define(counts=[2, 2], points=points)
        call patch%sample(counts=[3, 3])
        cells = patch%control_cells()
        correct = all(shape(cells) == [1, 4])
        if (correct) correct = all(cells(1, :) == [1, 2, 3, 4])
        cells = patch%sample_cells([2, 2])
        correct = correct .and. all(shape(cells) == [1, 9])
        if (correct) correct = cells(1, 1) == 1 .and. cells(1, 9) == 9
        cells = patch%sample_cells()
        correct = correct .and. all(shape(cells) == [4, 4])
        if (correct) correct = all(cells(1, :) == [1, 2, 4, 5])
        call ut%test(ti)%check(name="surface structured cells follow grid order", &
            res=correct, expected=.true., group="core_surface")
        ti = ti + 1

        call patch%to_nurbs(points, mapped)
        invalid = mapped
        invalid(1, 1) = 5
        call patch%to_nurbs(points, invalid)
        correct = patch%err%has_error()
        call patch%err%reset()
        call patch%to_nurbs(points, invalid(:, 2:))
        correct = correct .and. patch%err%has_error()
        call patch%err%reset()
        cells = patch%sample_cells()
        correct = correct .and. all(shape(cells) == shape(mapped))
        if (correct) correct = all(cells == mapped)
        call patch%sample()
        cells = patch%sample_cells()
        correct = correct .and. all(shape(cells) == shape(mapped))
        if (correct) correct = all(cells == mapped)
        call patch%sample(counts=[2, 2])
        cells = patch%sample_cells()
        correct = correct .and. patch%err%ok .and. all(shape(cells) == [1, 4])
        if (correct) correct = all(cells(1, :) == [1, 2, 3, 4])
        call ut%test(ti)%check(name="surface mapped cells follow retained parameters only", &
            res=correct, expected=.true., group="core_surface")
        ti = ti + 1
    end subroutine check_visualization_cells

    subroutine check_bspline_surface_least_squares(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: bsp_fit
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
        call cad_grid%ndgrid(Xt1, Xt2, Xt)

        ndata = n(1)*n(2)
        allocate(Xdata(ndata, 3))
        do j = 1, ndata
            Xdata(j,1) = Xt(j,1)
            Xdata(j,2) = Xt(j,2)
            Xdata(j,3) = 0.1_rk * sin(2.0_rk*pi*Xt(j,1)) * cos(2.0_rk*pi*Xt(j,2))
        end do

        call bsp_fit%define(&
            degree      = [2, 2],&
            breaks_u    = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk],&
            breaks_v    = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk],&
            continuity_u = [ -1   ,   1    ,   1   ,   1    ,  -1   ],&
            continuity_v = [ -1   ,   1    ,   1   ,   1    ,  -1   ])

        call bsp_fit%fit_bspline(Xt, Xdata, n)
        call bsp_fit%sample(counts=[n(1), n(2)])
        Xg_eval = bsp_fit%samples()

        err1 = norm2(Xg_eval(:,1) - Xdata(:,1)) / norm2(Xdata(:,1))
        err2 = norm2(Xg_eval(:,2) - Xdata(:,2)) / norm2(Xdata(:,2))
        err3 = norm2(Xg_eval(:,3) - Xdata(:,3)) / norm2(Xdata(:,3))
        rms  = sqrt((err1**2 + err2**2 + err3**2)/3.0_rk)

        call ut%test(ti)%check(name="B-spline surface least-squares fit", group="core_surface", &
            res=rms, expected=0.0_rk, tol=1e-6_rk)
        ti = ti + 1
    end subroutine check_bspline_surface_least_squares

    subroutine check_unclamped_domain(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: nonopen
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
        call nonopen%define(knot_nonopen, knot_nonopen, Xc_nonopen, degree=[2, 2])
        call nonopen%sample(counts=[5, 5])
        Xt_nonopen = nonopen%parameters(1)
        call ut%test(ti)%check(name="unclamped surface degree", group="core_surface", &
            res=nonopen%degree(), expected=[2, 2])
        ti = ti + 1

        call ut%test(ti)%check(name="unclamped surface control-net shape", group="core_surface", &
            res=nonopen%control_count(), expected=[4, 4])
        ti = ti + 1

        call ut%test(ti)%check(name="unclamped surface active domain", group="core_surface", &
            res=[Xt_nonopen(1), Xt_nonopen(size(Xt_nonopen))], expected=[2.0_rk, 4.0_rk], tol=1e-5_rk)
        ti = ti + 1

        pt = [2.5_rk, 3.5_rk]
        call nonopen%basis(pt, Tgc_nonopen)
        call ut%test(ti)%check(name="unclamped surface partition of unity", group="core_surface", &
            res=sum(Tgc_nonopen), expected=1.0_rk, tol=1e-5_rk)
        ti = ti + 1

        pt = [1.5_rk, 2.5_rk]
        call nonopen%basis(pt, Tgc_nonopen)
        call ut%test(ti)%check(name="inactive unclamped surface span basis", group="core_surface", &
            res=sum(Tgc_nonopen), expected=0.0_rk, tol=1e-5_rk)
        ti = ti + 1

        pt = [2.5_rk, 3.5_rk]
        call nonopen%derivative(pt, dTgc_nonopen, Tgc_nonopen, elem=[0, 17])
        call ut%test(ti)%check(name="out-of-domain unclamped surface derivatives", group="core_surface", &
            res=max(maxval(abs(Tgc_nonopen)), maxval(abs(dTgc_nonopen))), expected=0.0_rk, tol=1e-5_rk)
        ti = ti + 1
    end subroutine check_unclamped_domain

    subroutine check_out_of_domain_surface_geometry(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: rational
        real(rk), allocatable :: Xc_out(:,:), Wc_out(:), Xg_out(:), Tgc_out(:)
        real(rk) :: kout(4)

        allocate(Xc_out(4, 3), Wc_out(4))
        Xc_out(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_out(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xc_out(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_out(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Wc_out = [1.0_rk, 0.9_rk, 1.0_rk, 1.0_rk]
        kout = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call rational%define(kout, kout, Xc_out, Wc_out)
        Xg_out = rational%evaluate([-0.25_rk, 0.0_rk])
        call rational%basis([-0.25_rk, 0.0_rk], Tgc_out)

        call ut%test(ti)%check(name="out-of-domain surface geometry", group="core_surface", &
            res=all(abs(Xg_out) <= 1e-5_rk), expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="out-of-domain surface basis", group="core_surface", &
            res=all(abs(Tgc_out) <= 1e-5_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_out_of_domain_surface_geometry

    subroutine check_repeated_knots(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: repeated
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
        call repeated%define(knot_repeated, knot_repeated, Xc_repeated, degree=[2, 2])
        call repeated%sample(counts=[5, 5])
        Xt_repeated = repeated%parameters(1)
        call ut%test(ti)%check(name="repeated-knot surface active domain", group="core_surface", &
            res=[Xt_repeated(1), Xt_repeated(size(Xt_repeated))], expected=[2.0_rk, 4.0_rk], tol=1.0e-10_rk)
        ti = ti + 1

        pt = [2.5_rk, 3.25_rk]
        call repeated%basis(pt, Tgc_repeated)
        call ut%test(ti)%check(name="repeated-knot surface partition of unity", group="core_surface", &
            res=sum(Tgc_repeated), expected=1.0_rk, tol=1.0e-10_rk)
        ti = ti + 1
    end subroutine check_repeated_knots

    subroutine check_uniform_weight_scaling_surface(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface_ref, surface_scaled
        real(rk) :: pt(2)
        real(rk), allocatable :: Xc_scale(:,:), W_scale(:)
        real(rk), allocatable :: Xg_ref(:), Xg_scaled(:), T_ref(:), T_scaled(:), dT_ref(:,:), dT_scaled(:,:)

        allocate(Xc_scale(4, 3), W_scale(4))
        Xc_scale(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_scale(2,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xc_scale(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_scale(4,:) = [2.0_rk, 1.0_rk, 0.5_rk]
        W_scale = [1.0_rk, 0.7_rk, 1.3_rk, 0.9_rk]
        pt = [0.37_rk, 0.61_rk]

        call surface_ref%define(reference_knots, reference_knots, Xc_scale, W_scale)
        call surface_scaled%define(reference_knots, reference_knots, Xc_scale, 1.0e-20_rk*W_scale)
        Xg_ref = surface_ref%evaluate(pt)
        Xg_scaled = surface_scaled%evaluate(pt)
        call surface_ref%derivative(pt, dT_ref, T_ref)
        call surface_scaled%derivative(pt, dT_scaled, T_scaled)

        call ut%test(ti)%check(name="uniform weight scaling surface invariance", group="core_surface", &
            res=maxval(abs(Xg_ref - Xg_scaled)) <= 1.0e-10_rk .and. maxval(abs(T_ref - T_scaled)) <= 1.0e-10_rk .and. &
                maxval(abs(dT_ref - dT_scaled)) <= 1.0e-10_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_uniform_weight_scaling_surface

    subroutine check_derivative_differences(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: patch
        real(rk), allocatable :: Wc_fd(:), T0(:), Tm(:), Tp(:), dT0(:,:), dTm(:,:), dTp(:,:)
        real(rk), allocatable :: d2T0(:,:), d2Tm(:,:), d2Tp(:,:), cfd(:,:), cfd2(:,:)
        real(rk) :: h, pt(2), pm(2), pp(2)
        integer :: dir, variant
        character(8) :: label

        Wc_fd = [1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, &
            1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.2_rk]
        h = 1.0e-6_rk
        pt = [0.5_rk, 0.3_rk]
        do variant = 1, 2
            if (variant == 1) then
                call patch%rectangle(lengths=[5.0_rk, 8.0_rk], counts=[4,4], weights=Wc_fd)
                label = "NURBS"
            else
                call patch%clear()
                call patch%rectangle(lengths=[5.0_rk, 8.0_rk], counts=[4,4])
                label = "B-spline"
            end if
            call patch%derivative2(parameters=pt, d2Tgc=d2T0, dTgc=dT0, Tgc=T0)
            if (variant == 1) then
                allocate(cfd, mold=dT0)
                allocate(cfd2, mold=d2T0)
            end if
            do dir = 1, 2
                pm = pt
                pp = pt
                pm(dir) = pm(dir) - h
                pp(dir) = pp(dir) + h
                call patch%derivative2(parameters=pm, d2Tgc=d2Tm, dTgc=dTm, Tgc=Tm)
                call patch%derivative2(parameters=pp, d2Tgc=d2Tp, dTgc=dTp, Tgc=Tp)
                cfd(:,dir) = (Tp - Tm)/(2.0_rk*h)
                cfd2(:,dir) = reshape((dTp - dTm)/(2.0_rk*h), [size(d2T0,1)])
            end do
            call ut%test(ti)%check(name=trim(label)//" surface first-derivative finite difference", group="core_surface", &
                res=norm2(cfd - dT0), expected=0.0_rk, tol=1.0e-7_rk)
            ti = ti + 1

            call ut%test(ti)%check(name=trim(label)//" surface second-derivative finite difference", group="core_surface", &
                res=norm2(cfd2 - d2T0), expected=0.0_rk, tol=1.0e-6_rk)
            ti = ti + 1
        end do
    end subroutine check_derivative_differences

    subroutine check_unclamped_refinement(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface_ref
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
        call surface_ref%define(knot_ref, knot_ref, Xc_ref, degree=[2, 2])
        call surface_ref%sample(u=Xt_ref, v=Xt_ref)
        Xg_ref = surface_ref%samples()
        call surface_ref%insert_knots(1, [2.5_rk], [1])
        call surface_ref%insert_knots(2, [3.5_rk], [1])
        call surface_ref%sample(u=Xt_ref, v=Xt_ref)
        call ut%test(ti)%check(name="surface knot insertion geometry preservation", group="core_surface", &
            res=maxval(abs(surface_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call surface_ref%remove_knots(1, [2.5_rk], [1])
        call surface_ref%remove_knots(2, [3.5_rk], [1])
        call surface_ref%sample(u=Xt_ref, v=Xt_ref)
        call ut%test(ti)%check(name="surface insertion-removal geometry preservation", group="core_surface", &
            res=maxval(abs(surface_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call surface_ref%elevate_degree(1, 1)
        call surface_ref%elevate_degree(2, 1)
        call surface_ref%sample(counts=[4, 4])
        Xt1_after = surface_ref%parameters(1)
        Xt2_after = surface_ref%parameters(2)
        call ut%test(ti)%check(name="elevated surface direction-one domain", group="core_surface", &
            res=[Xt1_after(1), Xt1_after(size(Xt1_after))], expected=[2.0_rk, 4.0_rk], tol=1.0e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="elevated surface direction-two domain", group="core_surface", &
            res=[Xt2_after(1), Xt2_after(size(Xt2_after))], expected=[2.0_rk, 4.0_rk], tol=1.0e-10_rk)
        ti = ti + 1

        call surface_ref%sample(u=Xt_ref, v=Xt_ref)
        call ut%test(ti)%check(name="surface degree elevation geometry preservation", group="core_surface", &
            res=maxval(abs(surface_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="elevated surface degree", group="core_surface", &
            res=surface_ref%degree(), expected=[3, 3])
        ti = ti + 1
    end subroutine check_unclamped_refinement

    subroutine check_refinement_maps(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: sh0, shr, shfd, shb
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
        call shr%define(knot1_s, knot2_s, Xc_s, Wc_s)
        sh0 = shr
        Xc0 = sh0%control_points()
        ncoord = size(Xc0,2)
        nc0 = size(Xc0,1)
        ndof_old = nc0*ncoord
        call shr%elevate_degree(1, 3, scalar_map=S1)
        call shb%define(sh0%knots(1), sh0%knots(2), Xc0, sh0%stored_weights())
        call shb%elevate_degree(1, 3, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="surface direction-one degree-elevation map", group="core_surface", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S1, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call shr%elevate_degree(2, 2, scalar_map=S2)
        call shb%elevate_degree(2, 2, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="surface direction-two degree-elevation map", group="core_surface", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S2, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        u1 = cad_grid%linspace(0.0_rk, 1.0_rk, 7)
        u1 = u1(2:6)
        u2 = cad_grid%linspace(0.0_rk, 1.0_rk, 6)
        u2 = u2(2:5)
        allocate(r1(size(u1)), source=2)
        allocate(r2(size(u2)), source=1)
        call shr%insert_knots(1, u1, r1, scalar_map=S3)
        call shb%insert_knots(1, u1, r1, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="surface direction-one knot-insertion map", group="core_surface", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S3, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call shr%insert_knots(2, u2, r2, scalar_map=S4)
        call shb%insert_knots(2, u2, r2, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="surface direction-two knot-insertion map", group="core_surface", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S4, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        Bs = matmul(S4, matmul(S3, matmul(S2, S1)))
        B = algebra%kron_eye(Bs, ncoord)
        ndof_new = size(shr%control_points(),1)*ncoord
        allocate(Xp(nc0,ncoord), Xm(nc0,ncoord), Xcp_vec(ndof_new), Xcm_vec(ndof_new), Bfd(ndof_new,ndof_old))
        do idx = 1, ndof_old
            Xp = Xc0
            Xm = Xc0
            ic = (idx - 1)/ncoord + 1
            dc = mod(idx - 1, ncoord) + 1
            Xp(ic,dc) = Xp(ic,dc) + 1.0e-5_rk
            Xm(ic,dc) = Xm(ic,dc) - 1.0e-5_rk
            call shfd%define(sh0%knots(1), sh0%knots(2), Xp, sh0%stored_weights())
            call shfd%elevate_degree(1, 3)
            call shfd%elevate_degree(2, 2)
            call shfd%insert_knots(1, u1, r1)
            call shfd%insert_knots(2, u2, r2)
            Xcp_vec = reshape(transpose(shfd%control_points()), [ndof_new])
            call shfd%define(sh0%knots(1), sh0%knots(2), Xm, sh0%stored_weights())
            call shfd%elevate_degree(1, 3)
            call shfd%elevate_degree(2, 2)
            call shfd%insert_knots(1, u1, r1)
            call shfd%insert_knots(2, u2, r2)
            Xcm_vec = reshape(transpose(shfd%control_points()), [ndof_new])
            Bfd(:,idx) = (Xcp_vec - Xcm_vec) * 5.0e4_rk
        end do
        rel_err = norm2(Bfd - B)/norm2(Bfd)
        call ut%test(ti)%check(name="surface refinement-map finite difference", group="core_surface", &
            res=rel_err, expected=0.0_rk, tol=1.0e-7_rk)
        ti = ti + 1
    end subroutine check_refinement_maps

    subroutine check_control_geometry_projection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: plate
        real(rk), allocatable :: Xp(:,:)

        call plate%rectangle([1.0_rk, 1.0_rk], [2,2])
        Xp = plate%control_points()
        call plate%to_nurbs(Xp, reshape([1, 2, 3, 4], [1,4]))

        call ut%test(ti)%check(name="surface control-to-geometry projection", group="core_surface", &
            res=maxval(abs(plate%samples() - Xp)), expected=0.0_rk, tol=1e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="surface projected visualization connectivity", group="core_surface", &
            res=shape(plate%sample_cells()), expected=[1,4])
        ti = ti + 1
    end subroutine check_control_geometry_projection

    subroutine check_iges_control_net_dimensions(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: sgen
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
        call sgen%define([1, 1], [3, 2], Xgen)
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

        call ut%test(ti)%check(name="surface IGES control-net dimensions", group="core_surface", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_iges_control_net_dimensions

    subroutine check_zero_iteration_surface_outputs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: sproj
        real(rk) :: Xproj(4,3), Xt_out(2), Xg_out(3)

        Xproj(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xproj(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xproj(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xproj(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        call sproj%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xproj)
        call sproj%closest_point([0.2_rk, 0.3_rk, 0.4_rk], 1.0e-12_rk, 0, Xt_out, Xg_out)

        call ut%test(ti)%check(name="zero-iteration surface projection outputs", group="core_surface", &
            res=all(Xt_out >= 0.0_rk .and. Xt_out <= 1.0_rk) .and. all(ieee_is_finite(Xg_out)), expected=.true.)
        ti = ti + 1
    end subroutine check_zero_iteration_surface_outputs

    subroutine check_definition_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: sbad, smod, sstate, sdegree1, sdegree2, satomic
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
        call sbad%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)
        call ut%test(ti)%check(name="surface rejects nonpositive weights", group="core_surface", &
            res=sbad%err%ok, expected=.false.)
        ti = ti + 1

        call ut%test(ti)%check(name="invalid-weight surface rational state", group="core_surface", &
            res=sbad%is_rational(), expected=.false.)
        ti = ti + 1

        call smod%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call smod%set_weights(0.5_rk, 1)
        call ut%test(ti)%check(name="modified surface rational state", group="core_surface", &
            res=smod%is_rational(), expected=.true.)
        ti = ti + 1

        call smod%set_weights(1.0_rk, 1)
        call ut%test(ti)%check(name="restored uniform surface rational state", group="core_surface", &
            res=smod%is_rational(), expected=.false.)
        ti = ti + 1

        call smod%set_weights(-1.0_rk, 1)
        call ut%test(ti)%check(name="surface rejects negative weight modification", group="core_surface", &
            res=smod%err%ok, expected=.false.)
        ti = ti + 1

        Wstate = 1.0_rk
        Wstate(2) = 0.5_rk
        call sstate%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call sstate%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad)
        call ut%test(ti)%check(name="unweighted surface reset clears rational state", group="core_surface", &
            res=sstate%is_rational(), expected=.false.)
        ti = ti + 1

        call sdegree1%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, degree=[1])
        call ut%test(ti)%check(name="surface rejects incomplete degree vector", group="core_surface", &
            res=sdegree1%err%ok, expected=.false.)
        ti = ti + 1

        call sdegree2%define([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1], [-1, -1], [-1, -1])
        call ut%test(ti)%check(name="surface rejects inconsistent parameter metadata", group="core_surface", &
            res=sdegree2%err%ok, expected=.false.)
        ti = ti + 1

        call satomic%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call satomic%define([0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xnew, Wbad6, degree=[2, 1])
        rejected = .not. satomic%err%ok
        call satomic%err%reset()
        preserved = 0
        if (rejected .and. all(satomic%control_count() == [2, 2]) .and. all(satomic%degree() == [1, 1])) then
            Xkeep = satomic%control_points()
            if (size(Xkeep, 1) == size(Xbad, 1) .and. size(Xkeep, 2) == size(Xbad, 2)) then
                if (maxval(abs(Xkeep - Xbad)) <= 1.0e-12_rk .and. satomic%is_rational()) preserved = 1
            end if
        end if
        call ut%test(ti)%check(name="failed surface reset preserves object state", group="core_surface", &
            res=preserved, expected=1)
        ti = ti + 1
    end subroutine check_definition_validation

    subroutine check_rejected_refinement(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: sinsert, sremove, selev
        real(rk) :: knot_bad(4), Xc_bad(4,3)

        knot_bad = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        Xc_bad = 0.0_rk
        Xc_bad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_bad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        call sinsert%define(knot_bad, knot_bad, Xc_bad)
        call sinsert%insert_knots(1, [0.5_rk], [3])
        call ut%test(ti)%check(name="surface rejects excessive knot insertion", group="core_surface", &
            res=sinsert%err%ok, expected=.false.)
        ti = ti + 1

        call sremove%define(knot_bad, knot_bad, Xc_bad)
        call sremove%remove_knots(1, [0.5_rk], [1])
        call ut%test(ti)%check(name="surface rejects absent knot removal", group="core_surface", &
            res=sremove%err%ok, expected=.false.)
        ti = ti + 1

        call selev%define(knot_bad, knot_bad, Xc_bad)
        call selev%elevate_degree(1, -1)
        call ut%test(ti)%check(name="surface rejects negative degree elevation", group="core_surface", &
            res=selev%err%ok, expected=.false.)
        ti = ti + 1
    end subroutine check_rejected_refinement

    subroutine check_unset_queries(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: sempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = sempty%multiplicity(1)
        call ut%test(ti)%check(name="unset surface multiplicity getter", group="core_surface", &
            res=size(ivals), expected=0)
        ti = ti + 1

        ivals = sempty%continuity(2)
        call ut%test(ti)%check(name="unset surface continuity getter", group="core_surface", &
            res=size(ivals), expected=0)
        ti = ti + 1

        ivals = sempty%multiplicity(3)
        call ut%test(ti)%check(name="surface invalid-direction multiplicity getter", group="core_surface", &
            res=size(ivals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="surface invalid-direction control-count getter", group="core_surface", &
            res=sempty%control_count(3), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="surface invalid-direction degree getter", group="core_surface", &
            res=sempty%degree(3), expected=0)
        ti = ti + 1

        rmat = sempty%control_points()
        call ut%test(ti)%check(name="unset surface control-net getter", group="core_surface", &
            res=size(rmat), expected=0)
        ti = ti + 1

        rvals = sempty%control_points(1)
        call ut%test(ti)%check(name="unset surface control-point getter", group="core_surface", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset surface control-coordinate getter", group="core_surface", &
            res=sempty%control_points(1, 1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        rmat = sempty%samples()
        call ut%test(ti)%check(name="unset surface geometry getter", group="core_surface", &
            res=size(rmat), expected=0)
        ti = ti + 1

        rvals = sempty%samples(1)
        call ut%test(ti)%check(name="unset surface geometry-point getter", group="core_surface", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset surface geometry-coordinate getter", group="core_surface", &
            res=sempty%samples(1, 1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        rvals = sempty%stored_weights()
        call ut%test(ti)%check(name="unset surface weight-vector getter", group="core_surface", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset surface weight getter", group="core_surface", &
            res=sempty%weight(1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        rvals = sempty%parameters(1)
        call ut%test(ti)%check(name="unset surface parameter-vector getter", group="core_surface", &
            res=size(rvals), expected=0)
        ti = ti + 1

        rvals = sempty%parameters(3)
        call ut%test(ti)%check(name="surface invalid-direction parameter getter", group="core_surface", &
            res=size(rvals), expected=0)
        ti = ti + 1

        rvals = sempty%knots(1)
        call ut%test(ti)%check(name="unset surface knot-vector getter", group="core_surface", &
            res=size(rvals), expected=0)
        ti = ti + 1

        rvals = sempty%knots(3)
        call ut%test(ti)%check(name="surface invalid-direction knot-vector getter", group="core_surface", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset surface knot getter", group="core_surface", &
            res=sempty%knots(1, 1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="surface invalid-direction knot getter", group="core_surface", &
            res=sempty%knots(3, 1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        rvals = sempty%evaluate([0.0_rk, 0.0_rk])
        call ut%test(ti)%check(name="unset surface geometry computation", group="core_surface", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset surface geometry-grid shape", group="core_surface", &
            res=sempty%sample_count(), expected=[0, 0])
        ti = ti + 1

        call ut%test(ti)%check(name="unset surface control-net shape", group="core_surface", &
            res=sempty%control_count(), expected=[0, 0])
        ti = ti + 1

        call ut%test(ti)%check(name="unset surface degree vector", group="core_surface", &
            res=sempty%degree(), expected=[0, 0])
        ti = ti + 1
    end subroutine check_unset_queries

    subroutine check_derivative_orders(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: surface_derivative_order_00(2) = [0,0]
        integer, parameter :: surface_derivative_order_11(2) = [1,1]
        integer, parameter :: surface_derivative_order_32(2) = [3,2]
        type(surface_t) :: rational_order, bspline_order, active_surface, empty_active
        real(rk) :: Xc_order(4,3), Wc_order(4), expected_order(4), magnitude
        real(rk) :: Xc_active(9,3), Wc_active(9)
        real(rk), allocatable :: Dgc_order(:), Dgc_order_vector(:,:), Dgc_bspline(:)
        real(rk), allocatable :: Dgc_active(:), Dgc_active_vector(:,:), Dgc_dense_active(:), Dgc_reconstructed(:), Dgc_empty(:)
        integer, allocatable :: first_vector(:,:)
        integer :: first_active(2), l1, l2, i1, i2

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk]
        call rational_order%define(&
            knots_u = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knots_v = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            points    = Xc_order,&
            weights    = Wc_order)
        call bspline_order%define(&
            knots_u = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knots_v = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            points    = Xc_order)
        magnitude = 144.0_rk/((1.25_rk**4)*(1.8_rk**3))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude]
        call rational_order%derivative_order(&
            parameters    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order)
        call ut%test(ti)%check(name="rational surface mixed derivative", group="core_surface", &
            res=Dgc_order, expected=expected_order, tol=512.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call rational_order%derivative_order(&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_order_vector,&
            u   = [0.25_rk,0.5_rk],&
            v   = [0.4_rk])
        call ut%test(ti)%check(name="rational surface vector derivative", group="core_surface", &
            res=Dgc_order_vector(1,:), expected=expected_order, tol=512.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call rational_order%derivative_order_active(&
            parameters           = [0.25_rk,0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        call ut%test(ti)%check(name="active rational surface mixed derivative", group="core_surface", &
            res=Dgc_active, expected=expected_order, tol=512.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call ut%test(ti)%check(name="active surface first basis indices", group="core_surface", &
            res=first_active, expected=[1,1])
        ti = ti + 1

        call rational_order%derivative_order_active(&
            u          = [0.25_rk,0.5_rk],&
            v          = [0.4_rk],&
            order        = surface_derivative_order_32,&
            first_active = first_vector,&
            Dgc          = Dgc_active_vector)
        call ut%test(ti)%check(name="active surface vector derivative ordering", group="core_surface", &
            res=Dgc_active_vector(:,1), expected=expected_order, tol=512.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call bspline_order%derivative_order(&
            parameters    = [0.25_rk,0.4_rk],&
            order = surface_derivative_order_32,&
            Dgc   = Dgc_bspline)
        call ut%test(ti)%check(name="B-spline surface derivative above degree", group="core_surface", &
            res=Dgc_bspline, expected=[0.0_rk,0.0_rk,0.0_rk,0.0_rk], tol=32.0_rk*epsilon(1.0_rk))
        ti = ti + 1

        Xc_active = 0.0_rk
        Wc_active = [1.0_rk,1.1_rk,0.9_rk,1.3_rk,0.8_rk,1.2_rk,0.7_rk,1.4_rk,1.05_rk]
        call active_surface%define(&
            knots_u = [0.0_rk,0.0_rk,0.35_rk,1.0_rk,1.0_rk],&
            knots_v = [0.0_rk,0.0_rk,0.7_rk,1.0_rk,1.0_rk],&
            points    = Xc_active,&
            weights    = Wc_active)
        call active_surface%derivative_order(&
            parameters    = [0.8_rk,0.2_rk],&
            order = surface_derivative_order_11,&
            Dgc   = Dgc_dense_active)
        call active_surface%derivative_order_active(&
            parameters           = [0.8_rk,0.2_rk],&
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
        call ut%test(ti)%check(name="active surface derivative reconstruction", group="core_surface", &
            res=Dgc_reconstructed, &
            expected=Dgc_dense_active, tol=256.0_rk*epsilon(1.0_rk)*max(1.0_rk,maxval(abs(Dgc_dense_active))))
        ti = ti + 1

        call ut%test(ti)%check(name="active surface derivative storage reduction", group="core_surface", &
            res=size(Dgc_active) < size(Dgc_dense_active), expected=.true.)
        ti = ti + 1

        call empty_active%derivative_order_active(&
            parameters           = [0.5_rk,0.5_rk],&
            order        = surface_derivative_order_00,&
            first_active = first_active,&
            Dgc          = Dgc_empty)
        call ut%test(ti)%check(name="unset surface active derivative", group="core_surface", &
            res=size(Dgc_empty), expected=0)
        ti = ti + 1
    end subroutine check_derivative_orders

    subroutine check_element_invariants(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)

        integer, parameter :: surface_quadrature_order_01(2) = [0,1]
        integer, parameter :: surface_quadrature_order_11(2) = [1,1]
        type(surface_t) :: surface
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
        call surface%define(&
            knots_u  = hessian_knot,&
            knots_v  = hessian_knot,&
            points     = Xc2,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            quadrature_order      = surface_quadrature_order_11)
        call ut%test(ti)%check(name="ansatz Hessian diagnostic", group="core_surface", &
            res=surface%err%ok, expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian xx scaling", group="core_surface", &
            res=d2T_dX2(1,1,1), expected=0.125_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian xy scaling", group="core_surface", &
            res=d2T_dX2(1,1,2), expected=1.0_rk/6.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian yy scaling", group="core_surface", &
            res=d2T_dX2(1,2,2), expected=1.0_rk/18.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian symmetry", group="core_surface", &
            res=maxval(abs(d2T_dX2(:,1,2)-d2T_dX2(:,2,1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian partition", group="core_surface", &
            res=maxval(abs(sum(d2T_dX2,dim=1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz positive measure", group="core_surface", &
            res=dA > 0.0_rk, expected=.true.)
        ti = ti + 1

        call surface%clear()
        call surface%define(&
            knots_u  = hessian_knot,&
            knots_v  = hessian_knot,&
            points     = Xc2,&
            weights     = hessian_Wc,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            quadrature_order      = surface_quadrature_order_11)
        call ut%test(ti)%check(name="rational ansatz partition", group="core_surface", &
            res=sum(T), expected=1.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz gradient partition", group="core_surface", &
            res=maxval(abs(sum(dT_dX,dim=1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz Hessian partition", group="core_surface", &
            res=maxval(abs(sum(d2T_dX2,dim=1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz Hessian symmetry", group="core_surface", &
            res=maxval(abs(d2T_dX2(:,1,2)-d2T_dX2(:,2,1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz x chain rule", group="core_surface", &
            res=sum(d2T_dX2(:,1,1)*Xc2(:,1)), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz y chain rule", group="core_surface", &
            res=sum(d2T_dX2(:,2,2)*Xc2(:,2)), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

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
        call surface%clear()
        call surface%define(&
            knots_u  = hessian_knot,&
            knots_v  = hessian_knot,&
            points     = Xc3,&
            degree = [2,2])
        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            quadrature_order      = surface_quadrature_order_11)
        call ut%test(ti)%check(name="embedded ansatz Hessian symmetry", group="core_surface", &
            res=maxval(abs(d2T_dX2(:,1,2)-d2T_dX2(:,2,1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="embedded ansatz normal component", group="core_surface", &
            res=maxval(abs(d2T_dX2(:,:,3))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="embedded ansatz normal symmetry", group="core_surface", &
            res=maxval(abs(d2T_dX2(:,3,:))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="embedded ansatz chain rule", group="core_surface", &
            res=maxval(abs([ sum(d2T_dX2(:,1,1)*Xc3(:,1)), sum(d2T_dX2(:,1,2)*Xc3(:,1)), sum(d2T_dX2(:,2,2)*Xc3(:,1)),&
                sum(d2T_dX2(:,1,1)*Xc3(:,2)), sum(d2T_dX2(:,1,2)*Xc3(:,2)), sum(d2T_dX2(:,2,2)*Xc3(:,2))])), &
            expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call surface%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dA          = dA,&
            quadrature_order      = surface_quadrature_order_01)
        call ut%test(ti)%check(name="ansatz invalid quadrature", group="core_surface", &
            res=.not. surface%err%ok .and. size(T) == 0 .and. size(dT_dX) == 0 .and. size(d2T_dX2) == 0 .and. abs(dA) <= &
                tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_element_invariants

    subroutine check_mixed_knot_families(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: INVARIANT_TOL = 4096.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: REFINEMENT_TOL = 2.0e-10_rk

        integer, parameter :: surface_quadrature_order_33(2) = [3,3]
        real(rk), parameter :: FIT_TOL = 3.0e-6_rk
        type(surface_t) :: family_surface, refined_surface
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
        call family_surface%define(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call family_surface%sample(counts=[7, 7])
        Xt1 = family_surface%parameters(1)
        Xt2 = family_surface%parameters(2)
        call cad_grid%ndgrid(Xt1, Xt2, Xt_grid)
        Xg_reference = family_surface%samples()
        call ut%test(ti)%check(name="mixed knot families finite geometry", group="core_surface", &
            res=all(ieee_is_finite(Xg_reference)), expected=.true.)
        ti = ti + 1

        elem = family_surface%sample_cells()
        call ut%test(ti)%check(name="mixed knot families create connectivity", group="core_surface", &
            res=size(elem,1), expected=36)
        ti = ti + 1

        call family_surface%basis(counts=[3, 3], Tgc=Tgrid)
        elem = family_surface%sample_cells()
        call ut%test(ti)%check(name="mixed knot families basis connectivity", group="core_surface", &
            res=size(elem,1), expected=36)
        ti = ti + 1

        active1 = splines%active_knots(family_knot1,6,2)
        active2 = splines%active_knots(family_knot2,6,2)
        xi = [0.5_rk*(active1(1)+active1(2)), 0.5_rk*(active2(1)+active2(2))]
        call family_surface%basis(xi, T)
        call ut%test(ti)%check(name="mixed knot families partition", group="core_surface", &
            res=sum(T), expected=1.0_rk, tol=INVARIANT_TOL)
        ti = ti + 1

        elem = family_surface%elements()
        call ut%test(ti)%check(name="mixed knot families element count", group="core_surface", &
            res=size(elem,1), expected=splines%active_span_count(family_knot1,6,2)*splines%active_span_count(family_knot2,6,2))
        ti = ti + 1

        call family_surface%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT_dX,&
            dA       = dA,&
            quadrature_order   = surface_quadrature_order_33)
        call ut%test(ti)%check(name="mixed knot families ansatz", group="core_surface", &
            res=dA > 0.0_rk, expected=.true.)
        ti = ti + 1

        call refined_surface%define(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%insert_knots(1, [xi(1)], [1])
        call refined_surface%insert_knots(2, [xi(2)], [1])
        call refined_surface%sample(parameters=Xt_grid)
        Xg_family = refined_surface%samples()
        call ut%test(ti)%check(name="mixed knot families insertion", group="core_surface", &
            res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
        ti = ti + 1

        call refined_surface%remove_knots(1, [xi(1)], [1])
        call refined_surface%remove_knots(2, [xi(2)], [1])
        call refined_surface%sample(parameters=Xt_grid)
        Xg_family = refined_surface%samples()
        call ut%test(ti)%check(name="mixed knot families removal", group="core_surface", &
            res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
        ti = ti + 1

        call refined_surface%define(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%elevate_degree(1,1)
        call refined_surface%elevate_degree(2,1)
        call refined_surface%sample(parameters=Xt_grid)
        Xg_family = refined_surface%samples()
        call ut%test(ti)%check(name="mixed knot families elevation", group="core_surface", &
            res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
        ti = ti + 1

        ndata = [size(Xt1),size(Xt2)]
        call refined_surface%define(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%fit_bspline(Xt_grid, Xg_reference, ndata)
        call refined_surface%sample(parameters=Xt_grid)
        Xg_family = refined_surface%samples()
        fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))
        call ut%test(ti)%check(name="mixed knot families B-spline fit", group="core_surface", &
            res=fit_error, expected=0.0_rk, tol=FIT_TOL)
        ti = ti + 1

        call refined_surface%define(family_knot1, family_knot2, family_Xc, degree=[2,2])
        call refined_surface%fit_nurbs(&
            parameters    = Xt_grid,&
            points = Xg_reference,&
            counts = ndata,&
            max_iterations = 30,&
            tolerance   = sqrt(epsilon(1.0_rk)))
        call refined_surface%sample(parameters=Xt_grid)
        Xg_family = refined_surface%samples()
        fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))
        call ut%test(ti)%check(name="mixed knot families NURBS fit", group="core_surface", &
            res=fit_error, expected=0.0_rk, tol=FIT_TOL)
        ti = ti + 1
    end subroutine check_mixed_knot_families

    subroutine check_full_break_elevation_geometry(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: full_break_surface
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

        call full_break_surface%define(knot1_full, knot2_full, Xc_full, Wc_full, degree=[2,1])
        call full_break_surface%sample(parameters=Xt_eval)
        Xg_before = full_break_surface%samples()
        call full_break_surface%elevate_degree(1,1)
        call full_break_surface%sample(parameters=Xt_eval)
        Xg_after = full_break_surface%samples()

        call ut%test(ti)%check(name="full-break elevation geometry", group="core_surface", &
            res=Xg_after, expected=Xg_before, tol=2.0e-11_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="full-break elevation degree", group="core_surface", &
            res=full_break_surface%degree(), expected=[3,1])
        ti = ti + 1
    end subroutine check_full_break_elevation_geometry

    subroutine check_tiny_elements(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: NGAUSS(2) = [2,2]
        real(rk), parameter :: H = 1.0e-10_rk
        type(surface_t) :: tiny_surface_2d, tiny_surface_3d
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
        call tiny_surface_2d%define(linear_knot, linear_knot, Xc2_tiny, degree=[1,1])
        call tiny_surface_2d%ansatz(1, 1, T, dT_dX, dA, quadrature_order=NGAUSS)
        call ut%test(ti)%check(name="tiny planar ansatz diagnostic", group="core_surface", &
            res=tiny_surface_2d%err%ok, expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="tiny planar ansatz measure", group="core_surface", &
            res=dA > 0.0_rk, expected=.true.)
        ti = ti + 1

        call tiny_surface_2d%area(area, quadrature_order=NGAUSS)
        call ut%test(ti)%check(name="tiny planar area", group="core_surface", &
            res=area/(H*H), expected=1.0_rk, tol=2.0e-12_rk)
        ti = ti + 1

        call tiny_surface_3d%define(linear_knot, linear_knot, Xc3_tiny, degree=[1,1])
        call tiny_surface_3d%ansatz(1, 1, T, dT_dX, dA, quadrature_order=NGAUSS)
        call ut%test(ti)%check(name="tiny embedded ansatz diagnostic", group="core_surface", &
            res=tiny_surface_3d%err%ok, expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="tiny embedded ansatz measure", group="core_surface", &
            res=dA > 0.0_rk, expected=.true.)
        ti = ti + 1

        call tiny_surface_3d%area(area, quadrature_order=NGAUSS)
        call ut%test(ti)%check(name="tiny embedded area", group="core_surface", &
            res=area/(H*H), expected=1.0_rk, tol=2.0e-12_rk)
        ti = ti + 1
    end subroutine check_tiny_elements

    subroutine make_periodic_surface(patch, rational, wrap)
        type(surface_t), intent(out) :: patch
        logical, intent(in) :: rational
        logical, optional, intent(in) :: wrap(2)
        real(rk), parameter :: knots(9) = [0, 1, 2, 3, 4, 5, 6, 7, 8]
        real(rk), parameter :: linear(4) = [0, 0, 1, 1]
        real(rk), parameter :: ring(6,2) = reshape([1, 0, -1, 0, 1, 0, 0, 1, 0, -1, 0, 1], [6,2])
        real(rk), parameter :: ring_weights(6) = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        real(rk) :: points(12,3), weights(12)
        integer :: layer, first

        do layer = 0, 1
            first = 6*layer + 1
            points(first:first+5, 1:2) = ring
            points(first:first+5, 3) = real(layer, rk)
            weights(first:first+5) = ring_weights
        end do
        if (rational) then
            call patch%define(knots, linear, points, weights, degree=[2, 1], wrap_parameters=wrap)
        else
            call patch%define(knots, linear, points, degree=[2, 1], wrap_parameters=wrap)
        end if
    end subroutine make_periodic_surface

    subroutine check_periodic_parameters(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: PERIODIC_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(surface_t) :: periodic_surface
        real(rk), allocatable :: T_start(:), T_wrapped(:), dT_start(:,:), dT_wrapped(:,:)

        call make_periodic_surface(periodic_surface, rational=.true., wrap=[.true., .false.])
        call ut%test(ti)%check(name="periodic surface parameter wrapping", group="core_surface", &
            res=periodic_surface%parameter_wrapping(1), expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="bounded surface second direction", group="core_surface", &
            res=periodic_surface%parameter_wrapping(2), expected=.false.)
        ti = ti + 1

        call ut%test(ti)%check(name="wrapped periodic NURBS surface geometry", group="core_surface", &
            res=periodic_surface%evaluate([10.75_rk,0.35_rk]), &
            expected=periodic_surface%evaluate([2.75_rk,0.35_rk]), tol=PERIODIC_TOL)
        ti = ti + 1

        call periodic_surface%derivative([2.75_rk,0.35_rk], dT_start, T_start)
        call periodic_surface%derivative([-1.25_rk,0.35_rk], dT_wrapped, T_wrapped)
        call ut%test(ti)%check(name="wrapped periodic NURBS surface basis", group="core_surface", &
            res=T_wrapped, expected=T_start, tol=PERIODIC_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="wrapped periodic NURBS surface derivatives", group="core_surface", &
            res=dT_wrapped, expected=dT_start, tol=PERIODIC_TOL)
        ti = ti + 1

        call periodic_surface%insert_knots(1, [3.5_rk], [1])
        call ut%test(ti)%check(name="parameter wrapping after surface refinement", group="core_surface", &
            res=periodic_surface%parameter_wrapping(1), expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="periodic surface refinement wrapping", group="core_surface", &
            res=periodic_surface%evaluate([10.75_rk,0.35_rk]), &
            expected=periodic_surface%evaluate([2.75_rk,0.35_rk]), tol=PERIODIC_TOL)
        ti = ti + 1
    end subroutine check_periodic_parameters

    subroutine check_periodic_surface_iges(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: periodic_surface
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call make_periodic_surface(periodic_surface, rational=.true., wrap=[.true., .false.])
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

        call ut%test(ti)%check(name="periodic surface IGES properties", group="core_surface", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_periodic_surface_iges

    subroutine check_copied_surface_export(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: vtkfile = "forcad_test_surface_Xth_in_Xg.vtk"
        character(len=*), parameter :: vtk_header = "# vtk DataFile Version 2.0"
        type(surface_t) :: export_surface, copied_surface
        real(rk) :: linear_knot(4), export_Xc(4,3)
        character(len=len(vtk_header)) :: actual_header
        integer :: file_unit, io_status
        logical :: file_exists

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        export_Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        export_Xc(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        export_Xc(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        export_Xc(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        call export_surface%define(linear_knot, linear_knot, export_Xc, degree=[1,1])
        copied_surface = export_surface
        call export_surface%set_control_points(5.0_rk, 1, 1)
        call ut%test(ti)%check(name="surface intrinsic assignment deep copy", group="core_surface", &
            res=copied_surface%control_points(1,1), expected=0.0_rk, tol=0.0_rk)
        ti = ti + 1

        open(newunit=file_unit, file=output_dir//vtkfile, status="replace")
        close(file_unit, status="delete")
        call copied_surface%export_mapped_parameters(output_dir//vtkfile, res=3)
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
        call ut%test(ti)%check(name="surface export Xth in Xg", group="core_surface", &
            res=file_exists .and. io_status == 0 .and. actual_header == vtk_header, expected=.true.)
        ti = ti + 1
    end subroutine check_copied_surface_export

    subroutine check_rejects_geometry_changing(ut, ti)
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
        type(surface_t) :: surface
        real(rk), allocatable :: knot_after(:), Xc_after(:,:)
        logical :: preserved

        call surface%define(knot1, knot2, Xc)
        call surface%remove_knots(1, [0.5_rk], [1])

        knot_after = surface%knots(1)
        Xc_after = surface%control_points()
        preserved = surface%err%ok .and. size(knot_after) == size(knot1) .and. &
            size(Xc_after,1) == size(Xc,1) .and. size(Xc_after,2) == size(Xc,2)
        if (preserved) preserved = maxval(abs(knot_after-knot1)) <= epsilon(1.0_rk) .and. &
            maxval(abs(Xc_after-Xc)) <= epsilon(1.0_rk)

        call ut%test(ti)%check(name="surface rejects geometry-changing removal", group="core_surface", &
            res=preserved, expected=.true.)
        ti = ti + 1
    end subroutine check_rejects_geometry_changing

    subroutine check_define_clears_old_surface(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface

        call surface%rectangle([1.0_rk,1.0_rk], [2,2])
        call surface%define(&
            breaks_u    = [0.0_rk,0.5_rk,1.0_rk],&
            breaks_v    = [0.0_rk,0.5_rk,1.0_rk],&
            degree      = [2,2],&
            continuity_u = [-1,1,-1],&
            continuity_v = [-1,1,-1])

        call ut%test(ti)%check(name="define clears old surface controls", group="core_surface", &
            res=size(surface%control_points(),1), expected=0)
        ti = ti + 1
    end subroutine check_define_clears_old_surface

    subroutine check_wrapped_open_surface_iges(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: filename = "forcad_wrapped_open_surface.iges"
        type(surface_t) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk], [4,3])
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call surface%define(&
            knots_u           = knot,&
            knots_v           = knot,&
            points              = Xc,&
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

        call ut%test(ti)%check(name="wrapped open surface IGES properties", group="core_surface", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_wrapped_open_surface_iges

    subroutine check_clamped_ring_iges_properties(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: filename = "forcad_closed_ring.iges"
        type(surface_t) :: surface
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call surface%ring([0.0_rk,0.0_rk,0.0_rk], 1.0_rk, 2.0_rk)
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

        call ut%test(ti)%check(name="clamped ring IGES properties", group="core_surface", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_clamped_ring_iges_properties

    subroutine check_surface_directional_topology(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface

        call make_periodic_surface(surface, rational=.true.)

        call ut%test(ti)%check(name="surface directional topology", group="core_surface", &
            res=surface%parameter_topology(1) == "periodic" .and. &
                surface%parameter_topology(2) == "bounded", expected=.true.)
        ti = ti + 1
    end subroutine check_surface_directional_topology

    subroutine check_surface_periodic_dof_map(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface
        integer, parameter :: expected_map(12) = [1,2,3,4,1,2,5,6,7,8,5,6]
        integer, allocatable :: map(:)

        call make_periodic_surface(surface, rational=.false.)
        map = surface%dof_map()

        call ut%test(ti)%check(name="surface periodic DOF map", group="core_surface", &
            res=map, expected=expected_map)
        ti = ti + 1
    end subroutine check_surface_periodic_dof_map

    subroutine check_elevated_periodic_topology(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface

        call make_periodic_surface(surface, rational=.true.)
        call surface%elevate_degree(1, 1)

        call ut%test(ti)%check(name="surface elevated periodic topology", group="core_surface", &
            res=surface%parameter_topology(1) == "periodic", expected=.true.)
        ti = ti + 1
    end subroutine check_elevated_periodic_topology

    subroutine check_periodic_elevation_geometry(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 32768.0_rk*epsilon(1.0_rk)
        type(surface_t) :: surface
        real(rk), parameter :: Xt(2,5) = reshape([&
            2.0_rk,0.0_rk,2.2_rk,0.3_rk,3.1_rk,0.5_rk,&
            4.4_rk,0.7_rk,6.0_rk,1.0_rk], [2,5])
        real(rk) :: actual(5,3), expected(5,3)
        integer :: i

        call make_periodic_surface(surface, rational=.true.)
        do i = 1, size(Xt,2)
            expected(i,:) = surface%evaluate(Xt(:,i))
        end do
        call surface%elevate_degree(1, 1)
        do i = 1, size(Xt,2)
            actual(i,:) = surface%evaluate(Xt(:,i))
        end do

        call ut%test(ti)%check(name="surface periodic elevation geometry", group="core_surface", &
            res=actual, expected=expected, tol=tol)
        ti = ti + 1
    end subroutine check_periodic_elevation_geometry

    subroutine check_nonremovable_periodic_surface(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface
        integer, allocatable :: removed(:)

        call make_periodic_surface(surface, rational=.false.)
        call surface%remove_knots(1, [4.0_rk], [1],removed)

        call ut%test(ti)%check(name="nonremovable periodic surface preserves topology", group="core_surface", &
            res=surface%err%ok .and. all(removed==0) .and. surface%parameter_topology(1)=="periodic", expected=.true.)
        ti = ti + 1
    end subroutine check_nonremovable_periodic_surface

    subroutine check_mapping_policy(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: degree(2) = 1, order(2) = 1
        type(surface_t) :: patch
        real(rk), allocatable :: basis(:), gradient(:, :), second(:, :, :)
        real(rk) :: measure

        ! Swapping the first two axes inverts the unit surface.
        call patch%define(reference_knots, reference_knots, unit_points(:, [2, 1]), degree=degree)
        call patch%ansatz(1, 1, basis, gradient, measure, quadrature_order=order, d2Tgc_dXg2=second, strict=.true.)
        call ut%test(ti)%check(name="strict surface rejects inversion", group="core_surface", &
            res=.not. patch%err%ok .and. abs(measure) <= tiny(1.0_rk) .and. &
                maxval(abs(gradient)) <= tiny(1.0_rk) .and. maxval(abs(second)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1

        call patch%err%reset()
        call patch%ansatz(1, 1, basis, gradient, measure, quadrature_order=order)
        call ut%test(ti)%check(name="surface default measures inversion", group="core_surface", &
            res=patch%err%ok .and. measure > 0.0_rk .and. all(ieee_is_finite(gradient)), expected=.true.)
        ti = ti + 1

        call patch%define(reference_knots, reference_knots, unit_points, degree=degree)
        call patch%ansatz(1, 1, basis, gradient, measure, quadrature_order=order, strict=.true.)
        call ut%test(ti)%check(name="strict surface accepts orientation", group="core_surface", &
            res=patch%err%ok .and. measure > 0.0_rk .and. all(ieee_is_finite(gradient)), expected=.true.)
        ti = ti + 1
    end subroutine check_mapping_policy

    subroutine check_put_nurbs_surface_cache(ut, ti)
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
        type(surface_t) :: surface
        real(rk), allocatable :: Xt1(:), Xt2(:), Xg(:,:)
        integer, allocatable :: elem(:,:)
        real(rk) :: nearest_Xg(2), nearest_Xt(2)
        integer :: id

        call surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc,&
            degree = [1,1])
        call surface%sample(counts=[4, 3])
        call surface%to_nurbs(X)
        call surface%nearest_sample(&
            point   = [1.0_rk,0.25_rk],&
            position = nearest_Xg,&
            parameters = nearest_Xt,&
            id         = id)
        Xt1 = surface%parameters(1)
        Xt2 = surface%parameters(2)
        Xg = surface%samples()
        elem = surface%sample_cells()

        call ut%test(ti)%check(name="to_nurbs surface cache replacement", group="core_surface", &
            res=surface%err%ok .and. all(surface%sample_count() == [3,1]) .and. &
                size(Xt1) == 0 .and. size(Xt2) == 0 .and. &
                all(shape(Xg) == [3,2]) .and. all(shape(elem) == [0,4]) .and. &
                id == 2 .and. maxval(abs(nearest_Xt-[1.0_rk,0.25_rk])) <= tol .and. &
                maxval(abs(nearest_Xg-[1.0_rk,0.25_rk])) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_put_nurbs_surface_cache

    subroutine check_nurbs_fit_maxit_rollback(ut, ti)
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
        type(surface_t) :: surface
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

        call surface%define(&
            knots_u  = knot1,&
            knots_v  = knot2,&
            points     = Xc,&
            degree = [2,1])
        call surface%fit_nurbs(&
            parameters       = Xt,&
            points    = Xdata,&
            counts    = [9,2],&
            max_iterations    = 2,&
            tolerance      = 0.0_rk,&
            damping      = 0.0_rk,&
            weight_regularization = 0.0_rk)
        fit_failed = .not. surface%err%ok
        call surface%err%reset()
        Wc = surface%stored_weights()

        call ut%test(ti)%check(name="surface NURBS fit maxit rollback", group="core_surface", &
            res=fit_failed .and. size(Wc) == 8 .and. &
                maxval(abs(Wc-1.0_rk)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_nurbs_fit_maxit_rollback

    subroutine check_projected_boundary_descent(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        type(surface_t) :: surface
        real(rk) :: nearest_Xt(2), nearest_Xg(2)

        call surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc,&
            degree = [1,1])
        call surface%closest_point(&
            point   = [-1.0_rk,0.37_rk],&
            tolerance        = tol,&
            max_iterations      = 5,&
            parameters = nearest_Xt,&
            position = nearest_Xg)

        call ut%test(ti)%check(name="surface projected boundary descent", group="core_surface", &
            res=surface%err%ok .and. &
                maxval(abs(nearest_Xt-[0.0_rk,0.37_rk])) <= tol .and. &
                maxval(abs(nearest_Xg-[0.0_rk,0.37_rk])) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_projected_boundary_descent

    subroutine check_projective_scale_invariance(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 8192.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.2_rk,-0.1_rk,0.3_rk], [4,3])
        real(rk), parameter :: Wc(4) = [1.0_rk,2.0_rk,3.0_rk,4.0_rk]
        type(surface_t) :: reference, small_scale, large_scale
        real(rk), allocatable :: Xg_ref(:), Xg_small(:), Xg_large(:)
        real(rk), allocatable :: T_ref(:), T_small(:), T_large(:)
        real(rk), allocatable :: dT_ref(:,:), dT_small(:,:), dT_large(:,:)
        real(rk), allocatable :: d2T_ref(:,:), d2T_small(:,:), d2T_large(:,:)

        call reference%define(knot, knot, Xc, Wc, degree=[1,1])
        call small_scale%define(knot, knot, Xc, 1.0e-200_rk*Wc, degree=[1,1])
        call large_scale%define(knot, knot, Xc, 1.0e200_rk*Wc, degree=[1,1])
        Xg_ref = reference%evaluate([0.37_rk,0.61_rk])
        Xg_small = small_scale%evaluate([0.37_rk,0.61_rk])
        Xg_large = large_scale%evaluate([0.37_rk,0.61_rk])
        call reference%derivative2([0.37_rk,0.61_rk], d2T_ref, dT_ref, T_ref)
        call small_scale%derivative2([0.37_rk,0.61_rk], d2T_small, dT_small, T_small)
        call large_scale%derivative2([0.37_rk,0.61_rk], d2T_large, dT_large, T_large)

        call ut%test(ti)%check(name="surface projective-scale invariance", group="core_surface", &
            res=reference%err%ok .and. small_scale%err%ok .and. &
                large_scale%err%ok .and. all(ieee_is_finite(Xg_small)) .and. &
                all(ieee_is_finite(Xg_large)) .and. &
                maxval(abs(Xg_small-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_large-Xg_ref)) <= tol .and. &
                maxval(abs(T_small-T_ref)) <= tol .and. &
                maxval(abs(T_large-T_ref)) <= tol .and. &
                maxval(abs(dT_small-dT_ref)) <= tol .and. &
                maxval(abs(dT_large-dT_ref)) <= tol .and. &
                maxval(abs(d2T_small-d2T_ref)) <= tol .and. &
                maxval(abs(d2T_large-d2T_ref)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_projective_scale_invariance

    subroutine check_area_weight_scale_invariance(ut, ti)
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
        type(surface_t) :: reference, small_scale, large_scale
        real(rk) :: area_ref, area_small, area_large

        call reference%define(knot, knot, Xc, Wc, degree=[1,1])
        call small_scale%define(knot, knot, Xc, 1.0e-200_rk*Wc, degree=[1,1])
        call large_scale%define(knot, knot, Xc, 1.0e200_rk*Wc, degree=[1,1])
        call reference%area(area_ref, quadrature_order=ngauss)
        call small_scale%area(area_small, quadrature_order=ngauss)
        call large_scale%area(area_large, quadrature_order=ngauss)

        call ut%test(ti)%check(name="surface area weight-scale invariance", group="core_surface", &
            res=reference%err%ok .and. small_scale%err%ok .and. &
                large_scale%err%ok .and. ieee_is_finite(area_ref) .and. &
                ieee_is_finite(area_small) .and. ieee_is_finite(area_large) .and. &
                area_ref > 0.0_rk .and. abs(area_small-area_ref) <= tol .and. &
                abs(area_large-area_ref) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_area_weight_scale_invariance

    subroutine check_refinement_tiny_weights(ut, ti)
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
        type(surface_t) :: surface
        real(rk), allocatable :: Xg_ref(:,:), Xg_insert(:,:), Xg_remove(:,:), Xg_elevate(:,:)
        real(rk), allocatable :: Wc_after(:)

        call surface%define(knot, knot, Xc, Wc, degree=[1,1])
        call surface%sample(parameters=Xt)
        Xg_ref = surface%samples()
        call surface%insert_knots(1, [0.5_rk], [1])
        call surface%sample(parameters=Xt)
        Xg_insert = surface%samples()
        call surface%remove_knots(1, [0.5_rk], [1])
        call surface%sample(parameters=Xt)
        Xg_remove = surface%samples()
        call surface%elevate_degree(2, 1)
        call surface%sample(parameters=Xt)
        Xg_elevate = surface%samples()
        Wc_after = surface%stored_weights()

        call ut%test(ti)%check(name="surface refinement preserves tiny weights", group="core_surface", &
            res=surface%err%ok .and. all(ieee_is_finite(Xg_elevate)) .and. &
                all(ieee_is_finite(Wc_after)) .and. all(Wc_after > 0.0_rk) .and. &
                maxval(Wc_after) < 1.0e-190_rk .and. &
                maxval(abs(Xg_insert-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_remove-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_elevate-Xg_ref)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_refinement_tiny_weights

    subroutine check_surface_control_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: empty_Xc(:,:), nonfinite_Xc(:,:)
        type(surface_t) :: empty_surface, nonfinite_surface
        logical :: rejected

        allocate(empty_Xc(4,0), nonfinite_Xc(4,2), source=0.0_rk)
        nonfinite_Xc(4,2) = ieee_value(0.0_rk,ieee_quiet_nan)
        call empty_surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = empty_Xc,&
            degree = [1,1])
        call nonfinite_surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = nonfinite_Xc,&
            degree = [1,1])
        rejected = .not. empty_surface%err%ok .and. .not. nonfinite_surface%err%ok
        call empty_surface%err%reset()
        call nonfinite_surface%err%reset()
        call empty_surface%define(breaks_u=[0.0_rk,1.0_rk],breaks_v=[0.0_rk,1.0_rk], &
            degree=[1,1],continuity_u=[-1,-1],continuity_v=[-1,-1],points=empty_Xc)
        call nonfinite_surface%define(breaks_u=[0.0_rk,1.0_rk],breaks_v=[0.0_rk,1.0_rk], &
            degree=[1,1],continuity_u=[-1,-1],continuity_v=[-1,-1],points=nonfinite_Xc)
        rejected = rejected .and. .not. empty_surface%err%ok .and. .not. nonfinite_surface%err%ok

        call ut%test(ti)%check(name="surface control validation", group="core_surface", &
            res=rejected, expected=.true.)
        ti = ti + 1
    end subroutine check_surface_control_validation

    subroutine check_scaled_surface_nearest_point(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_scale = 1.0e-8_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = geometry_scale*reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        type(surface_t) :: surface
        real(rk) :: nearest_Xt(2), nearest_Xg(2)

        call surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc,&
            degree = [1,1])
        call surface%closest_point(&
            point   = geometry_scale*[0.51_rk,0.37_rk],&
            tolerance        = 1.0e-28_rk,&
            max_iterations      = 8,&
            parameters = nearest_Xt,&
            position = nearest_Xg)

        call ut%test(ti)%check(name="scaled surface nearest point", group="core_surface", &
            res=surface%err%ok .and. &
                maxval(abs(nearest_Xt-[0.51_rk,0.37_rk])) <= 1.0e-12_rk .and. &
                maxval(abs(nearest_Xg-geometry_scale*[0.51_rk,0.37_rk])) <= 1.0e-20_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_scaled_surface_nearest_point

    subroutine check_fit_inputs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: rows=4
        type(surface_t) :: patch
        real(rk) :: parameters(rows+1,2), points(rows+1,1)
        integer :: i,j
        logical :: unchanged

        do i=1,rows
            do j=1,2
                parameters(i,j)=real(ibits(i-1,j-1,1),rk)
            end do
            points(i,1)=real(i,rk)
        end do
        parameters(rows+1,:)=ieee_value(0.0_rk,ieee_quiet_nan)
        points(rows+1,1)=parameters(rows+1,1)
        call patch%define(counts=[2,2],points=points(1:rows,:))
        call patch%sample(counts=[2,2])
        call patch%fit_bspline(parameters,points(1:rows-1,:),[2,2])
        unchanged=patch%err%get_code()==1334
        call patch%err%reset()
        call ut%test(ti)%check(name="surface short fit rows preserve samples",group="core_surface", &
            res=unchanged.and.patch%has_samples(),expected=.true.)
        ti=ti+1

        call patch%fit_nurbs(parameters,points(2:,:),[2,2])
        unchanged=patch%err%get_code()==1335
        call patch%err%reset()
        call ut%test(ti)%check(name="surface nonfinite rational data leave controls intact",group="core_surface", &
            res=unchanged.and.all(patch%control_points()==points(:rows,:)),expected=.true.)
        ti=ti+1

        call patch%fit_bspline(parameters,points,[2,2])
        call ut%test(ti)%check(name="surface successful fit ignores spare rows and invalidates samples",group="core_surface", &
            res=patch%err%ok.and..not.patch%has_samples(),expected=.true.)
        ti=ti+1
    end subroutine check_fit_inputs

    subroutine check_rational_polynomial_fit(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,1) = reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,1])
        real(rk), parameter :: Wc(4) = [1.0_rk,2.0_rk,1.0_rk,2.0_rk]
        real(rk), parameter :: Xt(4,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), parameter :: Xdata(4,1) = reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,1])
        type(surface_t) :: surface
        real(rk), allocatable :: Xc_after(:,:)
        logical :: rejected

        call surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc,&
            weights     = Wc,&
            degree = [1,1])
        call surface%fit_bspline(Xt, Xdata, [2,2])
        rejected = .not. surface%err%ok
        call surface%err%reset()
        Xc_after = surface%control_points()

        call ut%test(ti)%check(name="surface rational polynomial-fit rejection", group="core_surface", &
            res=rejected .and. maxval(abs(Xc_after-Xc)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_rational_polynomial_fit

    subroutine check_small_domain_surface_grid(ut, ti)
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
        type(surface_t) :: surface
        real(rk), allocatable :: Xc_after(:,:)

        call surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc,&
            degree = [1,1])
        call surface%fit_bspline(Xt, Xdata, [2,2])
        Xc_after = surface%control_points()

        call ut%test(ti)%check(name="small-domain surface grid classification", group="core_surface", &
            res=surface%err%ok .and. maxval(abs(Xc_after-expected)) <= 1.0e-11_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_small_domain_surface_grid

    subroutine check_directional_qr_fallback(ut, ti)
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
        type(surface_t) :: surface
        real(rk), allocatable :: Xc_after(:,:)

        call surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc,&
            degree = [1,1])
        call surface%fit_bspline(Xt, Xdata, [2,2])
        Xc_after = surface%control_points()

        call ut%test(ti)%check(name="surface directional QR fallback", group="core_surface", &
            res=surface%err%ok .and. maxval(abs(Xc_after-expected)) <= 2.0e-6_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_directional_qr_fallback

    subroutine check_ansatz_element_surface_batch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: quadrature(2) = [3,2]
        integer, parameter :: quadrature_small(2) = [2,1]
        real(rk), parameter :: tol = 5.0e-10_rk
        real(rk), parameter :: knot1(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.4_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(6) = [&
            0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        type(surface_t) :: surface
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

        call surface%define(&
            knots_u  = knot1,&
            knots_v  = knot2,&
            points     = Xc,&
            weights     = Wc,&
            degree = [2,2])
        elem = surface%elements()
        call surface%ansatz_element(&
            ie          = 2,&
            Tgc         = T,&
            dTgc_dXg    = dT,&
            dA          = dA,&
            quadrature_order      = quadrature,&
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
                quadrature_order      = quadrature,&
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
            quadrature_order   = quadrature_small)
        correct = correct .and. size(T,1) == 9 .and. size(T,2) == 2 .and. &
            size(dT,1) == 9 .and. size(dT,2) == 3 .and. size(dT,3) == 2 .and. &
            size(dA) == 2 .and. maxval(abs(sum(T,dim=1)-1.0_rk)) <= tol

        call ut%test(ti)%check(name="ansatz_element surface batch parity", group="core_surface", &
            res=correct, expected=.true.)
        ti = ti + 1
    end subroutine check_ansatz_element_surface_batch

    subroutine check_ansatz_element_surface_strict(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            1.0_rk,0.0_rk,1.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        type(surface_t) :: surface
        real(rk), allocatable :: T(:,:), dT(:,:,:), dA(:), Xg(:,:), d2T(:,:,:,:)

        call surface%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc,&
            degree = [1,1])
        call surface%ansatz_element(&
            ie          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT,&
            dA          = dA,&
            Xg          = Xg,&
            d2Tgc_dXg2  = d2T,&
            strict      = .true.)

        call ut%test(ti)%check(name="ansatz_element surface strict orientation", group="core_surface", &
            res=maxval(abs(T)) <= tiny(1.0_rk) .and. &
                maxval(abs(dT)) <= tiny(1.0_rk) .and. maxval(abs(dA)) <= tiny(1.0_rk) .and. &
                maxval(abs(Xg)) <= tiny(1.0_rk) .and. maxval(abs(d2T)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_ansatz_element_surface_strict

    subroutine check_affine_surface_covariance(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: linear(3,3) = reshape([&
            1.1_rk,-0.2_rk,0.1_rk,0.3_rk,0.9_rk,-0.15_rk,-0.1_rk,0.25_rk,1.2_rk], [3,3])
        real(rk), parameter :: translation(3) = [0.8_rk,-0.6_rk,1.3_rk]
        real(rk), parameter :: center(3) = [0.2_rk,-0.4_rk,0.7_rk]
        type(surface_t) :: surface
        real(rk), allocatable :: Xc_expected(:, :), Xg_expected(:, :)
        real(rk), allocatable :: Wc_before(:), knot1_before(:), knot2_before(:)
        real(rk) :: point_before(3), point_after(3), point_expected(3)
        logical :: correct

        call surface%ring(&
            center  = [0.0_rk,0.0_rk,0.0_rk],&
            radius1 = 0.7_rk,&
            radius2 = 1.8_rk)
        call surface%sample(counts=[13, 5])
        Xc_expected = affine_points(surface%control_points(), linear, translation, center)
        Xg_expected = affine_points(surface%samples(), linear, translation, center)
        Wc_before = surface%stored_weights()
        knot1_before = surface%knots(1)
        knot2_before = surface%knots(2)
        point_before = surface%evaluate([0.37_rk,0.61_rk])
        point_expected = center + matmul(linear,point_before-center) + translation

        call surface%transform(linear=linear, offset=translation, pivot=center)
        point_after = surface%evaluate([0.37_rk,0.61_rk])

        correct = surface%err%ok .and. &
            maxval(abs(surface%control_points()-Xc_expected)) <= tol .and. &
            maxval(abs(surface%samples()-Xg_expected)) <= tol .and. &
            maxval(abs(point_after-point_expected)) <= tol .and. &
            maxval(abs(surface%stored_weights()-Wc_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(surface%knots(1)-knot1_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(surface%knots(2)-knot2_before)) <= tiny(1.0_rk)

        call ut%test(ti)%check(name="affine surface covariance and cache", group="core_surface", &
            res=correct, expected=.true.)
        ti = ti + 1
    end subroutine check_affine_surface_covariance

    subroutine check_invalid_surface_affine_shape(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: bad_linear(2,2) = reshape([&
            1.0_rk,0.0_rk,0.0_rk,1.0_rk], [2,2])
        type(surface_t) :: surface
        real(rk), allocatable :: Xc_before(:,:), Xg_before(:,:)

        call surface%ring(&
            center  = [0.0_rk,0.0_rk,0.0_rk],&
            radius1 = 0.8_rk,&
            radius2 = 1.6_rk)
        call surface%sample(counts=[9, 4])
        Xc_before = surface%control_points()
        Xg_before = surface%samples()

        call surface%transform(linear = bad_linear)
        call surface%err%reset()

        call ut%test(ti)%check(name="invalid surface affine shape is atomic", group="core_surface", &
            res=maxval(abs(surface%control_points()-Xc_before)) <= tiny(1.0_rk) .and. &
                maxval(abs(surface%samples()-Xg_before)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_invalid_surface_affine_shape

    subroutine check_grid_queries_preserve_sampled(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: controls(4,2) = reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), allocatable :: points(:,:), p1(:), p2(:), values(:,:), derivatives(:,:,:), hessians(:,:,:)
        real(rk), allocatable :: mixed(:,:), cached_basis(:,:)
        real(rk) :: nearest(2), parameter(2)
        logical :: correct

        call surface%define(knots_u=knot, knots_v=knot, points=controls)
        call surface%sample(u=[0.0_rk,0.5_rk,1.0_rk], v=[0.0_rk,1.0_rk])
        points = surface%samples()
        p1 = surface%parameters(1)
        p2 = surface%parameters(2)
        call surface%basis(u=[0.1_rk,0.3_rk], v=[0.2_rk,0.6_rk,0.9_rk], Tgc=values)
        call surface%derivative(counts=[4, 5], dTgc=derivatives)
        call surface%derivative2(u=[0.2_rk], v=[0.4_rk,0.8_rk], d2Tgc=hessians)
        call surface%derivative_order(order=[1,1], counts=[2, 4], Dgc=mixed)
        call surface%basis(Tgc=cached_basis)
        call surface%nearest_sample(point=[1.0_rk,1.0_rk], position=nearest, parameters=parameter)
        correct = surface%err%ok .and. all(surface%sample_count() == [3,2]) .and. &
            all(shape(cached_basis) == [6,4]) .and. all(shape(values) == [6,4]) .and. &
            all(shape(derivatives) == [20,4,2]) .and. all(shape(hessians) == [2,8,2]) .and. &
            all(shape(mixed) == [8,4]) .and. maxval(abs(surface%parameters(1)-p1)) < 1.0e-14_rk .and. &
            maxval(abs(surface%parameters(2)-p2)) < 1.0e-14_rk .and. &
            maxval(abs(surface%samples()-points)) < 1.0e-14_rk .and. &
            maxval(abs(nearest-parameter)) < 1.0e-14_rk
        call ut%test(ti)%check(name="surface grid queries preserve sampled state", res=correct, expected=.true., &
            msg="Basis query changed cached sample coordinates, parameters, or counts.", group="core_surface")
        ti = ti + 1
    end subroutine check_grid_queries_preserve_sampled

    subroutine check_element_numbering(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        integer, allocatable :: elements(:,:)
        logical :: correct

        elements = surface%elements()
        correct = all(shape(elements) == [0,0])
        call surface%define(degree=[1,1], counts=[2,2], points=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2]))
        elements = surface%elements()
        correct = correct .and. all(shape(elements) == [1,4])
        if (correct) correct = all(elements(1,:) == [1,2,3,4])
        call ut%test(ti)%check(name="surface elements follow the current space", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_element_numbering

    subroutine check_thin_planar_surface_batched(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk], delta = 1.0e-9_rk
        real(rk) :: controls(4,2), measure_point, expected_hessian(4,2,2)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), hessian(:,:,:,:)
        real(rk), allocatable :: basis_point(:), gradient_point(:,:), hessian_point(:,:,:)
        logical :: correct

        controls(:,1) = [0.0_rk,1.0_rk,1.0_rk,2.0_rk]
        controls(:,2) = [0.0_rk,0.0_rk,delta,delta]
        call surface%define(knots_u=knot, knots_v=knot, points=controls)
        expected_hessian(:,1,1) = 0.0_rk
        expected_hessian(:,1,2) = [1.0_rk,-1.0_rk,-1.0_rk,1.0_rk]/delta
        expected_hessian(:,2,1) = expected_hessian(:,1,2)
        expected_hessian(:,2,2) = [-2.0_rk,2.0_rk,2.0_rk,-2.0_rk]/delta**2
        call surface%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=gradient, dA=measure, quadrature_order=[1,1], &
            d2Tgc_dXg2=hessian)
        correct = surface%err%ok .and. all(ieee_is_finite(hessian)) .and. all(measure > 0.0_rk)
        correct = correct .and. maxval(abs(hessian(:,:,:,1)-expected_hessian)/ &
            max(1.0_rk,abs(expected_hessian))) < 1.0e-12_rk
        call ut%test(ti)%check(name="thin planar surface batched Hessian", res=correct, expected=.true., &
            msg="Planar Hessians must use the inverse Jacobian without squaring its conditioning.", &
            group="core_surface")
        ti = ti + 1
        call surface%ansatz(ie=1, ig=1, Tgc=basis_point, dTgc_dXg=gradient_point, dA=measure_point, &
            quadrature_order=[1,1], d2Tgc_dXg2=hessian_point)
        correct = surface%err%ok .and. all(ieee_is_finite(hessian_point)) .and. measure_point > 0.0_rk
        correct = correct .and. maxval(abs(hessian_point-expected_hessian)/ &
            max(1.0_rk,abs(expected_hessian))) < 1.0e-12_rk
        call ut%test(ti)%check(name="thin planar surface point Hessian", res=correct, expected=.true., &
            msg="Pointwise and batched physical Hessians must agree with the exact affine result.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_thin_planar_surface_batched

    subroutine check_ill_conditioned_batch_diagnos(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(4,3), measure_point
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), hessian(:,:,:,:)
        real(rk), allocatable :: basis_point(:), gradient_point(:,:), hessian_point(:,:,:)
        logical :: correct

        controls(:,1) = [0.0_rk,1.0_rk,1.0_rk,2.0_rk]
        controls(:,2) = [0.0_rk,0.0_rk,1.0e-16_rk,1.0e-16_rk]
        controls(:,3) = 0.0_rk
        call surface%define(knots_u=knot, knots_v=knot, points=controls)
        call surface%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=gradient, dA=measure, quadrature_order=[1,1], &
            d2Tgc_dXg2=hessian)
        correct = .not. surface%err%ok .and. all(ieee_is_finite(hessian)) .and. &
            all(abs(hessian) < tiny(1.0_rk)) .and. all(abs(measure) < tiny(1.0_rk))
        call ut%test(ti)%check(name="ill conditioned embedded surface batch is diagnosed", &
            res=correct, expected=.true., msg="Rejected embedded metric must return finite zero physical data.", &
            group="core_surface")
        ti = ti + 1
        call surface%err%reset()
        call surface%ansatz(ie=1, ig=1, Tgc=basis_point, dTgc_dXg=gradient_point, dA=measure_point, &
            quadrature_order=[1,1], d2Tgc_dXg2=hessian_point)
        correct = .not. surface%err%ok .and. all(ieee_is_finite(hessian_point)) .and. &
            all(abs(hessian_point) < tiny(1.0_rk)) .and. abs(measure_point) < tiny(1.0_rk)
        call ut%test(ti)%check(name="ill conditioned embedded surface point is diagnosed", &
            res=correct, expected=.true., msg="Pointwise rejected embedded metric must not report successful NaNs.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_ill_conditioned_batch_diagnos

    subroutine check_point_query_validates(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: controls(4,2) = reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), allocatable :: point(:)
        logical :: correct

        call surface%define(knots_u=knot, knots_v=knot, points=controls)
        point = surface%evaluate([0.5_rk])
        correct = size(point) == 0
        point = surface%evaluate([0.5_rk,0.5_rk,ieee_value(0.0_rk,ieee_quiet_nan)])
        correct = correct .and. size(point) == 2
        correct = correct .and. maxval(abs(point-0.5_rk)) < 1.0e-14_rk
        point = surface%evaluate([0.5_rk,ieee_value(0.0_rk,ieee_quiet_nan)])
        correct = correct .and. size(point) == 0
        point = surface%evaluate([0.5_rk,0.5_rk])
        correct = correct .and. surface%err%ok .and. size(point) == 2
        correct = correct .and. maxval(abs(point-0.5_rk)) < 1.0e-14_rk
        call ut%test(ti)%check(name="surface point query validates parameters", res=correct, expected=.true., &
            msg="Invalid parameter shape and nonfinite entries must return an allocated empty point.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_point_query_validates

    subroutine check_nonaffine_planar_hessian(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(4,2), measure_point, expected_hessian(2,2)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), hessian(:,:,:,:)
        real(rk), allocatable :: basis_point(:), gradient_point(:,:), hessian_point(:,:,:)
        logical :: correct

        controls(:,1) = [0.0_rk,1.0_rk,0.0_rk,1.0_rk]
        controls(:,2) = [0.0_rk,0.0_rk,1.0_rk,2.0_rk]
        call surface%define(knots_u=knot, knots_v=knot, points=controls)
        ! x=u, y=(1+u)*v gives R4=x*y/(1+x), with nonzero geometric correction.
        expected_hessian = reshape([-4.0_rk/9.0_rk,4.0_rk/9.0_rk,4.0_rk/9.0_rk,0.0_rk], [2,2])
        call surface%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=gradient, dA=measure, quadrature_order=[1,1], &
            d2Tgc_dXg2=hessian)
        call surface%ansatz(ie=1, ig=1, Tgc=basis_point, dTgc_dXg=gradient_point, dA=measure_point, &
            quadrature_order=[1,1], d2Tgc_dXg2=hessian_point)
        correct = surface%err%ok .and. maxval(abs(hessian(4,:,:,1)-expected_hessian)) < 1.0e-12_rk .and. &
            maxval(abs(hessian_point(4,:,:)-expected_hessian)) < 1.0e-12_rk
        call ut%test(ti)%check(name="nonaffine planar Hessian includes geometry correction", &
            res=correct, expected=.true., msg="Physical Hessians must differentiate the inverse nonaffine geometry.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_nonaffine_planar_hessian

    subroutine check_grid_queries_diagnose_missing(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk), allocatable :: values(:,:), derivatives(:,:,:)
        logical :: correct

        call surface%define(degree=[1,1], counts=[2,2], points=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2]))
        call surface%basis(Tgc=values)
        correct = .not. surface%err%ok .and. all(shape(values) == [0,0])
        call surface%err%reset()
        call surface%derivative(counts=[0, 2], dTgc=derivatives)
        correct = correct .and. .not. surface%err%ok .and. all(shape(derivatives) == [0,0,0])
        call ut%test(ti)%check(name="surface grid queries diagnose missing and invalid parameters", &
            res=correct, expected=.true., msg="Unavailable sample parameters and nonpositive counts must not abort.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_grid_queries_diagnose_missing

    subroutine check_thin_uses_stable_tangent_frame(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk), parameter :: delta = 1.0e-9_rk
        real(rk) :: controls(4,3), measure_point, expected_hessian(4,3,3)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), hessian(:,:,:,:)
        real(rk), allocatable :: basis_point(:), gradient_point(:,:), hessian_point(:,:,:)
        logical :: correct

        controls(:,1) = [0.0_rk,1.0_rk,1.0_rk,2.0_rk]
        controls(:,2) = [0.0_rk,0.0_rk,delta,delta]
        controls(:,3) = 0.0_rk
        call surface%define(degree=[1,1], counts=[2,2], points=controls)
        expected_hessian = 0.0_rk
        expected_hessian(:,1,2) = [1.0_rk,-1.0_rk,-1.0_rk,1.0_rk]/delta
        expected_hessian(:,2,1) = expected_hessian(:,1,2)
        expected_hessian(:,2,2) = [-2.0_rk,2.0_rk,2.0_rk,-2.0_rk]/delta**2
        call surface%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=gradient, dA=measure, quadrature_order=[1,1], &
            d2Tgc_dXg2=hessian)
        call surface%ansatz(ie=1, ig=1, Tgc=basis_point, dTgc_dXg=gradient_point, dA=measure_point, &
            quadrature_order=[1,1], d2Tgc_dXg2=hessian_point)
        correct = surface%err%ok .and. all(ieee_is_finite(hessian)) .and. &
            all(ieee_is_finite(hessian_point)) .and. &
            maxval(abs(hessian(:,:,:,1)-expected_hessian)/max(1.0_rk,abs(expected_hessian))) < 1.0e-12_rk .and. &
            maxval(abs(hessian_point-expected_hessian)/max(1.0_rk,abs(expected_hessian))) < 1.0e-12_rk
        call ut%test(ti)%check(name="thin embedded surface uses stable tangent frame", &
            res=correct, expected=.true., msg="Embedded derivatives must avoid squaring the conditioning of the tangent frame.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_thin_uses_stable_tangent_frame

    subroutine check_analysis_uses_caller_independ(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, unset
        type(diagnostic) :: err
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), points(:,:), reference(:,:)
        real(rk), allocatable :: point_basis(:), point_gradient(:,:), invalid(:,:)
        real(rk), allocatable :: jacobian(:,:,:), point_jacobian(:,:), point(:)
        real(rk) :: point_measure
        logical :: correct

        call surface%define(degree=[1,1], counts=[2,2], &
            points=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]), &
            weights=[1.0_rk,2.0_rk,0.7_rk,1.3_rk])
        call surface%ansatz_element(1,basis,gradient,measure,quadrature_order=[3,2],Xg=points)
        reference = basis
        call surface%basis(counts=[0, 2], Tgc=invalid)
        call surface%ansatz_element(1,basis,gradient,measure,quadrature_order=[3,2],Xg=points,diagnostic=err,dXg_dXt=jacobian)
        correct = err%ok .and. .not. surface%err%ok
        if (correct) correct = maxval(abs(basis-reference)) < 1.0e-13_rk
        call surface%ansatz(1,1,point_basis,point_gradient,point_measure,quadrature_order=[3,2],diagnostic=err,Xg=point, &
            dXg_dXt=point_jacobian)
        correct = correct .and. err%ok .and. .not. surface%err%ok
        if (correct) correct = maxval(abs(point_basis-basis(:,1))) < 1.0e-13_rk .and. &
            maxval(abs(point_gradient-gradient(:,:,1))) < 1.0e-13_rk .and. &
            abs(point_measure-measure(1)) < 1.0e-13_rk .and. &
            maxval(abs(point-points(:,1))) < 1.0e-13_rk .and. &
            maxval(abs(point_jacobian-jacobian(:,:,1))) < 1.0e-13_rk
        call ut%test(ti)%check(name="surface analysis uses caller diagnostics independently", &
            res=correct,expected=.true.,msg="Private analysis diagnostics must preserve rational data and the object error.", &
            group="core_surface")
        ti = ti + 1

        call surface%ansatz_element(0,basis,gradient,measure,diagnostic=err,dXg_dXt=jacobian)
        correct = .not. err%ok .and. .not. surface%err%ok .and. size(measure) == 0 .and. size(jacobian) == 0
        call unset%ansatz_element(1,basis,gradient,measure,diagnostic=err)
        correct = correct .and. .not. err%ok .and. unset%err%ok .and. size(measure) == 0
        call unset%ansatz(1,1,point_basis,point_gradient,point_measure,diagnostic=err,Xg=point,dXg_dXt=point_jacobian)
        correct = correct .and. .not. err%ok .and. unset%err%ok .and. size(point_basis) == 0 &
            .and. size(point) == 0 .and. size(point_jacobian) == 0
        call ut%test(ti)%check(name="invalid surface analysis leaves object diagnostics untouched", &
            res=correct,expected=.true.,msg="Missing geometry and invalid element indices must be recoverable per call.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_analysis_uses_caller_independ

    subroutine check_shared_surface_analysis_thread(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(diagnostic) :: err, area_err
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:)
        real(rk) :: reference, total, local_area
        integer :: iteration, successes
        logical :: correct

        call surface%define(degree=[1,1],counts=[2,2], &
            points=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]))
        call surface%ansatz_element(1,basis,gradient,measure,diagnostic=err)
        reference=sum(measure)
        total=0.0_rk
        successes=0
        !$omp parallel do private(iteration,basis,gradient,measure,err,area_err,local_area) reduction(+:total,successes)
        do iteration=1,8
            call surface%ansatz_element(1,basis,gradient,measure,diagnostic=err)
            call surface%area(local_area,diagnostic=area_err)
            if (err%ok .and. area_err%ok .and. abs(local_area-reference)<1.0e-13_rk) then
                successes=successes+1
                total=total+sum(measure)
            end if
        end do
        !$omp end parallel do
        correct=successes==8 .and. surface%err%ok .and. abs(total-8.0_rk*reference)<1.0e-13_rk
        call ut%test(ti)%check(name="shared surface analysis with thread-private buffers", &
            res=correct,expected=.true.,msg="Concurrent element calls must use independent diagnostics and buffers.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_shared_surface_analysis_thread

    subroutine check_rejects_rounded_onto_neighbo(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(diagnostic) :: err
        real(rk), parameter :: knot2(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: first,last,knot1(6),controls(8,2),point_measure
        real(rk), allocatable :: basis(:,:),gradient(:,:,:),measure(:),point_basis(:),point_gradient(:,:)
        logical :: correct

        first=nearest(1.0_rk,1.0_rk)
        last=nearest(first,1.0_rk)
        knot1=[0.0_rk,0.0_rk,first,last,2.0_rk,2.0_rk]
        controls(:,1)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk]
        controls(:,2)=[0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk]
        call surface%define(knots_u=knot1,knots_v=knot2,degree=[1,1],points=controls)
        call surface%ansatz_element(2,basis,gradient,measure,quadrature_order=[1,1],diagnostic=err)
        correct=.not. err%ok .and. surface%err%ok .and. all(abs(measure)<tiny(1.0_rk))
        call surface%ansatz(2,1,point_basis,point_gradient,point_measure,quadrature_order=[1,1],diagnostic=err)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. size(point_basis)==0
        call surface%area(point_measure,quadrature_order=[1,1],diagnostic=err)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. abs(point_measure-2.0_rk)<1.0e-13_rk
        call ut%test(ti)%check(name="surface rejects quadrature rounded onto a neighboring knot", &
            res=correct,expected=.true.,msg="Unrepresentable interior Gauss points must not silently change element support.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_rejects_rounded_onto_neighbo

    subroutine check_bulk_design_updates_rational(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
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
        call surface%define(degree=[1,1],counts=[2,2],points=controls,weights=weights)
        call surface%basis(parameters=xi,Tgc=basis)
        point=surface%evaluate(xi)
        tangent=matmul(basis,delta_controls)+matmul(basis*delta_logweights,controls) &
            -point*sum(basis*delta_logweights)
        call surface%set_control_points(points=controls+step*delta_controls)
        call surface%set_weights(weights=weights*exp(step*delta_logweights))
        plus=surface%evaluate(xi)
        call surface%set_control_points(points=controls-step*delta_controls)
        call surface%set_weights(weights=weights*exp(-step*delta_logweights))
        minus=surface%evaluate(xi)
        correct=surface%err%ok .and. maxval(abs((plus-minus)/(2.0_rk*step)-tangent))<1.0e-9_rk
        call ut%test(ti)%check(name="Bulk design edits match the rational shape differential", &
            res=correct,expected=.true.,msg="Control and log-weight updates must preserve the exact rational variation.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_bulk_design_updates_rational

    subroutine check_design_edits_retain_reusable(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, polynomial
        real(rk) :: controls(4,2), nearest_x(2), nearest_xi(2)
        real(rk), allocatable :: axis1(:), axis2(:), points(:,:), weights(:)
        integer, allocatable :: elements(:,:)
        integer :: nearest_id
        logical :: correct

        controls=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2])
        call surface%define(degree=[1,1],counts=[2,2],points=controls)
        call surface%sample(counts=[3, 2])
        axis1=surface%parameters(1)
        axis2=surface%parameters(2)
        elements=surface%elements()
        call surface%set_control_points(value=0.25_rk,index=1,coordinate=1)
        points=surface%samples()
        correct=surface%err%ok .and. size(points)==0 .and. all(surface%sample_count()==0)
        correct=correct .and. all(surface%parameters(1)==axis1) .and. all(surface%parameters(2)==axis2) &
            .and. all(surface%elements()==elements) .and. size(surface%sample_cells())==0 &
            .and. size(surface%sample_cells())==0
        call surface%nearest_sample([0.0_rk,0.0_rk],nearest_x,nearest_xi,nearest_id)
        correct=correct .and. nearest_id==0 .and. all(nearest_x==0.0_rk) .and. all(nearest_xi==0.0_rk)
        call surface%sample()
        points=surface%samples()
        correct=correct .and. all(surface%sample_count()==[3,2]) .and. abs(points(1,1)-0.25_rk)<1.0e-14_rk
        call surface%set_control_points(points=controls+0.1_rk)
        call surface%set_weights(weights=[2.0_rk,2.0_rk,2.0_rk,2.0_rk])
        correct=correct .and. .not. surface%is_rational() .and. all(surface%sample_count()==0)
        call surface%sample()
        points=surface%samples()
        correct=correct .and. all(surface%sample_count()==[3,2]) .and. maxval(abs(points(1,:)-0.1_rk))<1.0e-14_rk
        call polynomial%define(degree=[1,1],counts=[2,2],points=controls)
        call polynomial%set_weights(value=1.5_rk,index=0)
        correct=correct .and. .not. polynomial%err%ok
        call polynomial%err%reset()
        correct=correct .and. size(polynomial%stored_weights())==0
        call polynomial%set_weights(value=1.5_rk,index=2)
        weights=polynomial%stored_weights()
        correct=correct .and. polynomial%err%ok .and. polynomial%is_rational() &
            .and. all(weights==[1.0_rk,1.5_rk,1.0_rk,1.0_rk])
        call ut%test(ti)%check(name="Design edits retain parameters and clear samples", &
            res=correct,expected=.true.,msg="Design updates must retain topology and support sample() without stale samples.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_design_edits_retain_reusable

    subroutine check_rejected_surface_design_full(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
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
        call surface%define(degree=[1,1],counts=[2,2],points=controls,weights=weights)
        call surface%sample(counts=[3, 2])
        points=surface%samples()
        axis1=surface%parameters(1)
        axis2=surface%parameters(2)
        connectivity=surface%sample_cells()
        correct=.true.
        do request=1,6
            select case(request)
            case(1)
                call surface%set_control_points(points=controls(1:3,:))
            case(2)
                call surface%set_control_points(points=invalid_controls)
            case(3)
                call surface%set_weights(weights=weights(1:3))
            case(4)
                call surface%set_weights(weights=invalid_weights)
            case(5)
                call surface%set_control_points(value=nan,index=2,coordinate=1)
            case default
                call surface%set_weights(value=nan,index=2)
            end select
            correct=correct .and. .not. surface%err%ok
            call surface%err%reset()
            correct=correct .and. all(surface%control_points()==controls) .and. all(surface%stored_weights()==weights) &
                .and. all(surface%samples()==points) .and. all(surface%sample_count()==[3,2]) &
                .and. all(surface%parameters(1)==axis1) .and. all(surface%parameters(2)==axis2) &
                .and. all(surface%sample_cells()==connectivity)
        end do
        call ut%test(ti)%check(name="rejected surface design updates preserve the full cached state", &
            res=correct,expected=.true.,msg="Shape, finiteness, and positivity failures must be atomic.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_rejected_surface_design_full

    subroutine check_sampling_commits_only_after(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk), allocatable :: points(:,:), axis1(:), axis2(:)
        integer, allocatable :: connectivity(:,:)
        logical :: correct

        call surface%define(degree=[1,1],counts=[2,2], &
            points=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]))
        call surface%sample(counts=[3, 2])
        points=surface%samples()
        axis1=surface%parameters(1)
        axis2=surface%parameters(2)
        connectivity=surface%sample_cells()
        call surface%sample(counts=[7, 0])
        correct=.not. surface%err%ok
        call surface%err%reset()
        correct=correct .and. all(surface%samples()==points) .and. all(surface%sample_count()==[3,2]) &
            .and. all(surface%parameters(1)==axis1) .and. all(surface%parameters(2)==axis2) &
            .and. all(surface%sample_cells()==connectivity)
        call surface%sample(u=[0.1_rk,0.9_rk],v=[ieee_value(0.0_rk,ieee_quiet_nan)])
        correct=correct .and. .not. surface%err%ok
        call surface%err%reset()
        call surface%sample()
        correct=correct .and. surface%err%ok .and. all(surface%samples()==points) &
            .and. all(surface%sample_count()==[3,2]) .and. all(surface%parameters(1)==axis1) &
            .and. all(surface%parameters(2)==axis2)
        call ut%test(ti)%check(name="surface sampling commits only after every direction is valid", &
            res=correct,expected=.true.,msg="A later-axis failure must preserve the previous sample and reusable grid.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_sampling_commits_only_after

    subroutine check_paired_surface_samples(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        real(rk) :: paired(3,3), controls(4,2)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), hessian(:,:,:), mixed(:,:)
        real(rk), allocatable :: point_basis(:), point_gradient(:,:), point_hessian(:,:), point_mixed(:), points(:,:)
        integer :: point
        logical :: correct

        controls=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2])
        paired(:,1)=[0.2_rk,0.7_rk,0.4_rk]
        paired(:,2)=[0.8_rk,0.3_rk,0.6_rk]
        paired(:,3)=ieee_value(0.0_rk,ieee_quiet_nan)
        call surface%define(degree=[1,1],counts=[2,2],points=controls,weights=[1.0_rk,2.0_rk,0.7_rk,1.3_rk])
        call surface%sample(counts=[3, 2])
        call surface%sample(counts=[0, 0], u=[ieee_value(0.0_rk,ieee_quiet_nan)], parameters=paired)
        correct=surface%err%ok .and. all(surface%sample_count()==[3,1]) &
            .and. size(surface%parameters(1))==0 .and. size(surface%parameters(2))==0
        call surface%basis(Tgc=basis)
        call surface%derivative(dTgc=gradient)
        call surface%derivative2(d2Tgc=hessian)
        call surface%derivative_order(order=[1,1],Dgc=mixed)
        correct=correct .and. surface%err%ok .and. size(basis,1)==3
        do point=1,3
            call surface%basis(parameters=paired(point,1:2),Tgc=point_basis)
            call surface%derivative(parameters=paired(point,1:2),dTgc=point_gradient)
            call surface%derivative2(parameters=paired(point,1:2),d2Tgc=point_hessian)
            call surface%derivative_order(parameters=paired(point,1:2),order=[1,1],Dgc=point_mixed)
            correct=correct .and. maxval(abs(basis(point,:)-point_basis))<1.0e-13_rk &
                .and. maxval(abs(gradient(point,:,:)-point_gradient))<1.0e-13_rk &
                .and. maxval(abs(hessian(point,:,:)-point_hessian))<1.0e-13_rk &
                .and. maxval(abs(mixed(point,:)-point_mixed))<1.0e-13_rk
        end do
        call surface%set_control_points(points=controls+0.2_rk)
        call surface%sample()
        points=surface%samples()
        correct=correct .and. surface%err%ok .and. all(surface%sample_count()==[3,1])
        do point=1,3
            correct=correct .and. maxval(abs(points(point,:)-surface%evaluate(paired(point,1:2))))<1.0e-13_rk
        end do
        call ut%test(ti)%check(name="Paired sampling overrides grid directions for cached queries", &
            res=correct,expected=.true.,msg="Paired rows must survive design updates without becoming a Cartesian grid.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_paired_surface_samples

    subroutine check_shared_surface_hessian_kernel(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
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
                call surface%define(degree=[2,2],counts=[4,3],points=controls)
            else
                call surface%define(degree=[2,2],counts=[4,3],points=controls,weights=weights)
            end if
            call surface%derivative2(parameters=xi,d2Tgc=hessian,dTgc=gradient,Tgc=basis)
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
                call surface%derivative(parameters=plus_xi,dTgc=plus)
                call surface%derivative(parameters=minus_xi,dTgc=minus)
                correct=correct .and. maxval(abs(hessian(1:12,direction) &
                    -(plus(:,1)-minus(:,1))/(2.0_rk*step)))<tolerance &
                    .and. maxval(abs(hessian(13:24,direction) &
                    -(plus(:,2)-minus(:,2))/(2.0_rk*step)))<tolerance
            end do
            call surface%derivative_order(parameters=xi,order=[2,0],Dgc=mixed)
            correct=correct .and. maxval(abs(hessian(1:12,1)-mixed))<1.0e-12_rk
            call surface%derivative_order(parameters=xi,order=[1,1],Dgc=mixed)
            correct=correct .and. maxval(abs(hessian(13:24,1)-mixed))<1.0e-12_rk &
                .and. maxval(abs(hessian(1:12,2)-mixed))<1.0e-12_rk
            call surface%derivative_order(parameters=xi,order=[0,2],Dgc=mixed)
            correct=correct .and. maxval(abs(hessian(13:24,2)-mixed))<1.0e-12_rk
        end do
        call surface%set_weights(weights=weights*scale(1.0_rk,800))
        call surface%derivative2(parameters=xi,d2Tgc=scaled)
        correct=correct .and. maxval(abs(scaled-hessian))<1.0e-12_rk
        call ut%test(ti)%check(name="Hessians agree with gradient differences and mixed derivatives", &
            res=correct,expected=.true., &
            msg="Polynomial and rational Hessians must preserve the quotient rule and weight scaling.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_shared_surface_hessian_kernel

    subroutine check_hessian_selection_global(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, unset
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
        call surface%define(degree=[2,2],counts=[4,3],points=controls, &
            weights=[1.0_rk,0.7_rk,2.0_rk,1.3_rk,0.8_rk,1.7_rk,0.6_rk,1.1_rk,1.4_rk,0.9_rk,1.8_rk,1.2_rk])
        call surface%derivative2(parameters=parameters(1,:),d2Tgc=full_hessian,dTgc=full_gradient,Tgc=full_basis)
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
        call surface%derivative2(parameters=parameters(1,:),d2Tgc=hessian,elem=selection)
        correct=maxval(abs(hessian-expected_hessian))<1.0e-13_rk
        call surface%derivative2(parameters=parameters(1,:),d2Tgc=hessian,dTgc=gradient,elem=selection)
        correct=correct .and. maxval(abs(hessian-expected_hessian))<1.0e-13_rk &
            .and. maxval(abs(gradient-expected_gradient))<1.0e-13_rk
        call surface%derivative2(parameters=parameters(1,:),d2Tgc=hessian,Tgc=basis,elem=selection)
        correct=correct .and. maxval(abs(hessian-expected_hessian))<1.0e-13_rk &
            .and. maxval(abs(basis-expected_basis))<1.0e-13_rk
        call surface%derivative2(parameters=parameters(1,:),d2Tgc=hessian,dTgc=gradient,Tgc=basis,elem=selection)
        correct=correct .and. maxval(abs(hessian-expected_hessian))<1.0e-13_rk &
            .and. maxval(abs(gradient-expected_gradient))<1.0e-13_rk &
            .and. maxval(abs(basis-expected_basis))<1.0e-13_rk
        call surface%derivative2(parameters=parameters(1,:),d2Tgc=hessian,dTgc=gradient,Tgc=basis,elem=empty)
        correct=correct .and. all(shape(hessian)==[0,2]) .and. all(shape(gradient)==[0,2]) .and. size(basis)==0
        call surface%sample(parameters=parameters)
        call surface%derivative2(d2Tgc=grid_hessian,dTgc=grid_gradient,Tgc=grid_basis)
        do point=1,3
            call surface%derivative2(parameters=parameters(point,:),d2Tgc=hessian,dTgc=gradient,Tgc=basis)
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
            .and. surface%err%ok .and. all(surface%sample_count()==[3,1])
        call surface%derivative2(parameters=[parameters(1,:),ieee_value(0.0_rk,ieee_quiet_nan)],d2Tgc=hessian)
        correct=correct .and. maxval(abs(hessian-full_hessian))<1.0e-13_rk
        call surface%derivative2(parameters=[0.3_rk],d2Tgc=hessian,dTgc=gradient,Tgc=basis)
        correct=correct .and. .not. surface%err%ok .and. size(hessian)==0 .and. size(gradient)==0 .and. size(basis)==0
        call surface%err%reset()
        call surface%derivative2(parameters=[0.3_rk,ieee_value(0.0_rk,ieee_quiet_nan)],d2Tgc=hessian)
        correct=correct .and. .not. surface%err%ok .and. size(hessian)==0
        call unset%derivative2(parameters=[0.3_rk,0.4_rk],d2Tgc=hessian,dTgc=gradient,Tgc=basis)
        correct=correct .and. .not. unset%err%ok .and. size(hessian)==0 .and. size(gradient)==0 .and. size(basis)==0
        call ut%test(ti)%check(name="Selected Hessians preserve normalization and optional outputs", &
            res=correct,expected=.true., &
            msg="Selected, repeated, invalid, empty, and dense queries must share one normalized Hessian.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_hessian_selection_global

    subroutine check_paired_batch_surface_strides(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, unset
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
        call surface%define(degree=[2,2],counts=[4,3],points=controls, &
            weights=[1.0_rk,0.7_rk,2.0_rk,1.3_rk,0.8_rk,1.7_rk,0.6_rk,1.1_rk,1.4_rk,0.9_rk,1.8_rk,1.2_rk])
        call surface%sample(counts=[4, 3])
        cached=surface%samples()
        axis1=surface%parameters(1)
        axis2=surface%parameters(2)
        connectivity=surface%sample_cells()
        parameters(:,1)=[0.73_rk,0.11_rk,0.49_rk,-0.2_rk]
        parameters(:,2)=[0.43_rk,0.92_rk,0.21_rk,0.44_rk]
        storage=ieee_value(0.0_rk,ieee_quiet_nan)
        storage(1:7:2,2)=parameters(:,1)
        storage(1:7:2,4)=parameters(:,2)
        points=surface%evaluate(storage(1:7:2,2:6:2))
        correct=all(shape(points)==[4,3])
        allocate(expected(4,3),gradient(4,12,2))
        do i=1,4
            point=surface%evaluate(parameters(i,:))
            call surface%basis(parameters=parameters(i,:),Tgc=basis)
            correct=correct .and. maxval(abs(points(i,:)-point))<1.0e-13_rk &
                .and. maxval(abs(points(i,:)-matmul(basis,controls)))<1.0e-13_rk
            call surface%derivative(parameters=parameters(i,:),dTgc=invalid_gradient)
            gradient(i,:,:)=invalid_gradient
        end do
        do direction=1,2
            plus=parameters
            minus=parameters
            plus(:,direction)=plus(:,direction)+step
            minus(:,direction)=minus(:,direction)-step
            plus_points=surface%evaluate(plus)
            minus_points=surface%evaluate(minus)
            do i=1,4
                expected(i,:)=matmul(gradient(i,:,direction),controls)
            end do
            correct=correct .and. maxval(abs((plus_points-minus_points)/(2.0_rk*step)-expected))<2.0e-8_rk
        end do
        points=surface%evaluate(storage(1:0,2:6:2))
        correct=correct .and. all(shape(points)==[0,3])
        points=surface%evaluate(storage(1:7:2,2:2))
        correct=correct .and. all(shape(points)==[0,0])
        storage(3,2)=ieee_value(0.0_rk,ieee_quiet_nan)
        points=surface%evaluate(storage(1:7:2,2:6:2))
        correct=correct .and. all(shape(points)==[0,0])
        points=unset%evaluate(parameters)
        correct=correct .and. all(shape(points)==[0,0]) .and. unset%err%ok .and. surface%err%ok &
            .and. all(surface%samples()==cached) .and. all(surface%sample_count()==[4,3]) &
            .and. all(surface%parameters(1)==axis1) .and. all(surface%parameters(2)==axis2) &
            .and. all(surface%sample_cells()==connectivity)
        call surface%basis(parameters=[0.3_rk],Tgc=basis)
        correct=correct .and. .not. surface%err%ok .and. size(basis)==0
        call surface%err%reset()
        call surface%derivative(parameters=[0.3_rk,ieee_value(0.0_rk,ieee_quiet_nan)],dTgc=invalid_gradient,Tgc=basis)
        correct=correct .and. .not. surface%err%ok .and. size(invalid_gradient)==0 .and. size(basis)==0
        call ut%test(ti)%check(name="Strided paired evaluation preserves the sample cache", &
            res=correct,expected=.true., &
            msg="Batch geometry, basis contractions, and finite differences must agree without cache writes.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_paired_batch_surface_strides

    subroutine check_surface_basis_weights(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: degree(2)=[2,2], nc(2)=[4,3], selection(5)=[12,6,6,0,1]
        real(rk), parameter :: knot1(7)=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(6)=[0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk], xi(2)=[0.73_rk,0.43_rk]
        real(rk), parameter :: linear_knot(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: weights(12), local_weights(5), expected_basis(5), expected_gradient(5,2), denominator, derivative
        real(rk) :: parameters(3,2)
        real(rk), allocatable :: full_basis(:), full_gradient(:,:), basis(:), gradient(:,:), polynomial(:), polynomial_gradient(:,:)
        real(rk), allocatable :: vector_basis(:,:), vector_gradient(:,:,:), basis_only(:,:)
        integer :: i, d, reverse(12)
        logical :: correct

        weights=[1.0_rk,0.7_rk,2.0_rk,1.3_rk,0.8_rk,1.7_rk,0.6_rk,1.1_rk,1.4_rk,0.9_rk,1.8_rk,1.2_rk]
        local_weights=[1.2_rk,1.7_rk,0.8_rk,2.1_rk,0.9_rk]
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=full_basis, dtgc=full_gradient, wc=weights)
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=basis, wc=weights)
        correct=maxval(abs(basis-full_basis))<1.0e-13_rk
        expected_basis=0.0_rk
        expected_gradient=0.0_rk
        do i=1,size(selection)
            if (selection(i)<1 .or. selection(i)>12) cycle
            expected_basis(i)=full_basis(selection(i))
            expected_gradient(i,:)=full_gradient(selection(i),:)
        end do
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=basis, dtgc=gradient, wc=weights, elem=selection)
        correct=correct .and. maxval(abs(basis-expected_basis))<1.0e-13_rk &
            .and. maxval(abs(gradient-expected_gradient))<1.0e-13_rk
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=basis, wc=weights, elem=selection)
        correct=correct .and. maxval(abs(basis-expected_basis))<1.0e-13_rk .and. abs(sum(basis)-1.0_rk)>1.0e-3_rk
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=polynomial, dtgc=polynomial_gradient, elem=selection)
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=basis, elem=selection)
        correct=correct .and. maxval(abs(basis-polynomial))<1.0e-13_rk
        denominator=sum(polynomial*local_weights)
        expected_basis=polynomial*local_weights/denominator
        do d=1,2
            derivative=sum(polynomial_gradient(:,d)*local_weights)
            expected_gradient(:,d)=(polynomial_gradient(:,d)*local_weights-expected_basis*derivative)/denominator
        end do
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=basis, dtgc=gradient, wc=local_weights, &
            elem=selection)
        correct=correct .and. maxval(abs(basis-expected_basis))<1.0e-13_rk &
            .and. maxval(abs(gradient-expected_gradient))<1.0e-13_rk &
            .and. abs(sum(basis)-1.0_rk)<1.0e-13_rk .and. maxval(abs(sum(gradient,dim=1)))<1.0e-12_rk
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=basis, wc=local_weights*scale(1.0_rk,800), &
            elem=selection)
        correct=correct .and. maxval(abs(basis-expected_basis))<1.0e-13_rk
        reverse=[(13-i,i=1,12)]
        call splines%surface_basis(xi, knot1, knot2, degree, nc, tgc=basis, dtgc=gradient, wc=weights, elem=reverse)
        correct=correct .and. maxval(abs(basis-full_basis(reverse)))<1.0e-13_rk &
            .and. maxval(abs(gradient-full_gradient(reverse,:)))<1.0e-13_rk
        parameters(:,1)=[xi(1),0.11_rk,0.4_rk]
        parameters(:,2)=[xi(2),0.92_rk,0.6_rk]
        call splines%surface_basis(parameters, knot1, knot2, degree, nc, tgc=vector_basis, dtgc=vector_gradient, &
            wc=weights, ng=[2,1])
        call splines%surface_basis(parameters, knot1, knot2, degree, nc, tgc=basis_only, wc=weights, ng=[2,1])
        correct=correct .and. all(shape(vector_basis)==[2,12]) &
            .and. maxval(abs(basis_only-vector_basis))<1.0e-13_rk
        do i=1,2
            call splines%surface_basis(parameters(i,:), knot1, knot2, degree, nc, tgc=basis, dtgc=gradient, wc=weights)
            correct=correct .and. maxval(abs(vector_basis(i,:)-basis))<1.0e-13_rk &
                .and. maxval(abs(vector_gradient(i,:,:)-gradient))<1.0e-13_rk
        end do
        call splines%surface_basis(parameters, knot1, knot2, degree, nc, tgc=vector_basis, dtgc=vector_gradient, ng=[2,1])
        call splines%surface_basis(parameters, knot1, knot2, degree, nc, tgc=basis_only, ng=[2,1])
        correct=correct .and. maxval(abs(basis_only-vector_basis))<1.0e-13_rk &
            .and. maxval(abs(sum(vector_basis,dim=2)-1.0_rk))<1.0e-13_rk
        call splines%surface_basis([1.0e-200_rk,1.0e-200_rk], linear_knot, linear_knot, [1,1], [2,2], tgc=basis, &
            wc=[1.0e-300_rk,1.0e100_rk,1.0e100_rk,1.0e300_rk,1.0e-300_rk], elem=[1,4,4,0,5])
        correct=correct .and. maxval(abs(basis-[1.0_rk/3,1.0_rk/3,1.0_rk/3,0.0_rk,0.0_rk]))<1.0e-13_rk
        call splines%surface_basis([0.0_rk,0.0_rk], linear_knot, linear_knot, [1,1], [2,2], tgc=basis, &
            wc=[1.0e100_rk,1.0e-300_rk,1.0e100_rk,1.0e300_rk,1.0e-300_rk], elem=[4,1,4,0,5])
        correct=correct .and. all(basis==[0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk])
        call splines%surface_basis(xi, linear_knot, linear_knot, [1,1], [2,2], tgc=basis, wc=[1.0_rk,-1.0_rk], elem=[1,4])
        correct=correct .and. all(basis==0.0_rk)
        call ut%test(ti)%check(name="surface basis preserves local and global rational weights", &
            res=correct,expected=.true.,msg="Surface basis must preserve selection, local weights and row counts.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_surface_basis_weights

    subroutine check_thin_area_shares_iga_measure(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(diagnostic) :: err
        real(rk), parameter :: width=1.0e-9_rk
        real(rk) :: controls(6,3), weights(6), embedded(4,4), area, reference, quadrature_area
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:)
        integer :: element
        logical :: correct

        controls(:,1)=[0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.5_rk,2.0_rk]
        controls(:,2)=[0.0_rk,0.0_rk,0.0_rk,width,width,width]
        controls(:,3)=0.0_rk
        weights=[1.0_rk,1.3_rk,0.8_rk,2.0_rk,0.7_rk,1.6_rk]
        call surface%define(degree=[1,1],counts=[3,2],points=controls)
        call surface%area(area,diagnostic=err)
        correct=err%ok .and. abs(area/width-1.0_rk)<1.0e-12_rk
        call surface%set_weights(weights=weights)
        call surface%area(reference,quadrature_order=[3,2],diagnostic=err)
        correct=correct .and. err%ok
        quadrature_area=0.0_rk
        do element=1,2
            call surface%ansatz_element(element,basis,gradient,measure,quadrature_order=[3,2],diagnostic=err)
            correct=correct .and. err%ok
            quadrature_area=quadrature_area+sum(measure)
        end do
        correct=correct .and. abs(reference-quadrature_area)/width<1.0e-12_rk
        call surface%set_weights(weights=weights*scale(1.0_rk,700))
        call surface%area(area,quadrature_order=[3,2],diagnostic=err)
        correct=correct .and. err%ok .and. abs(area-reference)/width<1.0e-12_rk
        embedded(:,1)=[0.0_rk,1.0_rk,0.0_rk,1.0_rk]
        embedded(:,2)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        embedded(:,3)=embedded(:,1)+embedded(:,2)
        embedded(:,4)=embedded(:,1)-embedded(:,2)
        call surface%define(counts=[2,2],points=embedded)
        call surface%area(area,diagnostic=err)
        correct=correct .and. err%ok .and. abs(area-3.0_rk)<1.0e-12_rk
        call surface%ansatz_element(1,basis,gradient,measure,diagnostic=err)
        correct=correct .and. err%ok .and. abs(sum(measure)-area)<1.0e-12_rk
        call ut%test(ti)%check(name="Thin surface area matches IGA across weight scales", &
            res=correct,expected=.true.,msg="Conditioned area must match analytic thin geometry and the same element quadrature.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_thin_area_shares_iga_measure

    subroutine check_area_honors_private_diagnosti(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, unset
        type(diagnostic) :: err
        real(rk) :: area, overflow(6,2)
        real(rk), allocatable :: cached(:,:), axis(:), invalid(:,:)
        integer, allocatable :: connectivity(:,:)
        logical :: correct

        call surface%define(degree=[1,1],counts=[2,2], &
            points=reshape([1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]))
        call surface%sample(counts=[3, 2])
        cached=surface%samples()
        axis=surface%parameters(1)
        connectivity=surface%sample_cells()
        call surface%area(area)
        correct=surface%err%ok .and. abs(area-1.0_rk)<1.0e-13_rk
        call surface%area(area,strict=.true.,diagnostic=err)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. area==0.0_rk
        call surface%basis(counts=[0, 2], Tgc=invalid)
        call surface%area(area,diagnostic=err)
        correct=correct .and. err%ok .and. .not. surface%err%ok .and. abs(area-1.0_rk)<1.0e-13_rk
        call surface%err%reset()
        correct=correct .and. all(surface%samples()==cached) .and. all(surface%sample_count()==[3,2]) &
            .and. all(surface%parameters(1)==axis) .and. all(surface%sample_cells()==connectivity)
        call surface%area(area,quadrature_order=[0,2],diagnostic=err)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. area==0.0_rk
        call unset%area(area,diagnostic=err)
        correct=correct .and. .not. err%ok .and. unset%err%ok .and. area==0.0_rk
        call surface%area(area,quadrature_order=[1,-1])
        correct=correct .and. .not. surface%err%ok .and. area==0.0_rk
        overflow(:,1)=[0.0_rk,1.0e308_rk,0.0_rk,0.0_rk,1.0e308_rk,0.0_rk]
        overflow(:,2)=[0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        call unset%define(knots_u=[0.0_rk,0.0_rk,1.0_rk,2.0_rk,2.0_rk], &
            knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],points=overflow)
        call unset%area(area,diagnostic=err)
        correct=correct .and. .not.err%ok .and. ieee_is_finite(area) .and. area>0.0_rk
        call ut%test(ti)%check(name="Area handles orientation, diagnostics and invalid inputs", &
            res=correct,expected=.true., &
            msg="Area integration must preserve caller state and reject invalid counts or geometry safely.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_area_honors_private_diagnosti

    subroutine check_analysis_returns_consistent(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(diagnostic) :: err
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
        call surface%define(degree=[2,2],counts=[4,3],points=controls,weights=weights)
        call surface%sample(counts=[3, 4])
        cached=surface%samples()
        call surface%ansatz_element(2,basis,gradient,measure,quadrature_order=[3,2],Xg=points, &
            d2Tgc_dXg2=hessian,diagnostic=err,dXg_dXt=jacobian)
        correct=err%ok .and. all(shape(jacobian)==[3,2,6])
        reference=jacobian
        call cad_integration%gauss_legendre([0.0_rk,1.0_rk],[0.0_rk,1.0_rk],[2,1],rule,rule_weights)
        do ig=1,6
            xi=[0.5_rk+0.5_rk*rule(ig,1),rule(ig,2)]
            call surface%ansatz(2,ig,point_basis,point_gradient,point_measure,quadrature_order=[3,2], &
                d2Tgc_dXg2=point_hessian,diagnostic=err,Xg=point,dXg_dXt=point_jacobian)
            correct=correct .and. err%ok .and. maxval(abs(point-points(:,ig)))<1.0e-13_rk &
                .and. maxval(abs(point_jacobian-jacobian(:,:,ig)))<1.0e-13_rk &
                .and. maxval(abs(point_hessian-hessian(:,:,:,ig)))<1.0e-11_rk &
                .and. maxval(abs(point_gradient-gradient(:,:,ig)))<1.0e-12_rk &
                .and. maxval(abs(point_basis-basis(:,ig)))<1.0e-13_rk &
                .and. abs(point_measure-measure(ig))<1.0e-13_rk &
                .and. maxval(abs(point-surface%evaluate(xi)))<1.0e-13_rk
            do d=1,2
                step=0.0_rk
                step(d)=h
                plus=surface%evaluate(xi+step)
                minus=surface%evaluate(xi-step)
                correct=correct .and. maxval(abs((plus-minus)/(2.0_rk*h)-jacobian(:,d,ig)))<2.0e-9_rk
            end do
        end do
        call surface%ansatz_element(2,basis,gradient,measure,quadrature_order=[3,2],Xg=points,diagnostic=err,dXg_dXt=jacobian)
        correct=correct .and. err%ok .and. maxval(abs(jacobian-reference))<1.0e-13_rk &
            .and. all(surface%samples()==cached) .and. all(surface%sample_count()==[3,4])
        call ut%test(ti)%check(name="Analysis returns consistent points and geometry Jacobians", &
            res=correct,expected=.true., &
            msg="Scalar and reused element data must agree with rational geometry and finite differences.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_analysis_returns_consistent

    subroutine check_geometry_analysis_clears(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(diagnostic) :: err
        real(rk) :: singular_u, xi(2), point_measure
        real(rk), allocatable :: rule(:,:), rule_weights(:), basis(:,:), gradient(:,:,:), measure(:), points(:,:)
        real(rk), allocatable :: jacobian(:,:,:), hessian(:,:,:,:), point_basis(:), point_gradient(:,:), point(:)
        real(rk), allocatable :: point_jacobian(:,:), point_hessian(:,:,:), cached(:,:)
        logical :: correct

        call cad_integration%gauss_legendre([0.0_rk,1.0_rk],[0.0_rk,1.0_rk],[1,0],rule,rule_weights)
        singular_u=rule(2,1)
        call surface%define(degree=[1,1],counts=[2,2], &
            points=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,-singular_u,1.0_rk-singular_u],[4,2]))
        call surface%sample(counts=[3, 2])
        cached=surface%samples()
        xi=rule(1,:)
        call surface%ansatz(1,1,point_basis,point_gradient,point_measure,quadrature_order=[2,1], &
            diagnostic=err,Xg=point,dXg_dXt=point_jacobian)
        correct=err%ok .and. maxval(abs(point-[xi(1),(xi(1)-singular_u)*xi(2)]))<1.0e-14_rk &
            .and. maxval(abs(point_jacobian-reshape([1.0_rk,xi(2),0.0_rk,xi(1)-singular_u],[2,2])))<1.0e-14_rk
        call surface%ansatz_element(1,basis,gradient,measure,quadrature_order=[2,1],Xg=points, &
            d2Tgc_dXg2=hessian,diagnostic=err,dXg_dXt=jacobian)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. all(basis==0.0_rk) &
            .and. all(gradient==0.0_rk) .and. all(measure==0.0_rk) .and. all(points==0.0_rk) &
            .and. all(jacobian==0.0_rk) .and. all(hessian==0.0_rk)
        call surface%ansatz(1,2,point_basis,point_gradient,point_measure,quadrature_order=[2,1], &
            d2Tgc_dXg2=point_hessian,diagnostic=err,Xg=point,dXg_dXt=point_jacobian)
        correct=correct .and. .not. err%ok .and. surface%err%ok .and. all(point_basis==0.0_rk) &
            .and. all(point_gradient==0.0_rk) .and. point_measure==0.0_rk .and. all(point==0.0_rk) &
            .and. all(point_jacobian==0.0_rk) .and. all(point_hessian==0.0_rk) &
            .and. all(surface%samples()==cached) .and. all(surface%sample_count()==[3,2])
        call surface%rectangle([3.0e-162_rk,3.0e-162_rk],[2,2])
        call surface%ansatz_element(1,basis,gradient,measure,quadrature_order=[2,2],diagnostic=err,dXg_dXt=jacobian)
        correct=correct .and. .not. err%ok .and. all(measure==0.0_rk) .and. all(jacobian==0.0_rk)
        call surface%ansatz(1,1,point_basis,point_gradient,point_measure,quadrature_order=[2,2],diagnostic=err, &
            dXg_dXt=point_jacobian)
        correct=correct .and. .not. err%ok .and. point_measure==0.0_rk .and. all(point_jacobian==0.0_rk)
        call ut%test(ti)%check(name="Late singular points clear all analysis outputs", &
            res=correct,expected=.true., &
            msg="A failed element must clear earlier point and Jacobian columns without changing cached data.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_geometry_analysis_clears

    subroutine check_periodic_surface_removes_knot(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: geometry, reference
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
            call reference%define(knots_u=knots,knots_v=knots,points=controls,weights=weights,degree=[2,2], &
                wrap_parameters=[.true.,.true.])
            if(model==2) call reference%set_weights(2.0_rk+0.0_rk*weights)
            expected=reference%evaluate(xi)
            do d=1,2
                geometry=reference
                call geometry%insert_knots(d,[insertion(d)],[2])
                call geometry%remove_knots(d,[insertion(d)],[2],removed)
                correct=correct .and. geometry%err%ok .and. all(removed==2)
                if(.not.geometry%err%ok) cycle
                correct=correct .and. all(geometry%control_count()==6)
                if(any(geometry%control_count()/=6)) cycle
                correct=correct .and. all(geometry%control_count()==6) &
                    .and. maxval(abs(geometry%control_points()-controls))<2.0e-12_rk &
                    .and. maxval(abs(geometry%stored_weights()-reference%stored_weights()))<2.0e-12_rk &
                    .and. maxval(abs(geometry%knots(d)-knots))<2.0e-14_rk &
                    .and. geometry%parameter_topology(d)=="periodic" &
                    .and. geometry%parameter_wrapping(d) &
                    .and. maxval(abs(geometry%evaluate(xi)-expected))<2.0e-12_rk &
                    .and. maxval(abs(geometry%evaluate(xi+[4.0_rk,-4.0_rk])-expected))<2.0e-12_rk
            end do
        end do
        constant_controls(:,1)=3.0_rk
        constant_controls(:,2)=5.0_rk
        constant_controls(:,3)=7.0_rk
        call geometry%define(knots_u=[-0.5_rk,-0.5_rk,-0.5_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk, &
                1.0_rk,1.5_rk,1.5_rk,1.5_rk],knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], &
            points=constant_controls,degree=[3,1])
        call geometry%remove_knots(1,[0.5_rk],[3],removed)
        correct=correct .and. geometry%err%ok .and. all(removed==3) &
            .and. all(geometry%control_count()==[4,2]) .and. geometry%parameter_topology(1)=="periodic"
        call ut%test(ti)%check(name="Periodic knot removal handles both directions", &
            res=correct,expected=.true., &
            msg="Cyclic removal must restore controls, positive weights, active knots and wrapped geometry.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_periodic_surface_removes_knot

    subroutine check_knot_removal_reports_only(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: geometry, missing, space
        integer, allocatable :: removed(:)
        real(rk), allocatable :: controls(:,:),knots(:)
        logical :: correct

        call geometry%define(degree=[1,1],counts=[2,2], &
            points=reshape([1.0_rk,2.0_rk,1.0_rk,2.0_rk,1.0_rk,1.0_rk,2.0_rk,2.0_rk],[4,2]))
        call geometry%insert_knots(1,[0.5_rk],[1])
        controls=geometry%control_points()
        knots=geometry%knots(1)
        call geometry%remove_knots(1,[0.5_rk,0.0_rk],[1,1],removed)
        correct=.not.geometry%err%ok .and. all(removed==0)
        call geometry%err%reset()
        correct=correct .and. all(geometry%control_points()==controls) .and. all(geometry%knots(1)==knots)
        call geometry%remove_knots(1,[0.5_rk],[1],removed)
        correct=correct .and. geometry%err%ok .and. all(removed==1)
        call missing%remove_knots(1,[0.5_rk],[1],removed)
        correct=correct .and. .not.missing%err%ok .and. all(removed==0)
        call space%define(degree=[1,1], &
            breaks_u=[0.0_rk,1.0_rk],continuity_u=[-1,-1], &
            breaks_v=[0.0_rk,1.0_rk],continuity_v=[-1,-1])
        call space%remove_knots(1,[0.5_rk],[1],removed)
        correct=correct .and. .not.space%err%ok .and. all(removed==0)
        call ut%test(ti)%check(name="Knot removal validates geometry and reports committed counts", &
            res=correct,expected=.true., &
            msg="A later invalid request must leave controls and counts unchanged; missing geometry is recoverable.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_knot_removal_reports_only

    subroutine check_spline_clears_derived_caches(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: geometry
        real(rk), parameter :: controls(4,1)=reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk],[4,1])
        real(rk), allocatable :: points(:,:), parameters(:), Bs(:,:), weights(:)
        logical :: correct
        integer :: i

        call geometry%define(counts=[2,2],points=controls)
        call geometry%sample(counts=[3, 2])
        points=geometry%samples()
        parameters=geometry%parameters(1)
        call geometry%define(counts=[2,2],points=controls,weights=[-1.0_rk,1.0_rk,1.0_rk,1.0_rk])
        correct=.not.geometry%err%ok
        call geometry%err%reset()
        correct=correct .and. all(geometry%samples()==points) .and. size(geometry%elements())>0 .and. &
            size(geometry%control_cells())>0 .and. size(geometry%sample_cells())>0
        call geometry%define(counts=[2,2],points=controls+10.0_rk)
        correct=correct .and. all(geometry%sample_count()==0) .and. size(geometry%samples())==0 .and. &
            size(geometry%elements())==4 .and. size(geometry%control_cells())==4 .and. &
            size(geometry%sample_cells())==0 .and. all(geometry%parameters(1)==parameters)
        call geometry%sample()
        correct=correct .and. maxval(abs(geometry%samples()-points-10.0_rk))<1.0e-13_rk
        call geometry%elevate_degree(direction=1,degree_steps=1)
        correct=correct .and. all(geometry%degree()==[2,1]) .and. size(geometry%elements())==6 .and. &
            size(geometry%samples())==0
        call geometry%sample()
        call geometry%define(degree=[1,1],breaks_u=[0.0_rk,1.0_rk],continuity_u=[-1,-1], &
            breaks_v=[0.0_rk,1.0_rk],continuity_v=[-1,-1])
        correct=correct .and. geometry%err%ok .and. size(geometry%samples())==0 .and. &
            size(geometry%elements())==4 .and. size(geometry%control_cells())==0 .and. &
            size(geometry%sample_cells())==0 .and. all(geometry%parameters(1)==parameters)
        weights=[(0.1_rk*real(i,rk),i=1,4)]
        call geometry%define(counts=[2,2],points=controls+0.1_rk,weights=weights)
        call geometry%sample(counts=[3, 2])
        points=geometry%samples()
        call geometry%insert_knots(1,[0.25_rk],[0],scalar_map=Bs)
        call geometry%elevate_degree(1,0)
        correct=correct .and. geometry%err%ok .and. all(geometry%control_points()==controls+0.1_rk) .and. &
            all(geometry%stored_weights()==weights) .and. all(geometry%samples()==points) .and. size(geometry%elements())>0 &
            .and. all(matmul(Bs,controls)==controls)
        call ut%test(ti)%check(name="Only valid spline replacements clear derived caches", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_spline_clears_derived_caches

    subroutine check_slices_preserve_exact_polynomi(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(curve_t) :: curve, row, plus, minus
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
            call surface%define(knots_u=knot1,knots_v=knot2,points=controls,degree=degree)
            if (model==2) call surface%set_weights(weights)
            if (model==3) call surface%set_weights(2.0_rk+0.0_rk*weights)
            do dir=1,2
                do k=1,size(fixed)
                    curve=surface%slice(dir,fixed(k))
                    correct=correct .and. curve%is_valid() .and. curve%degree()==degree(3-dir) .and. &
                        all(curve%knots()==surface%knots(3-dir)) .and. (curve%is_rational().eqv.(model==2))
                    if (.not.curve%err%ok) cycle
                    if (model/=2) correct=correct .and. size(curve%stored_weights())==0
                    do p=1,size(parameters)
                        xi(dir)=fixed(k)
                        xi(3-dir)=parameters(p)
                        correct=correct .and. maxval(abs(curve%evaluate(parameters(p))-surface%evaluate(xi)))<2.0e-12_rk
                        do n=1,3
                            order=0
                            order(3-dir)=n
                            call surface%derivative_order(xi,order,basis)
                            call curve%derivative_order(parameters(p),n,trace_basis)
                            correct=correct .and. maxval(abs(matmul(trace_basis,curve%control_points())- &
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
                call row%define(knots_u=surface%knots(3-dir),points=row_controls,degree=degree(3-dir))
                if (model==2) call row%set_weights(row_weights)
                curve=surface%slice(dir,0.0_rk)
                correct=correct .and. maxval(abs(curve%evaluate(0.43_rk)-row%evaluate(0.43_rk)))>1.0e-3_rk
                plus=surface%slice(dir,0.31_rk+h)
                minus=surface%slice(dir,0.31_rk-h)
                call plus%derivative_order(0.43_rk,1,plus_basis)
                call minus%derivative_order(0.43_rk,1,minus_basis)
                finite_difference=(matmul(plus_basis,plus%control_points())-matmul(minus_basis,minus%control_points()))/(2*h)
                xi(dir)=0.31_rk
                xi(3-dir)=0.43_rk
                call surface%derivative_order(xi,[1,1],basis)
                expected=matmul(basis,controls)
                correct=correct .and. maxval(abs(finite_difference-expected))<2.0e-7_rk
            end do
        end do
        call surface%define(counts=[2,2],points=reshape([1.0e300_rk,0.0_rk,1.0e300_rk,0.0_rk],[4,1]), &
            weights=[1.0e-300_rk,1.0e300_rk,1.0e-300_rk,1.0e300_rk])
        curve=surface%slice(1,0.5_rk)
        correct=correct .and. curve%err%ok
        if (curve%err%ok) correct=correct .and. maxval(abs(curve%control_points()/1.0e-300_rk-1.0_rk))<1.0e-13_rk
        smallest=nearest(0.0_rk,1.0_rk)
        call surface%define(counts=[2,2],points=reshape([0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,1]), &
            weights=[smallest,2*smallest,2*smallest,2*smallest])
        curve=surface%slice(1,0.5_rk)
        correct=correct .and. curve%err%ok
        if (curve%err%ok) correct=correct .and. maxval(abs(curve%evaluate(0.5_rk)-4.0_rk/7))<1.0e-13_rk
        call ut%test(ti)%check(name="Slices retain unclamped polynomial and rational traces", &
            res=correct,expected=.true., &
            msg="Both directions, endpoint contraction and tangent/mixed derivatives must match the source.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_slices_preserve_exact_polynomi

    subroutine check_slices_retain_periodic_own(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(curve_t) :: curve, shifted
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
        call surface%define(knots_u=knot,knots_v=knot,points=controls,weights=weights,degree=[2,2],wrap_parameters=[.true.,.true.])
        call surface%sample(counts=[4, 3])
        points=surface%samples()
        parameters1=surface%parameters(1)
        parameters2=surface%parameters(2)
        correct=.true.
        do dir=1,2
            curve=surface%slice(dir,1.1_rk)
            shifted=surface%slice(dir,5.1_rk,wrap=.false.)
            correct=correct .and. shifted%err%get_code()==1167 .and. shifted%err%get_location()=="slice" .and. &
                shifted%err%get_category()=="parameterization" .and. shifted%err%has_error()
            shifted=surface%slice(dir,5.1_rk)
            correct=correct .and. curve%is_valid() .and. curve%parameter_wrapping() &
                .and. curve%parameter_topology()=="periodic"
            if (.not.curve%err%ok .or. .not.shifted%err%ok) cycle
            xi(dir)=1.1_rk
            xi(3-dir)=0.73_rk
            expected=surface%evaluate(xi)
            correct=correct .and. maxval(abs(curve%evaluate(4.73_rk)-expected))<1.0e-12_rk &
                .and. maxval(abs(shifted%evaluate(0.73_rk)-expected))<1.0e-12_rk
            curve=surface%slice(dir,4.0_rk)
            shifted=surface%slice(dir,0.0_rk)
            correct=correct .and. maxval(abs(curve%control_points()-shifted%control_points()))<1.0e-13_rk
            call curve%set_control_points(curve%control_points()+1.0_rk)
        end do
        correct=correct .and. surface%err%ok .and. all(surface%control_points()==controls) &
            .and. all(surface%stored_weights()==weights) .and. all(surface%samples()==points) &
            .and. all(surface%parameters(1)==parameters1) .and. all(surface%parameters(2)==parameters2) &
            .and. all(surface%sample_count()==[4,3]) .and. all(surface%knots(1)==knot) .and. all(surface%knots(2)==knot)
        call ut%test(ti)%check(name="Periodic slices own independent geometry", &
            res=correct,expected=.true.,msg="Extraction and result edits must preserve every source geometry and sample array.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_slices_retain_periodic_own

    subroutine check_slice_failures_return_result(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, missing, space
        type(curve_t) :: curve
        real(rk), allocatable :: points(:,:), controls(:,:)
        logical :: correct
        integer :: dir

        call surface%rectangle([2.0_rk,3.0_rk],[2,2])
        call surface%sample(counts=[3, 2])
        points=surface%samples()
        controls=surface%control_points()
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
        call space%define(degree=[1,1],breaks_u=[0.0_rk,1.0_rk],continuity_u=[-1,-1], &
            breaks_v=[0.0_rk,1.0_rk],continuity_v=[-1,-1])
        curve=space%slice(1,0.5_rk)
        correct=correct .and. .not.curve%err%ok .and. space%err%ok
        call surface%err%set(code=100,severity=1,category="slice_test",message="Retain this source diagnostic.", &
            location="slice",suggestion="Reset the source diagnostic before extraction.")
        curve=surface%slice(1,0.5_rk)
        correct=correct .and. .not.curve%err%ok .and. .not.surface%err%ok
        call surface%err%reset()
        correct=correct .and. all(surface%control_points()==controls) .and. all(surface%samples()==points)
        call surface%define(knots_u=[-huge(1.0_rk),-huge(1.0_rk),huge(1.0_rk),huge(1.0_rk)], &
            knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],points=controls,degree=[1,1])
        curve=surface%slice(1,-huge(1.0_rk))
        correct=correct .and. .not.curve%err%ok .and. surface%err%ok &
            .and. all(surface%control_points()==controls) &
            .and. all(surface%knots(1)==[-huge(1.0_rk),-huge(1.0_rk),huge(1.0_rk),huge(1.0_rk)])
        call ut%test(ti)%check(name="Failed slices report diagnostics without changing the source", &
            res=correct,expected=.true., &
            msg="Invalid parameters, unavailable geometry and sticky diagnostics must remain recoverable.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_slice_failures_return_result

    subroutine check_restriction_splitting_preserve(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, patch, left, right
        real(rk), parameter :: knot1(5)=[-1.0_rk,0.0_rk,0.4_rk,1.0_rk,2.0_rk]
        real(rk), parameter :: knot2(7)=[-2.0_rk,-1.0_rk,0.0_rk,0.4_rk,1.0_rk,2.0_rk,3.0_rk]
        real(rk), parameter :: samples(4)=[0.13_rk,0.29_rk,0.57_rk,0.81_rk]
        real(rk) :: controls(12,3), weights(12), xi(2)
        real(rk), allocatable :: points(:,:), parameters1(:), parameters2(:), knots(:), basis(:), restricted_basis(:), &
            right_controls(:,:)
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
            call surface%define(knots_u=knot1,knots_v=knot2,points=controls,degree=degree,wrap_parameters=[.true.,.true.])
            if (model==2) call surface%set_weights(weights)
            call surface%sample(counts=[4, 3])
            points=surface%samples()
            parameters1=surface%parameters(1)
            parameters2=surface%parameters(2)
            do dir=1,2
                patch=surface%restrict(dir,0.13_rk,0.81_rk)
                correct=correct .and. patch%is_valid()
                if (.not.patch%err%ok) cycle
                knots=patch%knots(dir)
                correct=correct .and. all(patch%degree()==degree) .and. &
                    all(knots(:degree(dir)+1)==0.13_rk) .and. all(knots(size(knots)-degree(dir):)==0.81_rk) &
                    .and. all(patch%knots(3-dir)==surface%knots(3-dir)) &
                    .and. .not.patch%parameter_wrapping(dir) .and. patch%parameter_wrapping(3-dir) &
                    .and. size(patch%samples())==0 .and. size(patch%elements())>0
                do p=1,size(samples)
                    xi(dir)=samples(p)
                    xi(3-dir)=0.37_rk
                    correct=correct .and. maxval(abs(patch%evaluate(xi)-surface%evaluate(xi)))<1.0e-12_rk
                    call surface%derivative_order(xi,[1,1],basis)
                    call patch%derivative_order(xi,[1,1],restricted_basis)
                    correct=correct .and. &
                        maxval(abs(matmul(restricted_basis,patch%control_points())-matmul(basis,controls)))<1.0e-10_rk
                end do
                call surface%split(dir,0.53_rk,left,right)
                correct=correct .and. left%is_valid() .and. right%is_valid()
                if (.not.left%err%ok .or. .not.right%err%ok) cycle
                do p=1,3
                    xi(dir)=0.17_rk+0.36_rk*(p-1)
                    xi(3-dir)=0.37_rk
                    if (p<=2) correct=correct .and. maxval(abs(left%evaluate(xi)-surface%evaluate(xi)))<1.0e-12_rk
                    if (p>=2) correct=correct .and. maxval(abs(right%evaluate(xi)-surface%evaluate(xi)))<1.0e-12_rk
                end do
                right_controls=right%control_points()
                call left%set_control_points(left%control_points()+1.0_rk)
                call patch%set_control_points(patch%control_points()+2.0_rk)
                correct=correct .and. all(right%control_points()==right_controls)
            end do
            correct=correct .and. surface%err%ok .and. all(surface%control_points()==controls) &
                .and. all(surface%samples()==points) .and. all(surface%parameters(1)==parameters1) &
                .and. all(surface%parameters(2)==parameters2) .and. all(surface%sample_count()==[4,3]) .and. &
                size(surface%elements())>0
            if (model==2) correct=correct .and. all(surface%stored_weights()==weights)
        end do
        call ut%test(ti)%check(name="Restriction and splitting preserve independent tensor geometry", &
            res=correct,expected=.true., &
            msg="Both directions must retain parameters, rational derivatives and the untouched source caches.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_restriction_splitting_preserve

    subroutine check_splitting_discontinuous(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, patch, left, right, missing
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
                    call surface%define(knots_u=knot,knots_v=linear,points=controls,degree=degree)
                else
                    call surface%define(knots_u=linear,knots_v=knot,points=controls,degree=degree)
                end if
                call surface%split(dir,0.5_rk,left,right)
                correct=correct .and. left%is_valid() .and. right%is_valid()
                if (.not.left%err%ok .or. .not.right%err%ok) cycle
                xi(dir)=0.5_rk
                xi(3-dir)=0.25_rk
                expected_left=merge(2.0_rk,1.0_rk,p==0)+25
                expected_right=merge(7.0_rk,10.0_rk,p==0)+25
                correct=correct .and. maxval(abs(left%evaluate(xi)-expected_left))<1.0e-12_rk &
                    .and. maxval(abs(right%evaluate(xi)-expected_right))<1.0e-12_rk
                patch=surface%restrict(dir,0.0_rk,1.0_rk)
                correct=correct .and. patch%is_valid()
                if (.not.patch%err%ok) cycle
                xi(dir)=1.0_rk
                correct=correct .and. maxval(abs(patch%evaluate(xi)-line(nc(dir))-25))<1.0e-12_rk
                if (p==0) then
                    patch=surface%restrict(dir,0.25_rk,0.75_rk)
                    correct=correct .and. patch%is_valid()
                    xi(dir)=0.25_rk
                    correct=correct .and. maxval(abs(patch%evaluate(xi)-27.0_rk))<1.0e-12_rk
                    xi(dir)=0.75_rk
                    correct=correct .and. maxval(abs(patch%evaluate(xi)-32.0_rk))<1.0e-12_rk
                end if
            end do
        end do
        call surface%sample(counts=[3, 2])
        points=surface%samples()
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
            correct=correct .and. size(left%control_points())==0 .and. size(right%control_points())==0
        end do
        patch=surface%restrict(0,0.0_rk,0.5_rk)
        correct=correct .and. .not.patch%err%ok
        patch=missing%restrict(1,0.0_rk,0.5_rk)
        correct=correct .and. .not.patch%err%ok .and. missing%err%ok
        correct=correct .and. all(surface%control_points()==controls) .and. all(surface%samples()==points)
        call surface%err%set(code=100,severity=1,category="restrict_test",message="Retain this source diagnostic.", &
            location="split",suggestion="Reset the source diagnostic before extraction.")
        call surface%split(1,0.5_rk,left,right)
        correct=correct .and. .not.left%err%ok .and. .not.right%err%ok .and. .not.surface%err%ok
        call surface%err%reset()
        call ut%test(ti)%check(name="Splitting handles breaks, degree zero and invalid intervals", &
            res=correct,expected=.true., &
            msg="Endpoints use one-sided traces; invalid split outputs must both be empty without source edits.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_splitting_discontinuous

    subroutine check_parameter_maps_preserve_full(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, reversed, mapped, roundtrip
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
            call surface%define(knots_u=knot1,knots_v=knot2,points=controls,degree=degree)
            active_weights=weights
            if (model==3) active_weights=1.3_rk
            if (model==4) active_weights=[(2.0_rk+4*epsilon(1.0_rk)*mod(i,3),i=1,15)]
            if (model>1) call surface%set_weights(active_weights)
            call surface%sample(counts=[4, 3])
            points=surface%samples()
            parameters1=surface%parameters(1)
            parameters2=surface%parameters(2)
            call surface%infer_control_count()
            call surface%infer_degree()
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
                knots=surface%knots(dir)
                correct=correct .and. all(reversed%control_points()==controls(order,:)) .and. &
                    all(mapped%control_points()==controls) &
                    .and. all(reversed%knots(dir)==1.0_rk-knots(size(knots):1:-1)) &
                    .and. all(mapped%knots(dir)==-3.0_rk+8*knots) .and. all(mapped%degree()==degree) &
                    .and. all(mapped%control_count()==[5,3]) .and. all(mapped%sample_count()==0) .and. size(reversed%samples())==0
                if (model>1) then
                    correct=correct .and. all(reversed%stored_weights()==active_weights(order)) .and. &
                        all(mapped%stored_weights()==active_weights)
                else
                    correct=correct .and. size(reversed%stored_weights())==0 .and. size(mapped%stored_weights())==0
                end if
                xi=[0.37_rk,0.63_rk]
                source_xi=xi
                source_xi(dir)=1-xi(dir)
                mapped_xi=xi
                mapped_xi(dir)=-3+8*xi(dir)
                correct=correct .and. maxval(abs(reversed%evaluate(xi)-surface%evaluate(source_xi)))<1.0e-12_rk &
                    .and. maxval(abs(mapped%evaluate(mapped_xi)-surface%evaluate(xi)))<1.0e-12_rk
                do k=1,size(orders,2)
                    call reversed%derivative_order(xi,orders(:,k),transformed_basis)
                    call surface%derivative_order(source_xi,orders(:,k),basis)
                    correct=correct .and. maxval(abs(matmul(transformed_basis,reversed%control_points())- &
                        (-1)**orders(dir,k)*matmul(basis,controls)))<2.0e-10_rk
                    call mapped%derivative_order(mapped_xi,orders(:,k),transformed_basis)
                    call surface%derivative_order(xi,orders(:,k),basis)
                    correct=correct .and. maxval(abs(matmul(transformed_basis,mapped%control_points())- &
                        8.0_rk**(-orders(dir,k))*matmul(basis,controls)))<2.0e-10_rk
                end do
                do k=0,1
                    xi(dir)=real(k,rk)
                    source_xi=xi
                    source_xi(dir)=1-xi(dir)
                    correct=correct .and. maxval(abs(reversed%evaluate(xi)-surface%evaluate(source_xi)))<1.0e-12_rk
                end do
                roundtrip=reversed%reverse(dir)
                correct=correct .and. all(roundtrip%control_points()==controls) .and. all(roundtrip%knots(dir)==knots)
                roundtrip=mapped%reparameterize(dir,0.0_rk,1.0_rk)
                correct=correct .and. all(roundtrip%knots(dir)==knots)
                call reversed%set_control_points(reversed%control_points()+1.0_rk)
            end do
            correct=correct .and. surface%err%ok .and. all(surface%control_points()==controls) .and. &
                all(surface%samples()==points) &
                .and. all(surface%parameters(1)==parameters1) .and. all(surface%parameters(2)==parameters2) &
                .and. all(surface%degree()==degree) .and. all(surface%control_count()==[5,3])
        end do
        call ut%test(ti)%check(name="Parameter maps preserve knots, weights and mixed derivatives", &
            res=correct,expected=.true., &
            msg="Reversal and affine scaling must preserve rational geometry and leave source samples untouched.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_parameter_maps_preserve_full

    subroutine check_parameter_maps_retain_periodic(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, reversed, mapped, missing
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
        call surface%define(knots_u=knot,knots_v=knot,points=controls,weights=weights,degree=[2,2],wrap_parameters=[.true.,.true.])
        call surface%sample(counts=[4, 3])
        points=surface%samples()
        correct=.true.
        do dir=1,2
            reversed=surface%reverse(dir)
            mapped=surface%reparameterize(dir,-2.0_rk,6.0_rk)
            correct=correct .and. reversed%is_valid() .and. mapped%is_valid() &
                .and. reversed%parameter_wrapping(dir) .and. mapped%parameter_wrapping(dir) &
                .and. reversed%parameter_topology(dir)=="periodic" .and. mapped%parameter_topology(dir)=="periodic"
            if (.not.reversed%err%ok .or. .not.mapped%err%ok) cycle
            xi=[0.73_rk,1.1_rk]
            source_xi=xi
            source_xi(dir)=4-xi(dir)
            mapped_xi=xi
            mapped_xi(dir)=-2+2*xi(dir)+8
            xi(dir)=xi(dir)+4
            correct=correct .and. maxval(abs(reversed%evaluate(xi)-surface%evaluate(source_xi)))<1.0e-12_rk
            xi(dir)=xi(dir)-4
            correct=correct .and. maxval(abs(mapped%evaluate(mapped_xi)-surface%evaluate(xi)))<1.0e-12_rk
        end do
        correct=correct .and. all(surface%control_points()==controls) .and. all(surface%samples()==points)
        call surface%define(knots_u=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk], &
            knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=[1,1], &
            points=reshape([0.0_rk,1.0_rk,10.0_rk,12.0_rk,100.0_rk,101.0_rk,110.0_rk,112.0_rk],[8,1]))
        reversed=surface%reverse(1)
        correct=correct .and. maxval(abs(reversed%evaluate([0.5_rk,0.25_rk])-26.0_rk))<1.0e-12_rk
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
        correct=correct .and. size(mapped%control_points())==0
        call surface%define(knots_u=[-2.0_rk,-1.0_rk,0.0_rk,0.5_rk,1.0_rk,2.0_rk,3.0_rk], &
            knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],points=surface%control_points(),degree=[2,1])
        mapped=surface%reparameterize(1,0.75_rk*huge(1.0_rk),huge(1.0_rk))
        correct=correct .and. .not.mapped%err%ok .and. surface%err%ok
        call surface%sample(counts=[3, 2])
        points=surface%samples()
        data(:,1)=[0.0_rk,1.0_rk]
        data(:,2)=[0.0_rk,ieee_value(0.0_rk,ieee_quiet_nan)]
        call surface%to_nurbs(data)
        correct=correct .and. .not.surface%err%ok
        call surface%err%reset()
        correct=correct .and. all(surface%samples()==points)
        call surface%err%set(code=100,severity=1,category="parameter_test",message="Retain this source diagnostic.", &
            location="reverse",suggestion="Reset the source diagnostic before parameter mapping.")
        reversed=surface%reverse(1)
        mapped=surface%reparameterize(1,0.0_rk,1.0_rk)
        correct=correct .and. .not.reversed%err%ok .and. .not.mapped%err%ok .and. .not.surface%err%ok
        call ut%test(ti)%check(name="Periodic parameter maps reject numerical loss atomically", &
            res=correct,expected=.true., &
            msg="Wrapping, discontinuities, invalid intervals and failed affine samples must remain consistent.", &
            group="core_surface")
        ti = ti + 1

        ! The u axis has two independent linear segments and v has periodic quadratic control layers.
        do j=1,6
            do i=1,4
                node=i+4*(j-1)
                controls(node,:)=[real(i,rk),ring(j),ring(j)*i]
                weights(node)=(1.0_rk+0.1_rk*i)*line_weights(j)
            end do
        end do
        call surface%err%reset()
        call surface%define(knots_u=[-2.0_rk,-2.0_rk,1.0_rk,1.0_rk,3.0_rk,3.0_rk],knots_v=knot, &
            points=controls(:24,:),weights=weights(:24),degree=[1,2],wrap_parameters=[.false.,.true.])
        call surface%sample(counts=[4, 3])
        points=surface%samples()
        mapped=surface%reparameterize(axes=[2,-1])
        correct=mapped%is_valid()
        if (correct) then
            correct=all(mapped%degree()==[2,1]) .and. all(mapped%control_count()==[6,4]) .and. &
                mapped%parameter_topology(1)=="periodic" .and. mapped%parameter_wrapping(1) .and. &
                .not.mapped%parameter_wrapping(2) .and. size(mapped%samples())==0 .and. all(mapped%knots(1)==knot)
            ! The reflected discontinuity is at -2+3-1=0; v=4.73 wraps to 0.73.
            do i=-1,1,2
                correct=correct .and. maxval(abs(mapped%evaluate([4.73_rk,0.0_rk],side=[0,i]) &
                    -surface%evaluate([1.0_rk,0.73_rk],side=[-i,0])))<2.0e-12_rk
            end do
            call mapped%set_control_points(99.0_rk,index=1,coordinate=1)
            correct=correct .and. all(surface%samples()==points) .and. all(surface%control_points()==controls(:24,:))
        end if
        mapped=surface%reparameterize(axes=[-1,1])
        correct=correct .and. .not.mapped%err%ok .and. surface%is_valid()
        ! The second axis cannot be reflected without merging two distinct knots near one.
        call surface%define(knots_u=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],knots_v=[0.0_rk,0.0_rk,2.0_rk**(-56),1.0_rk,1.0_rk], &
            points=controls(:6,:),degree=[1,1])
        mapped=surface%reparameterize(axes=[2,1])
        correct=correct .and. mapped%is_valid()
        mapped=surface%reparameterize(axes=[-2,1])
        correct=correct .and. .not.mapped%err%ok .and. surface%is_valid()
        call mapped%err%reset()
        correct=correct .and. size(mapped%control_points())==0 .and. size(mapped%knots(1))==0 .and. size(mapped%knots(2))==0
        call ut%test(ti)%check(name="Axis reversal carries periodicity and swaps one-sided traces", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_parameter_maps_retain_periodic

    subroutine check_projection_escapes_singular(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(diagnostic) :: err
        real(rk), parameter :: controls(6,3)=reshape([0.0_rk,0.5_rk,1.0_rk,0.0_rk,0.5_rk,1.0_rk, &
            0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk],[6,3])
        real(rk), parameter :: query(3)=[1.0e-6_rk,0.0_rk,0.5_rk]
        real(rk) :: parameter(2), point(3), expected
        logical :: correct

        call surface%define(counts=[3,2],points=controls)
        expected=(0.5e-6_rk)**(1.0_rk/3)
        call surface%closest_point(query,1.0e-12_rk,80,parameter,point,initial_parameters=[0.0_rk,0.0_rk],diagnostic=err)
        correct=err%ok .and. surface%err%ok .and. maxval(abs(parameter-[expected,0.0_rk]))<1.0e-8_rk
        correct=correct .and. maxval(abs(point-surface%evaluate(parameter)))<1.0e-13_rk
        call surface%closest_point(query,1.0e-12_rk,80,parameter,point,diagnostic=err)
        correct=correct .and. err%ok .and. maxval(abs(parameter-[expected,0.0_rk]))<1.0e-8_rk
        call ut%test(ti)%check(name="Projection escapes a singular Hessian on a regular parabola", &
            res=correct,expected=.true., &
            msg="A singular distance Hessian must not reject a full-rank surface with a feasible descent direction.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_projection_escapes_singular

    subroutine check_projection_supports_rational(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: source, surface
        type(diagnostic) :: err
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
            call source%define(counts=[2,2],points=scale_*controls,weights=weights)
            surface=source%reparameterize(1,-2.0_rk,6.0_rk)
            call surface%sample(counts=[3, 4])
            points=surface%samples()
            parameters1=surface%parameters(1)
            parameters2=surface%parameters(2)
            target=surface%evaluate([0.48_rk,0.67_rk])
            query=target+scale_*[0.0_rk,0.0_rk,0.4_rk,-0.3_rk]
            call surface%closest_point(query,1.0e-12_rk,60,parameter,point,initial_parameters=[-1.5_rk,0.1_rk],diagnostic=err)
            correct=correct .and. err%ok .and. maxval(abs(parameter-[0.48_rk,0.67_rk]))<1.0e-9_rk &
                .and. maxval(abs(point/scale_-target/scale_))<1.0e-10_rk
            call surface%closest_point(scale_*[-0.2_rk,0.5_rk,0.4_rk,-0.3_rk],1.0e-12_rk,60,parameter,point, &
                initial_parameters=[0.0_rk,0.9_rk],diagnostic=err)
            correct=correct .and. err%ok .and. maxval(abs(parameter-[-2.0_rk,0.25_rk]))<1.0e-9_rk &
                .and. maxval(abs(point/scale_-[0.0_rk,0.5_rk,0.0_rk,0.0_rk]))<1.0e-10_rk
            call surface%err%set(code=100,severity=1,category="projection_test",message="Retain this source diagnostic.", &
                location="closest_point",suggestion="Use a caller-owned diagnostic for this projection.")
            call surface%closest_point(query,1.0e-12_rk,60,parameter,point,initial_parameters=[0.0_rk,0.5_rk],diagnostic=err)
            correct=correct .and. err%ok .and. .not.surface%err%ok &
                .and. maxval(abs(parameter-[0.48_rk,0.67_rk]))<1.0e-9_rk
            call surface%err%reset()
            correct=correct .and. all(surface%samples()==points) .and. all(surface%parameters(1)==parameters1) &
                .and. all(surface%parameters(2)==parameters2) .and. all(surface%sample_count()==[3,4]) &
                .and. all(surface%control_points()==scale_*controls) .and. all(surface%stored_weights()==weights)
        end do
        call ut%test(ti)%check(name="Rational projection supports warm starts across scales", &
            res=correct,expected=.true., &
            msg="Normalized parameter solves must preserve four-coordinate rational geometry and source caches.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_projection_supports_rational

    subroutine check_nearest_queries_validate_prese(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, samples, missing
        type(diagnostic) :: err
        real(rk), parameter :: scales(2)=[1.0e200_rk,1.0e-200_rk]
        real(rk) :: parameter(2), point(3), wrong_point(2), sample_point(2), scale_, initial(2)
        integer :: i,id
        logical :: correct

        call surface%rectangle([1.0_rk,1.0_rk],[2,2])
        call missing%closest_point([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,point,diagnostic=err)
        correct=.not.err%ok .and. missing%err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        call surface%closest_point([0.3_rk],1.0e-12_rk,10,parameter,point,diagnostic=err)
        correct=correct .and. .not.err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        call surface%closest_point([0.3_rk,0.7_rk,ieee_value(0.0_rk,ieee_quiet_nan)],1.0e-12_rk,10,parameter,point,diagnostic=err)
        correct=correct .and. .not.err%ok .and. all(point==0.0_rk)
        call surface%closest_point([0.3_rk,0.7_rk,0.2_rk],-1.0_rk,10,parameter,point,diagnostic=err)
        correct=correct .and. .not.err%ok .and. surface%err%ok
        call surface%closest_point([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,-1,parameter,point,diagnostic=err)
        correct=correct .and. .not.err%ok .and. surface%err%ok
        call surface%closest_point([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,wrong_point,diagnostic=err)
        correct=correct .and. .not.err%ok .and. all(wrong_point==0.0_rk)
        call surface%closest_point([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,point,initial_parameters=[0.5_rk],diagnostic=err)
        correct=correct .and. .not.err%ok
        do i=1,2
            initial=[1.1_rk,0.5_rk]
            if (i==2) initial(1)=ieee_value(0.0_rk,ieee_quiet_nan)
            call surface%closest_point([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,point,initial_parameters=initial, &
                diagnostic=err)
            correct=correct .and. .not.err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        end do
        call surface%closest_point([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,0,parameter,point, &
            initial_parameters=[0.1_rk,0.2_rk],diagnostic=err)
        correct=correct .and. .not.err%ok .and. all(parameter==[0.1_rk,0.2_rk]) &
            .and. maxval(abs(point-surface%evaluate(parameter)))<1.0e-13_rk
        call surface%err%set(code=100,severity=1,category="projection_test",message="Retain this source diagnostic.", &
            location="closest_point",suggestion="Reset before projection or provide a caller-owned diagnostic.")
        call surface%closest_point([0.3_rk,0.7_rk,0.2_rk],1.0e-12_rk,10,parameter,point)
        correct=correct .and. .not.surface%err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        call surface%err%reset()
        ! Query-relative control differences must not erase a small regular tangent.
        call surface%define(counts=[2,2],points=reshape([0.0_rk,1.0e-20_rk,0.0_rk,1.0e-20_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[4,3]))
        call surface%closest_point([1.0_rk,0.0_rk,0.0_rk],1.0e-12_rk,10,parameter,point, &
            initial_parameters=[0.0_rk,0.0_rk],diagnostic=err)
        correct=correct .and. err%ok .and. maxval(abs(parameter-[1.0_rk,0.0_rk]))<1.0e-12_rk &
            .and. maxval(abs(point/[1.0e-20_rk,1.0_rk,1.0_rk]-[1.0_rk,0.0_rk,0.0_rk]))<1.0e-12_rk
        do i=1,size(scales)
            scale_=scales(i)
            call samples%define(counts=[2,2],points=reshape([-scale_,scale_,-scale_,scale_],[4,1]))
            call samples%sample(parameters=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk],[2,2]))
            call samples%nearest_sample([0.9_rk*scale_,99.0_rk],sample_point,parameter,id)
            correct=correct .and. id==2 .and. all(parameter==[1.0_rk,0.0_rk]) &
                .and. sample_point(1)==scale_ .and. sample_point(2)==0.0_rk
            call samples%nearest_sample([0.0_rk,99.0_rk],sample_point,parameter,id)
            correct=correct .and. id==1
            call samples%nearest_sample([ieee_value(0.0_rk,ieee_quiet_nan),0.0_rk],sample_point,parameter,id)
            correct=correct .and. id==0 .and. all(sample_point==0.0_rk) .and. all(parameter==0.0_rk)
        end do
        call samples%err%set(code=100,severity=1,category="projection_test",message="Retain this source diagnostic.", &
            location="nearest_point",suggestion="Reset before cached sample queries.")
        call samples%nearest_sample([0.0_rk,0.0_rk],sample_point,parameter,id)
        correct=correct .and. id==0 .and. all(sample_point==0.0_rk) .and. all(parameter==0.0_rk)
        call missing%nearest_sample([0.0_rk,0.0_rk],sample_point,parameter,id)
        correct=correct .and. id==0 .and. all(sample_point==0.0_rk)
        call samples%err%reset()
        call samples%nearest_sample([real(rk)::],parameters=parameter,id=id)
        correct=correct .and. id==0 .and. all(parameter==0.0_rk)
        call ut%test(ti)%check(name="Nearest queries validate inputs and preserve distance ordering", &
            res=correct,expected=.true., &
            msg="Check output reset, distance scaling, padding, ties and zero iterations.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_nearest_queries_validate_prese

    subroutine check_physical_knot_removal_covers(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: source, coarse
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
                call source%define(knots_u=knots(1:nc(1)+2,1),knots_v=knots(1:nc(2)+2,2),points=controls,weights=weights, &
                    degree=[1,1])
                call source%sample(counts=[3, 2])
                cached=source%samples()
                do sample=1,9
                    xi=[0.37_rk,0.63_rk]
                    xi(d)=real(sample-1,rk)/8.0_rk
                    points(sample,:)=source%evaluate(xi)
                end do
                coarse=source
                call coarse%remove_knots(d,[0.5_rk],[1],removed,tolerance=delta/2.0_rk,error_bound=bound)
                correct=correct .and. coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk &
                    .and. all(coarse%control_points()==controls) .and. all(coarse%samples()==cached)
                call coarse%remove_knots(d,[0.5_rk],[1],removed,tolerance=4.0_rk*delta,error_bound=bound)
                correct=correct .and. coarse%err%ok .and. all(removed==1) .and. all(coarse%control_count()==2)
                if(coarse%err%ok .and. all(coarse%control_count()==2)) then
                    observed=0.0_rk
                    do sample=1,9
                        xi=[0.37_rk,0.63_rk]
                        xi(d)=real(sample-1,rk)/8.0_rk
                        observed=max(observed,norm2(points(sample,:)-coarse%evaluate(xi)))
                    end do
                    correct=correct .and. abs(observed-delta)<1.0e-12_rk .and. observed<=bound+1.0e-12_rk &
                        .and. bound<=4.0_rk*delta .and. size(coarse%samples())==0
                end if
                coarse=source
                call coarse%remove_knots(d,[0.5_rk],[1],removed,tolerance=-1.0_rk,error_bound=bound)
                correct=correct .and. .not.coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk
                call coarse%err%reset()
                correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%samples()==cached) &
                    .and. source%err%ok .and. all(source%samples()==cached)
            end do
        end do
        call ut%test(ti)%check(name="Knot removal bounds error along both axes across weight gauges", &
            res=correct,expected=.true., &
            msg="The Euclidean error of a separable rational kink is delta in every tensor direction.", &
            group="core_surface")
        ti = ti + 1
    end subroutine check_physical_knot_removal_covers

    subroutine check_bezier_extraction_reconstructs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: source, piece
        type(surface_t), allocatable :: pieces(:)
        type(diagnostic) :: err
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
            call source%define(knots_u=knot1,knots_v=knot2,points=controls,degree=[2,1])
            gauge=1.0_rk
            weights=1.3_rk
            if (model==3) gauge=1.0e-200_rk
            if (model==4) gauge=1.0e200_rk
            if (model>=3) weights=gauge*[(1.0_rk+0.07_rk*i,i=1,12)]
            if (model>1) call source%set_weights(weights)
            call source%sample(counts=[4, 3])
            cached=source%samples()
            parameters1=source%parameters(1)
            parameters2=source%parameters(2)
            elements=source%elements()
            display=source%sample_cells()
            call source%bezier(pieces,diagnostic=err)
            correct=correct .and. err%ok .and. size(pieces)==4
            if (.not.err%ok .or. size(pieces)/=4) cycle
            do ie=1,size(pieces)
                e1=mod(ie-1,2)+1
                e2=(ie-1)/2+1
                call source%bezier(ie,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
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
                    .and. all(ids==elements(ie,:)) .and. all(piece%degree()==[2,1]) &
                    .and. all(piece%control_count()==[3,2]) .and. all(piece%sample_count()==0) .and. size(piece%samples())==0 &
                    .and. .not.piece%parameter_wrapping(1) .and. .not.piece%parameter_wrapping(2)
                correct=correct .and. all(bounds(:,1)==[0.5_rk*(e1-1),0.5_rk*e1]) &
                    .and. all(bounds(:,2)==knot2(e2+1:e2+2))
                piece_controls=piece%control_points()
                if (model==1) then
                    correct=correct .and. size(piece%stored_weights())==0 &
                        .and. maxval(abs(piece_controls-matmul(transpose(C),controls(ids,:))))<1.0e-12_rk
                else
                    homogeneous(:,4)=weights/maxval(weights)
                    do d=1,3
                        homogeneous(:,d)=controls(:,d)*homogeneous(:,4)
                    end do
                    expected=matmul(transpose(C),homogeneous(ids,:))
                    expected=expected/maxval(expected(:,4))
                    actual=expected
                    piece_weights=piece%stored_weights()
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
                correct=correct .and. maxval(abs(piece%evaluate(xi)-source%evaluate(xi)))<1.0e-12_rk &
                    .and. maxval(abs(pieces(ie)%evaluate(xi)-source%evaluate(xi)))<1.0e-12_rk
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
            independent=pieces(2)%control_points()
            call pieces(1)%set_control_points(pieces(1)%control_points()+10.0_rk)
            correct=correct .and. all(pieces(2)%control_points()==independent) .and. source%err%ok &
                .and. all(source%control_points()==controls) .and. all(source%samples()==cached) &
                .and. all(source%parameters(1)==parameters1) .and. all(source%parameters(2)==parameters2) &
                .and. all(source%elements()==elements) .and. all(source%sample_cells()==display)
            if (model>1) correct=correct .and. all(source%stored_weights()==weights)
        end do
        call ut%test(ti)%check(name="Bezier extraction recovers tensor jets and homogeneous geometry", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_bezier_extraction_reconstructs

    subroutine check_bezier_elements_retain_literal(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: source, piece
        type(surface_t), allocatable :: pieces(:)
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
                    call source%define(knots_u=knot,knots_v=linear,points=controls,weights=weights,degree=degree, &
                        wrap_parameters=wrapping)
                else
                    call source%define(knots_u=linear,knots_v=knot,points=controls,weights=weights,degree=degree, &
                        wrap_parameters=wrapping)
                end if
                if (model==4) correct=correct .and. source%parameter_topology(dir)=="periodic"
                elements=source%elements()
                call source%bezier(pieces)
                correct=correct .and. source%err%ok .and. size(pieces)==size(elements,1)
                do ie=1,size(pieces)
                    call source%bezier(ie,piece,ids=ids,bounds=bounds)
                    correct=correct .and. piece%is_valid()
                    if (.not.piece%err%ok) cycle
                    correct=correct .and. all(piece%control_count()==degree+1) .and. all(piece%degree()==degree) &
                        .and. all(ids==elements(ie,:)) .and. .not.piece%parameter_wrapping(1) &
                        .and. .not.piece%parameter_wrapping(2)
                    xi=bounds(1,:)+[0.37_rk,0.63_rk]*(bounds(2,:)-bounds(1,:))
                    correct=correct .and. maxval(abs(piece%evaluate(xi)-source%evaluate(xi)))<1.0e-12_rk
                    call source%derivative_order(xi,[1,1],values)
                    call piece%derivative_order(xi,[1,1],piece_values)
                    correct=correct .and. maxval(abs(matmul(values,controls) &
                        -matmul(piece_values,piece%control_points())))<1.0e-10_rk
                end do
                if (model<=2 .and. size(pieces)==2) then
                    xi=[0.25_rk,0.25_rk]
                    xi(dir)=0.5_rk
                    values=pieces(1)%evaluate(xi)
                    piece_values=pieces(2)%evaluate(xi)
                    correct=correct .and. abs(values(1)-merge(2.0_rk,1.0_rk,p==0))<1.0e-12_rk &
                        .and. abs(piece_values(1)-merge(7.0_rk,10.0_rk,p==0))<1.0e-12_rk
                end if
            end do
        end do
        call ut%test(ti)%check(name="Bezier elements retain broken and periodic traces on both axes", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_bezier_elements_retain_literal

    subroutine check_bezier_clears_failed_outputs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: source, missing, piece
        type(surface_t), allocatable :: pieces(:)
        type(diagnostic) :: err
        real(rk), parameter :: controls(4,2)=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2])
        real(rk), allocatable :: cached(:,:), parameters1(:), parameters2(:), C(:,:), bounds(:,:)
        integer, allocatable :: ids(:), elements(:,:), display(:,:)
        integer :: ie
        logical :: correct

        call source%define(counts=[2,2],points=controls,weights=[1.0_rk,2.0_rk,3.0_rk,4.0_rk])
        call source%sample(counts=[3, 2])
        cached=source%samples()
        parameters1=source%parameters(1)
        parameters2=source%parameters(2)
        elements=source%elements()
        display=source%sample_cells()
        correct=.true.
        do ie=-1,2
            if (ie==1) cycle
            call source%bezier(ie,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
            correct=correct .and. .not.err%ok .and. .not.piece%err%ok .and. source%err%ok &
                .and. all(shape(C)==[0,0]) .and. size(ids)==0 .and. all(shape(bounds)==[0,0])
        end do
        call missing%bezier(1,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
        correct=correct .and. .not.err%ok .and. missing%err%ok .and. size(C)==0 .and. size(ids)==0
        call missing%bezier(pieces,diagnostic=err)
        correct=correct .and. .not.err%ok .and. size(pieces)==0 .and. missing%err%ok
        call source%err%set(code=100,severity=1,category="bezier_test",message="Retain the source diagnostic.", &
            location="bezier",suggestion="Use a private diagnostic to query preserved geometry.")
        call source%bezier(1,piece,C=C,ids=ids,bounds=bounds)
        correct=correct .and. .not.piece%err%ok .and. .not.source%err%ok .and. size(C)==0 .and. size(ids)==0
        call source%bezier(pieces)
        correct=correct .and. size(pieces)==0 .and. .not.source%err%ok
        call source%bezier(1,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
        correct=correct .and. err%ok .and. piece%is_valid() .and. .not.source%err%ok
        call source%bezier(pieces,diagnostic=err)
        correct=correct .and. err%ok .and. size(pieces)==1 .and. .not.source%err%ok
        call source%err%reset()
        correct=correct .and. all(source%control_points()==controls) .and. all(source%samples()==cached) &
            .and. all(source%stored_weights()==[1.0_rk,2.0_rk,3.0_rk,4.0_rk]) &
            .and. all(source%parameters(1)==parameters1) .and. all(source%parameters(2)==parameters2) &
            .and. all(source%elements()==elements) .and. all(source%sample_cells()==display)
        call source%bezier(1,diagnostic=err)
        call ut%test(ti)%check(name="Failed Bezier extraction clears outputs and preserves source", &
            res=correct.and.err%ok,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_bezier_clears_failed_outputs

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

    subroutine check_degree_reduction_recovers(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: source, target, coarse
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
                call source%define(counts=[3,3],points=controls)
                call target%define(counts=nt,points=expected)
                if (model>1) then
                    call source%set_weights(weights)
                    call target%set_weights(target_weights)
                end if
                coarse=source
                call coarse%reduce_degree(dir,1,1.0e-10_rk,reduced,bound)
                correct=correct .and. coarse%err%ok .and. reduced==1 .and. all(coarse%degree()==nt-1) &
                    .and. all(coarse%control_count()==nt) .and. bound<=1.0e-10_rk
                if (.not.coarse%err%ok .or. reduced/=1) cycle
                correct=correct .and. all(coarse%knots(other)==source%knots(other))
                xi=[0.37_rk,0.63_rk]
                correct=correct .and. maxval(abs(coarse%evaluate(xi)-target%evaluate(xi)))<1.0e-10_rk
                order=[1,1]
                call coarse%derivative_order(xi,order,values)
                call target%derivative_order(xi,order,target_values)
                correct=correct .and. maxval(abs(matmul(values,coarse%control_points()) &
                    -matmul(target_values,expected)))<1.0e-9_rk
            end do
        end do
        call ut%test(ti)%check(name="Degree reduction recovers nonseparable targets on both axes", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_degree_reduction_recovers

    subroutine check_reduction_enforces_one_budget(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: source, coarse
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
            call source%define(counts=[3,3],points=controls,weights=weights)
            call source%sample(counts=[3, 4])
            cached=source%samples()
            parameters=source%parameters(dir)
            knots=source%knots(dir)
            elements=source%elements()
            display=source%sample_cells()
            coarse=source
            call coarse%reduce_degree(dir,1,delta/16,reduced,bound)
            correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
                .and. all(coarse%control_points()==controls) .and. all(coarse%stored_weights()==weights) &
                .and. all(coarse%samples()==cached) .and. all(coarse%elements()==elements) &
                .and. all(coarse%sample_cells()==display)
            call coarse%reduce_degree(dir,1,4*delta,reduced,bound)
            correct=correct .and. coarse%err%ok .and. reduced==1 .and. bound<=4*delta
            if (coarse%err%ok .and. reduced==1) then
                observed=0.0_rk
                do i=0,100
                    xi=1.0_rk
                    xi(dir)=real(i,rk)/100
                    observed=max(observed,maxval(abs(coarse%evaluate(xi)-source%evaluate(xi))))
                end do
                correct=correct .and. abs(observed-2*delta/3)<1.0e-12_rk .and. observed<=bound+1.0e-12_rk &
                    .and. size(coarse%samples())==0 .and. size(coarse%elements())>0 &
                    .and. all(coarse%parameters(dir)==parameters) &
                    .and. all(coarse%knots(other)==source%knots(other))
            end if
            correct=correct .and. all(source%samples()==cached) .and. all(source%knots(dir)==knots)
        end do
        call ut%test(ti)%check(name="Reduction enforces a single error budget across control lines", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_reduction_enforces_one_budget

    subroutine check_degree_reduction_validates(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: source,coarse,missing
        real(rk) :: bound,tol
        real(rk), allocatable :: cached(:,:),controls(:,:),parameters(:),knots(:)
        integer, allocatable :: elements(:,:)
        integer :: i,dir,t,reduced
        logical :: correct

        call source%define(counts=[3,2],points=reshape([(real(i,rk),i=1,6)],[6,1]))
        call source%sample(counts=[4, 3])
        cached=source%samples()
        controls=source%control_points()
        parameters=source%parameters(1)
        knots=source%knots(1)
        elements=source%elements()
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
            correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%samples()==cached) &
                .and. all(coarse%parameters(1)==parameters) .and. all(coarse%knots(1)==knots) &
                .and. all(coarse%elements()==elements)
        end do
        call coarse%reduce_degree(1,0,0.0_rk,reduced,bound)
        correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
            .and. all(coarse%samples()==cached) .and. all(coarse%elements()==elements)
        call missing%reduce_degree(1,1,1.0_rk,reduced,bound)
        correct=correct .and. .not.missing%err%ok .and. reduced==0 .and. bound==0.0_rk
        call ut%test(ti)%check(name="Degree reduction checks direction, degree and tolerance", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_degree_reduction_validates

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

    subroutine check_geometry_derivatives(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        integer, parameter :: orders(2,6)=reshape([0,0,1,0,1,1,2,1,1,2,3,0],[2,6])
        integer, parameter :: rational_orders(2,4)=reshape([0,0,1,0,1,1,2,3],[2,4])
        real(rk) :: controls(9,3),corner(4,1),weights(4),buffer(8,4),xi(2),expected(4,3)
        real(rk) :: gauge,value_,factorial_,hu,hv
        real(rk), allocatable :: actual(:,:),scalar(:),evaluated(:,:)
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
        call surface%define(counts=[3,3],points=controls)
        correct=.true.
        do oi=1,size(orders,2)
            a=orders(1,oi)
            b=orders(2,oi)
            do s=1,4
                xi=buffer(2*s-1,1:3:2)
                expected(s,:)=[surface_geometry_test_power(xi(1),2,a)*surface_geometry_test_power(xi(2),1,b), &
                    surface_geometry_test_power(xi(1),1,a)*surface_geometry_test_power(xi(2),2,b), &
                    surface_geometry_test_power(xi(1),1,a)*surface_geometry_test_power(xi(2),1,b)]
                scalar=surface%evaluate(xi,order=orders(:,oi))
                correct=correct .and. size(scalar)==3
                if (size(scalar)==3) correct=correct .and. maxval(abs(scalar-expected(s,:)))<1.0e-11_rk
            end do
            actual=surface%evaluate(buffer(1::2,1:3:2),order=orders(:,oi))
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
            call surface%define(counts=[2,2],points=corner,weights=gauge*weights)
            evaluated=surface%evaluate(buffer(1::2,1:3:2))
            actual=surface%evaluate(buffer(1::2,1:3:2),order=[0,0])
            correct=correct .and. all(shape(actual)==shape(evaluated))
            if (all(shape(actual)==shape(evaluated))) correct=correct .and. all(actual==evaluated)
            do oi=1,size(rational_orders,2)
                a=rational_orders(1,oi)
                b=rational_orders(2,oi)
                n=a+b
                factorial_=1.0_rk
                do k=1,n
                    factorial_=factorial_*k
                end do
                actual=surface%evaluate(buffer(1::2,1:3:2),order=rational_orders(:,oi))
                correct=correct .and. all(shape(actual)==[4,1])
                do s=1,4
                    xi=buffer(2*s-1,1:3:2)
                    value_=(-1.0_rk)**n*factorial_*2.0_rk**b/(1+xi(1)+2*xi(2))**(n+1)
                    scalar=surface%evaluate(xi,order=rational_orders(:,oi))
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
        call surface%define(counts=[2,2],points=corner,weights=weights)
        xi=[0.37_rk,0.63_rk]
        scalar=surface%evaluate(xi,order=[2,3])
        value_=-288.0_rk/((1+xi(1))**3*(1+2*xi(2))**4)
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. abs(scalar(1)-value_)<1.0e-10_rk
        hu=1.0e-200_rk
        hv=1.0e200_rk
        call surface%define(knots_u=[0.0_rk,0.0_rk,hu,hu],knots_v=[0.0_rk,0.0_rk,hv,hv], &
            degree=[1,1],points=reshape([0.0_rk,0.0_rk,0.0_rk,1.0_rk],[4,1]))
        scalar=surface%evaluate([0.37_rk*hu,0.63_rk*hv],order=[1,1])
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. abs(scalar(1)-1.0_rk)<1.0e-12_rk
        call ut%test(ti)%check(name="Geometry derivatives match polynomial and mixed rational jets", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_geometry_derivatives

    subroutine check_geometry_preserve_paired_trac(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface,unwrapped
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
        call surface%define(knots_u=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk], &
            knots_v=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk], &
            degree=[1,2],points=controls,wrap_parameters=[.false.,.true.])
        call surface%sample(counts=[3, 4])
        cached=surface%samples()
        u=surface%parameters(1)
        v=surface%parameters(2)
        elements=surface%elements()
        display=surface%sample_cells()
        points(:,1)=[0.37_rk,0.37_rk,0.37_rk,0.37_rk,1.2_rk]
        points(:,2)=[0.25_rk,0.5_rk,0.75_rk,1.0_rk,0.25_rk]
        actual=surface%evaluate(points,order=[1,1])
        correct=all(shape(actual)==[5,2])
        if (all(shape(actual)==[5,2])) correct=correct .and. &
            maxval(abs(actual(:,1)-[2.0_rk,2.0_rk,6.0_rk,0.0_rk,0.0_rk]))<1.0e-12_rk &
            .and. maxval(abs(actual(:,2)))<1.0e-12_rk
        points(1,2)=nearest(0.5_rk,-1.0_rk)
        actual=surface%evaluate(points(1:2,:),order=[1,2])
        correct=correct .and. all(shape(actual)==[2,2])
        if (all(shape(actual)==[2,2])) correct=correct .and. &
            maxval(abs(actual(:,1)-[8.0_rk,16.0_rk]))<1.0e-12_rk .and. maxval(abs(actual(:,2)))<1.0e-12_rk
        call unwrapped%define(knots_u=surface%knots(1),knots_v=surface%knots(2),degree=[1,2],points=controls)
        scalar=unwrapped%evaluate([0.37_rk,1.0_rk],order=[1,1])
        correct=correct .and. size(scalar)==2
        if (size(scalar)==2) correct=correct .and. maxval(abs(scalar-[10.0_rk,0.0_rk]))<1.0e-12_rk
        correct=correct .and. surface%err%ok .and. all(surface%control_points()==controls) &
            .and. all(surface%samples()==cached) .and. all(surface%parameters(1)==u) .and. all(surface%parameters(2)==v) &
            .and. all(surface%elements()==elements) .and. all(surface%sample_cells()==display)
        call ut%test(ti)%check(name="Geometry derivatives preserve paired traces, wrapping and caches", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_geometry_preserve_paired_trac

    subroutine check_geometry_validate_order_shape(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface,missing,extreme
        real(rk), allocatable :: scalar(:),actual(:,:),empty(:,:),cached(:,:)
        integer, allocatable :: badorder(:)
        real(rk) :: nan
        integer :: i,node_
        logical :: correct

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call surface%define(counts=[2,2],points=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk, &
            0.0_rk,0.0_rk,1.0_rk,1.0_rk],[4,2]))
        call surface%sample(counts=[3, 3])
        cached=surface%samples()
        correct=.true.
        do i=0,3
            badorder=[(0,node_=1,i)]
            if (i==2) badorder=[-1,0]
            scalar=surface%evaluate([0.3_rk,0.7_rk],order=badorder)
            actual=surface%evaluate(reshape([0.3_rk,0.7_rk],[1,2]),order=badorder)
            correct=correct .and. size(scalar)==0 .and. all(shape(actual)==0)
        end do
        scalar=surface%evaluate([0.3_rk],order=[1,0])
        correct=correct .and. size(scalar)==0
        actual=surface%evaluate(reshape([0.3_rk],[1,1]),order=[1,0])
        correct=correct .and. all(shape(actual)==0)
        scalar=surface%evaluate([0.3_rk,nan],order=[1,0])
        correct=correct .and. size(scalar)==0
        scalar=surface%evaluate([0.3_rk,0.7_rk,nan],order=[1,0])
        correct=correct .and. size(scalar)==2
        if (size(scalar)==2) correct=correct .and. maxval(abs(scalar-[1.0_rk,0.0_rk]))<1.0e-12_rk
        scalar=missing%evaluate([0.3_rk,0.7_rk],order=[1,0])
        correct=correct .and. size(scalar)==0 .and. missing%err%ok
        allocate(empty(0,2), source=0.0_rk)
        actual=surface%evaluate(empty,order=[1,0])
        correct=correct .and. all(shape(actual)==[0,2])
        actual=surface%evaluate(empty,order=[1])
        correct=correct .and. all(shape(actual)==0) .and. surface%err%ok
        call surface%err%set(code=100,severity=1,category="derivative_test",message="Preserve this diagnostic.", &
            location="evaluate",suggestion="Reset before querying.")
        scalar=surface%evaluate([0.3_rk,0.7_rk],order=[1,0])
        correct=correct .and. size(scalar)==0 .and. .not.surface%err%ok
        call surface%err%reset()
        correct=correct .and. all(surface%samples()==cached)
        call extreme%define(counts=[2,2],points=reshape([-1.0e308_rk,1.0e308_rk,-1.0e308_rk,1.0e308_rk],[4,1]))
        scalar=extreme%evaluate([0.5_rk,0.5_rk],order=[1,0])
        correct=correct .and. size(scalar)==0
        actual=extreme%evaluate(reshape([0.5_rk,-0.1_rk,0.5_rk,0.5_rk],[2,2]),order=[1,0])
        correct=correct .and. all(shape(actual)==0)
        scalar=extreme%evaluate([0.5_rk,0.5_rk],order=[2,0])
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. scalar(1)==0.0_rk
        scalar=extreme%evaluate([-0.1_rk,0.5_rk],order=[1,0])
        correct=correct .and. size(scalar)==1 .and. extreme%err%ok
        if (size(scalar)==1) correct=correct .and. scalar(1)==0.0_rk
        call ut%test(ti)%check(name="Derivative validation rejects invalid orders and numeric errors", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_geometry_validate_order_shape

    subroutine check_polynomial_surface_grid_paired(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface, unset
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
        call cad_grid%ndgrid(u,v,parameters)
        do model=1,2
            call surface%define(knots_u=knots,knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=[2,1],points=controls, &
                wrap_parameters=[.true.,.false.])
            if (model==2) call surface%set_weights(weights)
            correct=surface%err%ok .and. (surface%is_rational().eqv.(model==2))
            do trace=-1,1
                expected=surface%evaluate(parameters,side=[trace,0])
                actual=surface%evaluate(u=u,v=v,side=[trace,0])
                if (any(shape(actual)/=[size(u)*size(v),3]) .or. any(shape(actual)/=shape(expected))) then
                    correct=.false.
                else
                    correct=correct .and. all(abs(actual-expected)<=epsilon(1.0_rk)*max(1.0_rk,abs(expected)))
                end if
            end do
            if (model==1) then
                call ut%test(ti)%check(name="Polynomial grids agree with paired evaluation and knot traces", &
                    res=correct,expected=.true.,group="core_surface")
            else
                call ut%test(ti)%check(name="rational surface grid matches paired evaluation and knot traces", &
                    res=correct,expected=.true.,group="core_surface")
            end if
            ti = ti + 1
        end do
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        actual=surface%evaluate(u(:0),v)
        correct=all(shape(actual)==[0,3])
        actual=surface%evaluate(u,v(:0))
        correct=correct .and. all(shape(actual)==[0,3])
        actual=surface%evaluate(u,[nan])
        correct=correct .and. all(shape(actual)==0)
        actual=surface%evaluate(u,v,side=[2,0])
        correct=correct .and. all(shape(actual)==0)
        actual=unset%evaluate(u,v)
        correct=correct .and. all(shape(actual)==0)
        call ut%test(ti)%check(name="Grid sampling preserves empty axes and rejects invalid input", &
            res=correct,expected=.true.,group="core_surface")
        ti = ti + 1
    end subroutine check_polynomial_surface_grid_paired

    subroutine run_surface_tests(ut, ti, export_directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: export_directory

        output_dir = export_directory

        call check_definition(ut, ti, "NURBS", reference_weights)
        call check_definition(ut, ti, "B-spline")
        call check_measure_and_projection(ut, ti, "NURBS", reference_weights)
        call check_measure_and_projection(ut, ti, "B-spline")
        call check_control_edits(ut, ti, "NURBS", reference_weights)
        call check_control_edits(ut, ti, "B-spline")
        call check_basis_partition(ut, ti, "NURBS", reference_weights)
        call check_basis_partition(ut, ti, "B-spline")
        call check_rigid_transforms(ut, ti, "NURBS", reference_weights)
        call check_rigid_transforms(ut, ti, "B-spline")
        call check_refinement_sequence(ut, ti, "NURBS", reference_weights)
        call check_refinement_sequence(ut, ti, "B-spline")
        call check_surface_primitives(ut, ti)
        call check_visualization_cells(ut, ti)
        call check_bspline_surface_least_squares(ut, ti)
        call check_unclamped_domain(ut, ti)
        call check_out_of_domain_surface_geometry(ut, ti)
        call check_repeated_knots(ut, ti)
        call check_uniform_weight_scaling_surface(ut, ti)
        call check_derivative_differences(ut, ti)
        call check_unclamped_refinement(ut, ti)
        call check_refinement_maps(ut, ti)
        call check_control_geometry_projection(ut, ti)
        call check_iges_control_net_dimensions(ut, ti)
        call check_zero_iteration_surface_outputs(ut, ti)
        call check_definition_validation(ut, ti)
        call check_rejected_refinement(ut, ti)
        call check_unset_queries(ut, ti)
        call check_derivative_orders(ut, ti)
        call check_element_invariants(ut, ti)
        call check_mixed_knot_families(ut, ti)
        call check_full_break_elevation_geometry(ut, ti)
        call check_tiny_elements(ut, ti)
        call check_periodic_parameters(ut, ti)
        call check_periodic_surface_iges(ut, ti)
        call check_copied_surface_export(ut, ti)
        call check_rejects_geometry_changing(ut, ti)
        call check_define_clears_old_surface(ut, ti)
        call check_wrapped_open_surface_iges(ut, ti)
        call check_clamped_ring_iges_properties(ut, ti)
        call check_surface_directional_topology(ut, ti)
        call check_surface_periodic_dof_map(ut, ti)
        call check_elevated_periodic_topology(ut, ti)
        call check_periodic_elevation_geometry(ut, ti)
        call check_nonremovable_periodic_surface(ut, ti)
        call check_mapping_policy(ut, ti)
        call check_put_nurbs_surface_cache(ut, ti)
        call check_nurbs_fit_maxit_rollback(ut, ti)
        call check_projected_boundary_descent(ut, ti)
        call check_projective_scale_invariance(ut, ti)
        call check_area_weight_scale_invariance(ut, ti)
        call check_refinement_tiny_weights(ut, ti)
        call check_surface_control_validation(ut, ti)
        call check_scaled_surface_nearest_point(ut, ti)
        call check_fit_inputs(ut, ti)
        call check_rational_polynomial_fit(ut, ti)
        call check_small_domain_surface_grid(ut, ti)
        call check_directional_qr_fallback(ut, ti)
        call check_ansatz_element_surface_batch(ut, ti)
        call check_ansatz_element_surface_strict(ut, ti)
        call check_affine_surface_covariance(ut, ti)
        call check_invalid_surface_affine_shape(ut, ti)
        call check_grid_queries_preserve_sampled(ut, ti)
        call check_element_numbering(ut, ti)
        call check_thin_planar_surface_batched(ut, ti)
        call check_ill_conditioned_batch_diagnos(ut, ti)
        call check_point_query_validates(ut, ti)
        call check_nonaffine_planar_hessian(ut, ti)
        call check_grid_queries_diagnose_missing(ut, ti)
        call check_thin_uses_stable_tangent_frame(ut, ti)
        call check_analysis_uses_caller_independ(ut, ti)
        call check_shared_surface_analysis_thread(ut, ti)
        call check_rejects_rounded_onto_neighbo(ut, ti)
        call check_bulk_design_updates_rational(ut, ti)
        call check_design_edits_retain_reusable(ut, ti)
        call check_rejected_surface_design_full(ut, ti)
        call check_sampling_commits_only_after(ut, ti)
        call check_paired_surface_samples(ut, ti)
        call check_shared_surface_hessian_kernel(ut, ti)
        call check_hessian_selection_global(ut, ti)
        call check_paired_batch_surface_strides(ut, ti)
        call check_surface_basis_weights(ut, ti)
        call check_thin_area_shares_iga_measure(ut, ti)
        call check_area_honors_private_diagnosti(ut, ti)
        call check_analysis_returns_consistent(ut, ti)
        call check_geometry_analysis_clears(ut, ti)
        call check_periodic_surface_removes_knot(ut, ti)
        call check_knot_removal_reports_only(ut, ti)
        call check_spline_clears_derived_caches(ut, ti)
        call check_slices_preserve_exact_polynomi(ut, ti)
        call check_slices_retain_periodic_own(ut, ti)
        call check_slice_failures_return_result(ut, ti)
        call check_restriction_splitting_preserve(ut, ti)
        call check_splitting_discontinuous(ut, ti)
        call check_parameter_maps_preserve_full(ut, ti)
        call check_parameter_maps_retain_periodic(ut, ti)
        call check_projection_escapes_singular(ut, ti)
        call check_projection_supports_rational(ut, ti)
        call check_nearest_queries_validate_prese(ut, ti)
        call check_physical_knot_removal_covers(ut, ti)
        call check_bezier_extraction_reconstructs(ut, ti)
        call check_bezier_elements_retain_literal(ut, ti)
        call check_bezier_clears_failed_outputs(ut, ti)
        call check_degree_reduction_recovers(ut, ti)
        call check_reduction_enforces_one_budget(ut, ti)
        call check_degree_reduction_validates(ut, ti)
        call check_geometry_derivatives(ut, ti)
        call check_geometry_preserve_paired_trac(ut, ti)
        call check_geometry_validate_order_shape(ut, ti)
        call check_polynomial_surface_grid_paired(ut, ti)
    end subroutine run_surface_tests

end module test_core_surface
