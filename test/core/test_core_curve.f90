module test_core_curve
    use test_core_fixtures, only: nfamily, family_name, knot_family, quarter_turn, affine_points

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value, ieee_positive_inf, ieee_next_after
    use forcad_core, only: diagnostic, rk, curve_t => curve, algebra, cad_grid => grid, splines, integration
    use forunittest, only: unit_tests

    implicit none(type, external)

    private
    integer, parameter, public :: curve_checks = 366 + 17 * nfamily
    public :: run_curve_tests

    character(:), allocatable, private :: output_dir

    real(rk), parameter :: abscissae(6) = [0,1,2,3,4,5]
    real(rk), parameter :: family_Xc(6,3) = reshape([abscissae,0.2_rk*abscissae**2,0.05_rk*abscissae],[6,3])
    real(rk), parameter :: family_Wc(6) = 1.0_rk + 0.03_rk*abscissae

    real(rk), parameter :: reference_points(3, 3) = reshape( &
        real([0, 1, 2, 0, 0, 0, 0, 0, 0], rk), [3, 3])
    real(rk), parameter :: reference_weights(3) = [1.0_rk, 0.9_rk, 0.8_rk]
    real(rk), parameter :: reference_knots(6) = real([0, 0, 0, 1, 1, 1], rk)
    real(rk), parameter :: reference_tol = 4096.0_rk * epsilon(1.0_rk)

    real(rk), parameter :: periodic_knot(9) = [-2.2_rk, -1.6_rk, 0.0_rk, 0.7_rk, 1.8_rk, 2.4_rk, 4.0_rk, 4.7_rk, 5.8_rk]
    real(rk), parameter :: periodic_Xc(6,2) = reshape([1, 0, -1, 0, 1, 0, 0, 1, 0, -1, 0, 1], [6,2])
    real(rk), parameter :: periodic_Wc(6) = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]

contains

    subroutine check_definition(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(curve_t) :: patch
        real(rk), parameter :: breaks(2) = [0.0_rk, 1.0_rk]
        real(rk), parameter :: grid(5) = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        real(rk), allocatable :: expected(:, :)

        call patch%define(reference_knots, reference_points, weights)
        call patch%sample(counts=5)
        expected = patch%samples()

        call ut%test(ti)%check(name=label//" degree", group="core_curve", &
            res=patch%degree(), expected=2)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control count", group="core_curve", &
            res=patch%control_count(), expected=3)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" sample count", group="core_curve", &
            res=patch%sample_count(), expected=5)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" knot vector", group="core_curve", &
            res=patch%knots(), expected=reference_knots, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" last knot", group="core_curve", &
            res=patch%knots(6), expected=1.0_rk, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" end multiplicities", group="core_curve", &
            res=patch%multiplicity(), expected=[3, 3])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" end continuity", group="core_curve", &
            res=patch%continuity(), expected=[-1, -1])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control net", group="core_curve", &
            res=patch%control_points(), expected=reference_points, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control point", group="core_curve", &
            res=patch%control_points(2), expected=reference_points(2, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control coordinate", group="core_curve", &
            res=patch%control_points(2, 1), expected=reference_points(2, 1), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" last sample", group="core_curve", &
            res=patch%samples(5), expected=reference_points(3, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" sample coordinate", group="core_curve", &
            res=patch%samples(5, 1), expected=reference_points(3, 1), tol=reference_tol)
        ti = ti + 1
        if (present(weights)) then
            call ut%test(ti)%check(name=label//" stored weights", group="core_curve", &
                res=patch%stored_weights(), expected=weights, tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" indexed weight", group="core_curve", &
                res=patch%weight(2), expected=weights(2), tol=reference_tol)
            ti = ti + 1
        end if

        call patch%define(degree=2, counts=3, points=reference_points, weights=weights)
        call patch%sample(counts=5)
        call ut%test(ti)%check(name=label//" uniform definition", group="core_curve", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%define(breaks, 2, [-1, -1], &
            reference_points, weights)
        call patch%sample(counts=5)
        call ut%test(ti)%check(name=label//" breakpoint definition", group="core_curve", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%define(reference_points, weights)
        call patch%sample(counts=5)
        call ut%test(ti)%check(name=label//" Bezier definition", group="core_curve", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%sample(parameters=grid)
        call ut%test(ti)%check(name=label//" explicit grid", group="core_curve", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1
        call patch%infer_control_count()
        call ut%test(ti)%check(name=label//" inferred control count", group="core_curve", &
            res=patch%control_count(), expected=3)
        ti = ti + 1
    end subroutine check_definition

    subroutine check_measure_and_projection(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(curve_t) :: patch
        real(rk), parameter :: query(3) = [0.0_rk, 0.0_rk, 0.5_rk]
        real(rk) :: measure, nearest(3), parameter_value
        integer :: id

        call patch%define(reference_knots, reference_points, weights)
        call patch%sample(counts=5)
        call patch%length(measure)
        call ut%test(ti)%check(name=label//" length", group="core_curve", &
            res=measure, expected=2.0_rk, tol=1.0e-5_rk)
        ti = ti + 1

        call patch%nearest_sample(query, nearest, parameter_value, id)
        call ut%test(ti)%check(name=label//" nearest sample", group="core_curve", &
            res=nearest, expected=reference_points(1, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" nearest sample parameters", group="core_curve", &
            res=parameter_value, expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" nearest sample index", group="core_curve", &
            res=id, expected=1)
        ti = ti + 1

        call patch%closest_point(query, 1.0e-10_rk, 10, parameter_value, nearest)
        call ut%test(ti)%check(name=label//" closest point", group="core_curve", &
            res=nearest, expected=reference_points(1, :), tol=1.0e-5_rk)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" closest point parameters", group="core_curve", &
            res=parameter_value, expected=0.0_rk, tol=1.0e-5_rk)
        ti = ti + 1
    end subroutine check_measure_and_projection

    subroutine check_control_edits(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(curve_t) :: patch
        real(rk), allocatable :: before(:, :)

        call patch%define(reference_knots, reference_points, weights)
        call patch%sample(counts=5)
        before = patch%samples()
        call patch%set_control_points(3.0_rk, 1, 1)
        if (present(weights)) call patch%set_weights(2.0_rk, 1)
        call patch%sample()
        call ut%test(ti)%check(name=label//" control edit moves sampled endpoint", group="core_curve", &
            res=patch%samples(1, 1), expected=3.0_rk, tol=reference_tol)
        ti = ti + 1
        if (present(weights)) then
            call ut%test(ti)%check(name=label//" weight edit", group="core_curve", &
                res=patch%weight(1), expected=2.0_rk, tol=reference_tol)
            ti = ti + 1
            call patch%set_weights(weights(1), 1)
        end if
        call patch%set_control_points(reference_points(1, 1), 1, 1)
        call patch%sample()
        call ut%test(ti)%check(name=label//" restored control net", group="core_curve", &
            res=patch%samples(), expected=before, tol=reference_tol)
        ti = ti + 1
    end subroutine check_control_edits

    subroutine check_basis_partition(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(curve_t) :: patch
        real(rk), parameter :: grid(5) = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        real(rk), allocatable :: basis(:, :), gradient(:, :), hessian(:, :)
        real(rk), allocatable :: values(:), local(:), first(:), second(:)

        call patch%define(reference_knots, reference_points, weights)

        call patch%basis(parameters=0.0_rk, Tgc=values)
        call ut%test(ti)%check(name=label//" basis at first corner", group="core_curve", &
            res=sum(values), expected=1.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%basis(parameters=0.0_rk, Tgc=local, elem=[1, 2, 3])
        call ut%test(ti)%check(name=label//" corner basis subset", group="core_curve", &
            res=local, expected=values(1:3), tol=reference_tol)
        ti = ti + 1

        call patch%basis(parameters=0.25_rk, Tgc=values)
        call patch%basis(parameters=0.25_rk, Tgc=local, elem=[1, 3])
        call ut%test(ti)%check(name=label//" interior basis subset", group="core_curve", &
            res=local, expected=values([1, 3]), tol=reference_tol)
        ti = ti + 1

        call patch%basis(counts=5, Tgc=basis)
        call ut%test(ti)%check(name=label//" uniform partition of unity", group="core_curve", &
            res=maxval(abs(sum(basis, dim=2) - 1.0_rk)), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(counts=5, dTgc=gradient)
        call ut%test(ti)%check(name=label//" uniform derivative sum", group="core_curve", &
            res=maxval(abs(sum(gradient, dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(counts=5, d2Tgc=hessian)
        call ut%test(ti)%check(name=label//" uniform second derivative sum", group="core_curve", &
            res=maxval(abs(sum(hessian, dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1

        call patch%basis(parameters=grid, Tgc=basis)
        call ut%test(ti)%check(name=label//" explicit partition of unity", group="core_curve", &
            res=maxval(abs(sum(basis, dim=2) - 1.0_rk)), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(parameters=grid, dTgc=gradient)
        call ut%test(ti)%check(name=label//" explicit derivative sum", group="core_curve", &
            res=maxval(abs(sum(gradient, dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(parameters=grid, d2Tgc=hessian)
        call ut%test(ti)%check(name=label//" explicit second derivative sum", group="core_curve", &
            res=maxval(abs(sum(hessian, dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1

        call patch%derivative(parameters=0.0_rk, dTgc=first)
        call ut%test(ti)%check(name=label//" corner derivatives", group="core_curve", &
            res=sum(first), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(parameters=0.0_rk, dTgc=first, elem=[1, 2, 3])
        call ut%test(ti)%check(name=label//" local derivative sum", group="core_curve", &
            res=sum(first), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(parameters=0.0_rk, d2Tgc=second)
        call ut%test(ti)%check(name=label//" corner Hessian", group="core_curve", &
            res=sum(second), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
    end subroutine check_basis_partition

    subroutine check_rigid_transforms(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(curve_t) :: patch
        character, parameter :: axes(3) = ["X", "Y", "Z"]
        real(rk), parameter :: shift(3) = [2.0_rk, -3.0_rk, 5.0_rk]
        real(rk) :: angles(3), controls(3, 3)
        real(rk), allocatable :: samples(:, :)
        integer :: axis

        ! Offset the fixture so every axis changes its coordinates.
        controls = reference_points + spread(shift, 1, 3)
        call patch%define(reference_knots, controls, weights)
        call patch%sample(counts=5)
        samples = patch%samples()
        do axis = 1, 3
            angles = 0.0_rk
            angles(axis) = acos(-1.0_rk) / 2.0_rk
            call patch%transform(angles=angles)
            call ut%test(ti)%check(name=label//" rotated controls about "//axes(axis), group="core_curve", &
                res=patch%control_points(), expected=quarter_turn(controls, axis), tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" rotated samples about "//axes(axis), group="core_curve", &
                res=patch%samples(), expected=quarter_turn(samples, axis), tol=reference_tol)
            ti = ti + 1
            call patch%transform(angles=-angles)
            call ut%test(ti)%check(name=label//" restored controls about "//axes(axis), group="core_curve", &
                res=patch%control_points(), expected=controls, tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" restored samples about "//axes(axis), group="core_curve", &
                res=patch%samples(), expected=samples, tol=reference_tol)
            ti = ti + 1
        end do

        call patch%transform(offset=-shift)
        call ut%test(ti)%check(name=label//" translated controls", group="core_curve", &
            res=patch%control_points(), expected=reference_points, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" translated samples", group="core_curve", &
            res=patch%samples(), expected=samples - spread(shift, 1, size(samples, 1)), tol=reference_tol)
        ti = ti + 1
        call patch%transform(offset=shift)
        call ut%test(ti)%check(name=label//" restored controls after translation", group="core_curve", &
            res=patch%control_points(), expected=controls, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" restored samples after translation", group="core_curve", &
            res=patch%samples(), expected=samples, tol=reference_tol)
        ti = ti + 1
    end subroutine check_rigid_transforms

    subroutine check_refinement_sequence(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(curve_t) :: patch
        real(rk), parameter :: inserted(2) = [0.25_rk, 0.75_rk]
        real(rk), allocatable :: expected(:, :)

        call patch%define(reference_knots, reference_points, weights)
        call patch%sample(counts=5)
        expected = patch%samples()

        call patch%insert_knots(inserted, [2, 1])
        call patch%sample()
        call ut%test(ti)%check(name=label//" control count after insertion", group="core_curve", &
            res=patch%control_count(), expected=6)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" geometry after insertion", group="core_curve", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1

        call patch%elevate_degree(2)
        call patch%sample()
        call ut%test(ti)%check(name=label//" degree after elevation", group="core_curve", &
            res=patch%degree(), expected=4)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" geometry after elevation", group="core_curve", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1

        call patch%remove_knots(inserted, [2, 1])
        call patch%sample()
        call ut%test(ti)%check(name=label//" geometry after removal", group="core_curve", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1
    end subroutine check_refinement_sequence

    subroutine check_curve_exports(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(curve_t) :: patch
        character(:), allocatable :: path
        type(diagnostic) :: status

        call patch%define(reference_knots, reference_points, weights)
        call patch%sample(parameters=[0.0_rk, 0.1_rk, 0.5_rk, 0.8_rk, 1.0_rk])
        path = output_dir//label//"-curve-"
        call patch%export_controls(path//"controls.vtk", encoding="ascii")
        call ut%test(ti)%check(name=label//" exported controls", group="core_curve", &
            res=has_record(path//"controls.vtk", "POINTS 3 double") .and. patch%err%ok, expected=.true.)
        ti = ti + 1
        call patch%export_samples(path//"samples.vtk", encoding="ascii")
        call ut%test(ti)%check(name=label//" exported samples", group="core_curve", &
            res=has_record(path//"samples.vtk", "POINTS 5 double") .and. patch%err%ok, expected=.true.)
        ti = ti + 1
        call patch%export_parameters(path//"parameters.vtk", encoding="ascii", err=status)
        call ut%test(ti)%check(name=label//" exported parameter mesh", group="core_curve", &
            res=has_record(path//"parameters.vtk", "POINTS 2 double") .and. status%ok, expected=.true.)
        ti = ti + 1
        call patch%export_mapped_parameters(path//"mapped.vtk", res=7, encoding="ascii")
        call ut%test(ti)%check(name=label//" mapped parameter mesh", group="core_curve", &
            res=has_record(path//"mapped.vtk", "POINTS 7 double") .and. patch%err%ok, expected=.true.)
        ti = ti + 1
        call patch%export_iges(path//"entity.iges")
        call ut%test(ti)%check(name=label//" quadratic IGES curve", group="core_curve", &
            res=has_record(path//"entity.iges", "126,2,2,") .and. patch%err%ok, expected=.true.)
        ti = ti + 1
    end subroutine check_curve_exports

    logical function has_record(path, token)
        character(*), intent(in) :: path, token
        character(512) :: record
        integer :: unit, status

        has_record = .false.
        open(newunit=unit, file=path, status="old", action="read", iostat=status)
        if (status /= 0) return
        do
            read(unit, "(a)", iostat=status) record
            if (status /= 0) exit
            has_record = index(record, token) > 0
            if (has_record) exit
        end do
        close(unit)
    end function has_record

    subroutine check_circular_arcs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: patch
        real(rk), parameter :: center(3) = 0.0_rk
        real(rk) :: nearest(3), parameter_value
        integer :: id

        call patch%circle(center, 1.0_rk)
        call patch%sample(counts=23)
        call patch%nearest_sample([1.0_rk, 0.0_rk, 0.0_rk], nearest, parameter_value, id)
        call ut%test(ti)%check(name="Circle seam parameter", group="core_curve", &
            res=parameter_value, expected=0.0_rk, tol=reference_tol)
        ti = ti + 1

        call patch%half_circle(center, 0.5_rk)
        call patch%sample(counts=23)
        call patch%nearest_sample([0.0_rk, 1.0_rk, 0.0_rk], nearest, parameter_value, id)
        call ut%test(ti)%check(name="Semicircle midpoint parameter", group="core_curve", &
            res=parameter_value, expected=0.5_rk, tol=reference_tol)
        ti = ti + 1
        call patch%c_shape(center, 1.0_rk)
        call ut%test(ti)%check(name="C-curve controls", group="core_curve", &
            res=patch%control_count(), expected=5)
        ti = ti + 1
        call ut%test(ti)%check(name="C-curve is rational", group="core_curve", &
            res=patch%is_rational(), expected=.true.)
        ti = ti + 1
    end subroutine check_circular_arcs

    subroutine check_visualization_cells(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: patch
        real(rk), parameter :: points(2, 1) = reshape(real([0, 1], rk), [2, 1])
        integer, parameter :: mapped(1, 2) = reshape([2, 1], [1, 2])
        integer :: invalid(1, 2)
        integer, allocatable :: cells(:, :)
        logical :: correct

        call patch%define(points=points)
        call patch%sample(counts=3)
        cells = patch%control_cells()
        correct = all(shape(cells) == [1, 2])
        if (correct) correct = all(cells(1, :) == [1, 2])
        cells = patch%sample_cells(2)
        correct = correct .and. all(shape(cells) == [1, 3])
        if (correct) correct = cells(1, 1) == 1 .and. cells(1, 3) == 3
        cells = patch%sample_cells()
        correct = correct .and. all(shape(cells) == [2, 2])
        if (correct) correct = all(cells(1, :) == [1, 2])
        call ut%test(ti)%check(name="curve structured cells follow grid order", &
            res=correct, expected=.true., group="core_curve")
        ti = ti + 1

        call patch%to_nurbs(points, mapped)
        invalid = mapped
        invalid(1, 1) = 3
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
        call patch%sample(counts=2)
        cells = patch%sample_cells()
        correct = correct .and. patch%err%ok .and. all(shape(cells) == [1, 2])
        if (correct) correct = all(cells(1, :) == [1, 2])
        call ut%test(ti)%check(name="curve mapped cells follow retained parameters only", &
            res=correct, expected=.true., group="core_curve")
        ti = ti + 1
    end subroutine check_visualization_cells

    subroutine check_fit_bspline_rms_error(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: nurbs_curve_pi = acos(-1.0_rk)
        integer :: i
        type(curve_t) :: bsp_fit
        integer :: n
        real(rk), allocatable :: Xt_fit(:), Xdata(:,:), Xg_eval(:,:)
        real(rk) :: err1, err2, err3, rms

        n = 42
        allocate(Xt_fit(n), Xdata(n, 3))
        do i = 1, n
            Xt_fit(i) = real(i-1, rk) / real(n-1, rk)
            Xdata(i,1) = Xt_fit(i)
            Xdata(i,2) = 0.3_rk * sin(4.0_rk * nurbs_curve_pi * Xt_fit(i))
            Xdata(i,3) = 0.3_rk * cos(4.0_rk * nurbs_curve_pi * Xt_fit(i))
        end do

        call bsp_fit%define( &
            degree=5, &
            breaks_u=[(real(i-1, rk)/10.0_rk, i=1,11)], &
            continuity_u=[-1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1])
        call bsp_fit%fit_bspline(Xt_fit, Xdata, n)
        call bsp_fit%sample(counts=n)
        Xg_eval = bsp_fit%samples()

        err1 = norm2(Xg_eval(:,1) - Xdata(:,1)) / norm2(Xdata(:,1))
        err2 = norm2(Xg_eval(:,2) - Xdata(:,2)) / norm2(Xdata(:,2))
        err3 = norm2(Xg_eval(:,3) - Xdata(:,3)) / norm2(Xdata(:,3))
        rms = sqrt((err1**2 + err2**2 + err3**2) / 3.0_rk)

        call ut%test(ti)%check(name="fit_bspline(): RMS error", group="core_curve", &
            res=rms, expected=0.0_rk, tol=1.0e-6_rk)
        ti = ti + 1
    end subroutine check_fit_bspline_rms_error

    subroutine check_fit_bspline_singular(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: singular_fit
        real(rk), parameter :: singular_knot(6) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        real(rk), parameter :: singular_Xc(3,3) = reshape([0.0_rk, 1.0_rk, 2.0_rk, &
            0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk], [3,3])
        real(rk) :: Xt_bad(3), Xdata_bad(3, 3)

        Xt_bad = 0.0_rk
        Xdata_bad = 0.0_rk
        call singular_fit%define(singular_knot, singular_Xc)
        call singular_fit%fit_bspline(Xt_bad, Xdata_bad, 3)

        call ut%test(ti)%check(name="fit_bspline(): singular banded solve diagnostic", group="core_curve", &
            res=singular_fit%err%ok, expected=.false.)
        ti = ti + 1
    end subroutine check_fit_bspline_singular

    subroutine check_unclamped_domain(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: nurbs_curve_tol = 1.0e-5_rk

        type(curve_t) :: nonopen, explicit_degree, wrong_degree
        real(rk), allocatable :: Xc_nonopen(:,:), Xt_nonopen(:), Tgc_nonopen(:), dTgc_nonopen(:)
        real(rk) :: knot_nonopen(7)
        integer :: ii

        allocate(Xc_nonopen(4, 3), source=0.0_rk)
        do ii = 1, 4
            Xc_nonopen(ii,1) = real(ii - 1, rk)
        end do
        knot_nonopen = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        call nonopen%define(knot_nonopen, Xc_nonopen)
        call nonopen%sample(counts=5)
        Xt_nonopen = nonopen%parameters()
        call ut%test(ti)%check(name="define(): non-open degree", group="core_curve", &
            res=nonopen%degree(), expected=2)
        ti = ti + 1

        call ut%test(ti)%check(name="define(): non-open nc", group="core_curve", &
            res=nonopen%control_count(), expected=4)
        ti = ti + 1

        call ut%test(ti)%check(name="sample(): non-open active bounds", group="core_curve", &
            res=[Xt_nonopen(1), Xt_nonopen(size(Xt_nonopen))], expected=[2.0_rk, 4.0_rk], tol=nurbs_curve_tol)
        ti = ti + 1

        call nonopen%basis(2.5_rk, Tgc_nonopen)
        call ut%test(ti)%check(name="basis(): non-open partition", group="core_curve", &
            res=sum(Tgc_nonopen), expected=1.0_rk, tol=nurbs_curve_tol)
        ti = ti + 1

        call nonopen%basis(1.5_rk, Tgc_nonopen)
        call ut%test(ti)%check(name="basis(): non-open inactive span", group="core_curve", &
            res=sum(Tgc_nonopen), expected=0.0_rk, tol=nurbs_curve_tol)
        ti = ti + 1

        call nonopen%derivative(2.5_rk, dTgc_nonopen, Tgc_nonopen, elem=[0, 5])
        call ut%test(ti)%check(name="derivative(): non-open invalid local element entries are zero", group="core_curve", &
            res=max(maxval(abs(Tgc_nonopen)), maxval(abs(dTgc_nonopen))), expected=0.0_rk, tol=nurbs_curve_tol)
        ti = ti + 1

        call explicit_degree%define(knot_nonopen, Xc_nonopen, degree=2)
        call explicit_degree%basis(2.5_rk, Tgc_nonopen)
        call ut%test(ti)%check(name="define(): explicit non-open curve degree", group="core_curve", &
            res=merge(1, 0, explicit_degree%err%ok .and. explicit_degree%degree() == 2 .and. explicit_degree%control_count() &
                == 4 .and. abs(sum(Tgc_nonopen) - 1.0_rk) <= nurbs_curve_tol), expected=1)
        ti = ti + 1

        call wrong_degree%define(knot_nonopen, Xc_nonopen, degree=1)
        call ut%test(ti)%check(name="define(): rejects mismatched explicit curve degree", group="core_curve", &
            res=wrong_degree%err%ok, expected=.false.)
        ti = ti + 1
    end subroutine check_unclamped_domain

    subroutine check_define_non_open_curve_knot_vecto(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: nurbs_curve_tol = 1.0e-5_rk
        type(curve_t) :: repeated
        real(rk), allocatable :: Xc_repeated(:,:), Tgc_repeated(:), Xt_repeated(:)
        real(rk) :: knot_repeated(9)
        integer :: ii

        allocate(Xc_repeated(6, 3), source=0.0_rk)
        do ii = 1, 6
            Xc_repeated(ii,1) = real(ii - 1, rk)
            Xc_repeated(ii,2) = 0.25_rk*real((ii - 1)**2, rk)
        end do
        knot_repeated = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 3.0_rk, 3.0_rk, 4.0_rk, 6.0_rk, 9.0_rk]

        call repeated%define(knot_repeated, Xc_repeated, degree=2)
        call repeated%sample(counts=5)
        Xt_repeated = repeated%parameters()
        call repeated%basis(3.25_rk, Tgc_repeated)

        call ut%test(ti)%check(&
            name     = "define(): repeated nonuniform non-open curve knot vector",&
            res      = merge(1, 0, repeated%err%ok .and. repeated%degree() == 2 .and. repeated%control_count() == 6 .and. &
                abs(Xt_repeated(1) - 2.0_rk) <= nurbs_curve_tol .and. abs(Xt_repeated(size(Xt_repeated)) - &
                4.0_rk) <= nurbs_curve_tol .and. &
                abs(sum(Tgc_repeated) - 1.0_rk) <= nurbs_curve_tol),&
            expected = 1,&
            msg      = "Curve should support repeated, nonuniform, non-open knot vectors",&
            group    = "core_curve")
        ti = ti + 1
    end subroutine check_define_non_open_curve_knot_vecto

    subroutine check_evaluate_outside_active_domain(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: nurbs_curve_tol = 1.0e-5_rk
        type(curve_t) :: bounded_curve
        real(rk), allocatable :: Xg_out(:), Tgc_out(:)

        call bounded_curve%circle([0.0_rk, 0.0_rk, 0.0_rk], 1.0_rk)
        Xg_out = bounded_curve%evaluate(-0.25_rk)
        call bounded_curve%basis(-0.25_rk, Tgc_out)

        call ut%test(ti)%check(name="evaluate(): rational outside active domain", group="core_curve", &
            res=all(abs(Xg_out) <= nurbs_curve_tol), expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="basis(): rational outside active domain", group="core_curve", &
            res=all(abs(Tgc_out) <= nurbs_curve_tol), expected=.true.)
        ti = ti + 1
    end subroutine check_evaluate_outside_active_domain

    subroutine check_rational_curve_weight_scale(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve_ref, curve_scaled
        real(rk) :: knot_scale(6), u
        real(rk), allocatable :: Xc_scale(:,:), W_scale(:)
        real(rk), allocatable :: Xg_ref(:), Xg_scaled(:), T_ref(:), T_scaled(:), dT_ref(:), dT_scaled(:)

        allocate(Xc_scale(3, 3), W_scale(3))
        Xc_scale(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_scale(2,:) = [1.0_rk, 2.0_rk, 0.0_rk]
        Xc_scale(3,:) = [3.0_rk, 1.0_rk, 0.0_rk]
        W_scale = [1.0_rk, 0.7_rk, 1.3_rk]
        knot_scale = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        u = 0.37_rk

        call curve_ref%define(knot_scale, Xc_scale, W_scale)
        call curve_scaled%define(knot_scale, Xc_scale, 1.0e-20_rk*W_scale)
        Xg_ref = curve_ref%evaluate(u)
        Xg_scaled = curve_scaled%evaluate(u)
        call curve_ref%derivative(u, dT_ref, T_ref)
        call curve_scaled%derivative(u, dT_scaled, T_scaled)

        call ut%test(ti)%check(name="rational curve weight-scale setup", group="core_curve", &
            res=curve_ref%err%ok .and. curve_scaled%err%ok, expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="rational curve weight-scale Xg", group="core_curve", &
            res=maxval(abs(Xg_ref - Xg_scaled)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="rational curve weight-scale Tgc", group="core_curve", &
            res=maxval(abs(T_ref - T_scaled)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="rational curve weight-scale dTgc", group="core_curve", &
            res=maxval(abs(dT_ref - dT_scaled)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1
    end subroutine check_rational_curve_weight_scale

    subroutine check_derivative_differences(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: patch
        real(rk), parameter :: points(3, 3) = reshape(real([0, 0, 5, 0, 5, 5, 0, 0, 0], rk), [3, 3])
        real(rk), parameter :: weights(3) = [1.0_rk, 1.1_rk, 1.0_rk]
        real(rk), parameter :: h = 1.0e-6_rk, u = 0.5_rk
        real(rk), allocatable :: Tm(:), Tp(:), dT(:), dTm(:), dTp(:), d2T(:), work(:)
        character(*), parameter :: group = "core_curve"
        character(8) :: label
        integer :: variant

        do variant = 1, 2
            if (variant == 1) then
                call patch%define(reference_knots, points, weights)
                label = "NURBS"
            else
                call patch%clear()
                call patch%define(reference_knots, points)
                label = "B-spline"
            end if
            call patch%derivative2(parameters=u, d2Tgc=d2T, dTgc=dT)
            call patch%derivative2(parameters=u-h, d2Tgc=work, dTgc=dTm, Tgc=Tm)
            call patch%derivative2(parameters=u+h, d2Tgc=work, dTgc=dTp, Tgc=Tp)
            call ut%test(ti)%check(name=trim(label)//" curve first-derivative finite difference", group=group, &
                res=norm2((Tp - Tm)/(2.0_rk*h) - dT), expected=0.0_rk, tol=1.0e-7_rk)
            ti = ti + 1
            call ut%test(ti)%check(name=trim(label)//" curve second-derivative finite difference", group=group, &
                res=norm2((dTp - dTm)/(2.0_rk*h) - d2T), expected=0.0_rk, tol=1.0e-7_rk)
            ti = ti + 1
        end do
    end subroutine check_derivative_differences

    subroutine check_unclamped_refinement(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve_ref
        real(rk), allocatable :: Xc_ref(:,:), Xg_ref(:,:), Xt_after(:), Bs(:,:), Xc_elevated(:,:)
        real(rk) :: knot_ref(7), Xt_ref(5)
        integer :: ii

        allocate(Xc_ref(4, 3), source=0.0_rk)
        do ii = 1, 4
            Xc_ref(ii, 1) = real(ii - 1, rk)
            Xc_ref(ii, 2) = sin(real(ii - 1, rk))
        end do
        knot_ref = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        Xt_ref = [2.0_rk, 2.25_rk, 2.75_rk, 3.5_rk, 4.0_rk]
        call curve_ref%define(knot_ref, Xc_ref)
        call curve_ref%sample(parameters=Xt_ref)
        Xg_ref = curve_ref%samples()
        call curve_ref%insert_knots([2.5_rk], [1])
        call curve_ref%sample(parameters=Xt_ref)
        call ut%test(ti)%check(name="insert_knots(): non-open curve geometry", group="core_curve", &
            res=maxval(abs(curve_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call curve_ref%remove_knots([2.5_rk], [1])
        call curve_ref%sample(parameters=Xt_ref)
        call ut%test(ti)%check(name="remove_knots(): non-open curve geometry", group="core_curve", &
            res=maxval(abs(curve_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call curve_ref%elevate_degree(1)
        call curve_ref%sample(counts=5)
        Xt_after = curve_ref%parameters()
        call ut%test(ti)%check(name="elevate_degree(): non-open curve active bounds", group="core_curve", &
            res=[Xt_after(1), Xt_after(size(Xt_after))], expected=[2.0_rk, 4.0_rk], tol=1.0e-10_rk)
        ti = ti + 1

        call curve_ref%sample(parameters=Xt_ref)
        call ut%test(ti)%check(name="elevate_degree(): non-open curve geometry", group="core_curve", &
            res=maxval(abs(curve_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="elevate_degree(): non-open curve degree", group="core_curve", &
            res=curve_ref%degree(), expected=3)
        ti = ti + 1

        call curve_ref%clear()
        call curve_ref%define(knot_ref, Xc_ref)
        call curve_ref%elevate_degree(1, scalar_map=Bs)
        Xc_elevated = matmul(Bs, Xc_ref)
        call ut%test(ti)%check(name="elevate_degree(): non-open curve map", group="core_curve", &
            res=maxval(abs(curve_ref%control_points() - Xc_elevated)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1
    end subroutine check_unclamped_refinement

    subroutine check_refinement_after_insertion(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve_ref
        real(rk), parameter :: knot_ref(12) = [&
            0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.18_rk, 0.42_rk,&
            0.73_rk, 0.88_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        real(rk), parameter :: Xc_ref(8,3) = reshape([&
            0.0_rk, 0.8_rk, 1.9_rk, 3.0_rk, 4.1_rk, 5.0_rk, 5.8_rk, 6.6_rk,&
            0.0_rk, 1.2_rk, 0.7_rk,-0.8_rk,-1.4_rk,-0.2_rk, 1.1_rk, 0.4_rk,&
            0.0_rk, 0.4_rk, 1.5_rk, 2.2_rk, 1.3_rk, 0.1_rk, 0.8_rk, 2.0_rk], [8,3])
        real(rk), parameter :: Wc_ref(8) = [&
            1.0_rk, 0.82_rk, 1.25_rk, 0.94_rk, 1.18_rk, 0.88_rk, 1.12_rk, 1.0_rk]
        real(rk), parameter :: Xt_ref(9) = [&
            0.0_rk, 0.07_rk, 0.20_rk, 0.35_rk, 0.50_rk, 0.67_rk, 0.82_rk, 0.95_rk, 1.0_rk]
        real(rk), allocatable :: Xg_ref(:,:)

        call curve_ref%define(&
            knots_u   = knot_ref,&
            points     = Xc_ref,&
            weights     = Wc_ref,&
            degree = 3)
        call curve_ref%sample(parameters = Xt_ref)
        Xg_ref = curve_ref%samples()
        call curve_ref%insert_knots(&
            knots = [0.30_rk, 0.60_rk],&
            multiplicity   = [1, 1])
        call curve_ref%elevate_degree(degree_steps = 1)
        call ut%test(ti)%check(name="elevate_degree(): inserted rational state", group="core_curve", &
            res=curve_ref%err%ok, expected=.true.)
        ti = ti + 1

        call curve_ref%sample(parameters = Xt_ref)
        call ut%test(ti)%check(name="elevate_degree(): inserted rational geometry", group="core_curve", &
            res=maxval(abs(curve_ref%samples()-Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1
    end subroutine check_refinement_after_insertion

    subroutine check_refinement_maps(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: sh0, shr, shfd, shb
        real(rk), allocatable :: Xc_s(:,:), Wc_s(:), Xc0(:,:), Xp(:,:), Xm(:,:)
        real(rk), allocatable :: Xcp_vec(:), Xcm_vec(:), S1(:,:), S2(:,:), Bs(:,:), B(:,:), Bdirect(:,:), Bfd(:,:)
        real(rk), allocatable :: knot_s(:), u(:)
        integer, allocatable :: r(:)
        real(rk) :: rel_err
        integer :: ncoord, nc0, ndof_old, ndof_new, idx, ic, dc

        allocate(Xc_s(2,3), Wc_s(2), knot_s(4))
        Xc_s(1,:) = [-2.5_rk, 0.0_rk, 0.0_rk]
        Xc_s(2,:) = [ 2.5_rk, 0.0_rk, 0.0_rk]
        Wc_s = [1.0_rk, 0.5_rk]
        knot_s = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        call shr%define(knot_s, Xc_s, Wc_s)
        sh0 = shr
        Xc0 = sh0%control_points()
        ncoord = size(Xc0, 2)
        nc0 = size(Xc0, 1)
        ndof_old = nc0*ncoord
        call shr%elevate_degree(3, scalar_map=S1)
        call shb%define(sh0%knots(), Xc0, sh0%stored_weights())
        call shb%elevate_degree(3, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="elevate_degree(): curve B-only map", group="core_curve", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S1, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        u = cad_grid%linspace(0.0_rk, 1.0_rk, 7)
        u = u(2:6)
        allocate(r(size(u)), source=2)
        call shr%insert_knots(u, r, scalar_map=S2)
        call shb%insert_knots(u, r, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="insert_knots(): curve B-only map", group="core_curve", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S2, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        Bs = matmul(S2, S1)
        B = algebra%kron_eye(Bs, ncoord)
        ndof_new = size(shr%control_points(), 1)*ncoord
        allocate(Xp(nc0, ncoord), Xm(nc0, ncoord), Xcp_vec(ndof_new), Xcm_vec(ndof_new), Bfd(ndof_new, ndof_old))
        do idx = 1, ndof_old
            Xp = Xc0
            Xm = Xc0
            ic = (idx - 1)/ncoord + 1
            dc = mod(idx - 1, ncoord) + 1
            Xp(ic,dc) = Xp(ic,dc) + 1.0e-5_rk
            Xm(ic,dc) = Xm(ic,dc) - 1.0e-5_rk
            call shfd%define(sh0%knots(), Xp, sh0%stored_weights())
            call shfd%elevate_degree(3)
            call shfd%insert_knots(u, r)
            Xcp_vec = reshape(transpose(shfd%control_points()), [ndof_new])
            call shfd%define(sh0%knots(), Xm, sh0%stored_weights())
            call shfd%elevate_degree(3)
            call shfd%insert_knots(u, r)
            Xcm_vec = reshape(transpose(shfd%control_points()), [ndof_new])
            Bfd(:,idx) = (Xcp_vec - Xcm_vec) * 5.0e4_rk
        end do
        rel_err = norm2(Bfd - B)/norm2(Bfd)
        call ut%test(ti)%check(name="elevate+insert(): curve sensitivity map", group="core_curve", &
            res=rel_err, expected=0.0_rk, tol=1.0e-7_rk)
        ti = ti + 1
    end subroutine check_refinement_maps

    subroutine check_put_nurbs_curve_maps_control(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: nurbs_curve_tol = 1.0e-5_rk
        type(curve_t) :: line
        real(rk) :: Xline(2,3)

        Xline(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xline(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        call line%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xline)
        call line%to_nurbs(line%control_points(), reshape([1, 2], [1,2]))

        call ut%test(ti)%check(name="to_nurbs(): curve maps control line", group="core_curve", &
            res=maxval(abs(line%samples() - line%control_points())), expected=0.0_rk, tol=nurbs_curve_tol)
        ti = ti + 1
    end subroutine check_put_nurbs_curve_maps_control

    subroutine check_export_iges_curve_uses_nc_k(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: cgen
        real(rk) :: Xgen(4,3)
        character(len=*), parameter :: fgen = "forcad_curve_general.iges"
        logical :: found

        Xgen(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xgen(2,:) = [1.0_rk, 0.5_rk, 0.0_rk]
        Xgen(3,:) = [2.0_rk, 0.5_rk, 0.0_rk]
        Xgen(4,:) = [3.0_rk, 0.0_rk, 0.0_rk]
        call cgen%define(2, 4, Xgen)
        call cgen%export_iges(output_dir//fgen)
        found = has_record(output_dir//fgen, "126,3,2,0,0,1")

        call ut%test(ti)%check(name="export_iges(): curve uses nc-derived IGES K", group="core_curve", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_export_iges_curve_uses_nc_k

    subroutine check_closest_point_maxit_zero(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: cproj
        real(rk) :: Xproj(2,3), Xt_out, Xg_out(3)

        Xproj(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xproj(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        call cproj%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xproj)
        call cproj%closest_point([0.2_rk, 0.3_rk, 0.0_rk], 1.0e-12_rk, 0, Xt_out, Xg_out)

        call ut%test(ti)%check(name="closest_point(): maxit zero returns bounded curve parameter", group="core_curve", &
            res=(Xt_out >= 0.0_rk .and. Xt_out <= 1.0_rk .and. all(ieee_is_finite(Xg_out))), expected=.true.)
        ti = ti + 1
    end subroutine check_closest_point_maxit_zero

    subroutine check_weight_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: nurbs_curve_tol = 1.0e-5_rk
        type(curve_t) :: cbad, cmod, cstate, catomic
        real(rk) :: Xbad(2,3), Xnew(3,3), Wbad(2), Wbad3(3), Wgood(2), Wstate(2)
        real(rk), allocatable :: Xkeep(:,:)
        logical :: rejected
        integer :: preserved

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.5_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Wbad = [1.0_rk, 0.0_rk]
        Wbad3 = [1.0_rk, 0.0_rk, 1.0_rk]
        Wgood = 1.0_rk
        call cbad%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)
        call ut%test(ti)%check(name="define(): rejects nonpositive curve weights", group="core_curve", &
            res=cbad%err%ok, expected=.false.)
        ti = ti + 1

        call ut%test(ti)%check(name="is_rational(): invalid curve state", group="core_curve", &
            res=cbad%is_rational(), expected=.false.)
        ti = ti + 1

        call cmod%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call cmod%set_weights(0.5_rk, 1)
        call ut%test(ti)%check(name="set_weights(): updates rational cache", group="core_curve", &
            res=cmod%is_rational(), expected=.true.)
        ti = ti + 1

        call cmod%set_weights(1.0_rk, 1)
        call ut%test(ti)%check(name="set_weights(): restores uniform cache", group="core_curve", &
            res=cmod%is_rational(), expected=.false.)
        ti = ti + 1

        call cmod%set_weights(-1.0_rk, 1)
        call ut%test(ti)%check(name="set_weights(): rejects nonpositive curve weights", group="core_curve", &
            res=cmod%err%ok, expected=.false.)
        ti = ti + 1

        Wstate = [1.0_rk, 0.5_rk]
        call cstate%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call cstate%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad)
        call ut%test(ti)%check(name="define(): clears stale curve weights on unweighted reset", group="core_curve", &
            res=cstate%is_rational(), expected=.false.)
        ti = ti + 1

        call catomic%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call catomic%define([0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk], Xnew, Wbad3)
        rejected = .not. catomic%err%ok
        call catomic%err%reset()
        preserved = 0
        if (rejected .and. catomic%control_count() == 2 .and. catomic%degree() == 1) then
            Xkeep = catomic%control_points()
            if (size(Xkeep, 1) == size(Xbad, 1) .and. size(Xkeep, 2) == size(Xbad, 2)) then
                if (maxval(abs(Xkeep - Xbad)) <= nurbs_curve_tol .and. catomic%is_rational()) preserved = 1
            end if
        end if
        call ut%test(ti)%check(name="define(): preserves curve state after invalid weights", group="core_curve", &
            res=preserved, expected=1)
        ti = ti + 1
    end subroutine check_weight_validation

    subroutine check_rejected_refinement(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: cinsert, cremove, celev, cnoop
        real(rk) :: knot_bad(6), Xc_bad(3,3), Wc_bad(3)

        knot_bad = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        Xc_bad = 0.0_rk
        Xc_bad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(2,:) = [0.5_rk, 1.0_rk, 0.0_rk]
        Xc_bad(3,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Wc_bad = [1.0_rk, 0.8_rk, 1.2_rk]
        call cinsert%define(knot_bad, Xc_bad)
        call cinsert%insert_knots([0.5_rk], [4])
        call ut%test(ti)%check(name="curve bad insert", group="core_curve", &
            res=cinsert%err%ok, expected=.false.)
        ti = ti + 1

        call cremove%define(knot_bad, Xc_bad)
        call cremove%remove_knots([0.5_rk], [1])
        call ut%test(ti)%check(name="curve bad remove", group="core_curve", &
            res=cremove%err%ok, expected=.false.)
        ti = ti + 1

        call celev%define(knot_bad, Xc_bad)
        call celev%elevate_degree(-1)
        call ut%test(ti)%check(name="curve bad elevate", group="core_curve", &
            res=celev%err%ok, expected=.false.)
        ti = ti + 1

        call cnoop%define(knot_bad, Xc_bad, Wc_bad)
        call cnoop%insert_knots([0.5_rk], [0])
        call ut%test(ti)%check(name="curve rational noop insert", group="core_curve", &
            res=cnoop%err%ok, expected=.true.)
        ti = ti + 1
    end subroutine check_rejected_refinement

    subroutine check_unset_queries(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: nurbs_curve_tol = 1.0e-5_rk

        type(curve_t) :: cempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = cempty%multiplicity()
        call ut%test(ti)%check(name="multiplicity(): unset curve returns empty", group="core_curve", &
            res=size(ivals), expected=0)
        ti = ti + 1

        ivals = cempty%continuity()
        call ut%test(ti)%check(name="continuity(): unset curve returns empty", group="core_curve", &
            res=size(ivals), expected=0)
        ti = ti + 1

        rmat = cempty%control_points()
        call ut%test(ti)%check(name="control_points(): unset curve returns empty", group="core_curve", &
            res=size(rmat), expected=0)
        ti = ti + 1

        rvals = cempty%control_points(1)
        call ut%test(ti)%check(name="control_points(i): unset curve returns empty", group="core_curve", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="control_points(i,d): unset curve returns zero", group="core_curve", &
            res=cempty%control_points(1,1), expected=0.0_rk, tol=nurbs_curve_tol)
        ti = ti + 1

        rmat = cempty%samples()
        call ut%test(ti)%check(name="samples(): unset curve returns empty", group="core_curve", &
            res=size(rmat), expected=0)
        ti = ti + 1

        rvals = cempty%samples(1)
        call ut%test(ti)%check(name="samples(i): unset curve returns empty", group="core_curve", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="samples(i,d): unset curve returns zero", group="core_curve", &
            res=cempty%samples(1,1), expected=0.0_rk, tol=nurbs_curve_tol)
        ti = ti + 1

        rvals = cempty%stored_weights()
        call ut%test(ti)%check(name="stored_weights(): unset curve returns empty", group="core_curve", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="weight(i): unset curve returns zero", group="core_curve", &
            res=cempty%weight(1), expected=0.0_rk, tol=nurbs_curve_tol)
        ti = ti + 1

        rvals = cempty%parameters()
        call ut%test(ti)%check(name="parameters(): unset curve returns empty", group="core_curve", &
            res=size(rvals), expected=0)
        ti = ti + 1

        rvals = cempty%knots()
        call ut%test(ti)%check(name="knots(): unset curve returns empty", group="core_curve", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="knots(i): unset curve returns zero", group="core_curve", &
            res=cempty%knots(1), expected=0.0_rk, tol=nurbs_curve_tol)
        ti = ti + 1

        rvals = cempty%evaluate(0.0_rk)
        call ut%test(ti)%check(name="evaluate(): unset curve returns empty", group="core_curve", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="sample_count(): unset curve returns zero", group="core_curve", &
            res=cempty%sample_count(), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="control_count(): unset curve returns zero", group="core_curve", &
            res=cempty%control_count(), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="degree(): unset curve returns zero", group="core_curve", &
            res=cempty%degree(), expected=0)
        ti = ti + 1
    end subroutine check_unset_queries

    subroutine check_derivative_orders(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: rational_order, active_curve, empty_active
        real(rk) :: Xc_order(2,3), Wc_order(2), expected_order(2), magnitude
        real(rk) :: Xc_active(5,3), Wc_active(5)
        real(rk), allocatable :: Dgc_order(:), Dgc_order_elem(:), Dgc_order_vector(:,:)
        real(rk), allocatable :: Dgc_active(:,:), Dgc_dense(:,:), Dgc_reconstructed(:,:), Dgc_active_scalar(:), Dgc_empty(:)
        integer, allocatable :: first_active(:)
        integer :: first_scalar, point, local

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk, 2.0_rk]
        call rational_order%define(&
            knots_u = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk],&
            points   = Xc_order,&
            weights   = Wc_order)
        magnitude = 48.0_rk/(1.25_rk**5)
        expected_order = [magnitude,-magnitude]
        call rational_order%derivative_order(&
            parameters    = 0.25_rk,&
            order = 4,&
            Dgc   = Dgc_order)
        call ut%test(ti)%check(name="derivative_order(): rational fourth derivative", group="core_curve", &
            res=Dgc_order, expected=expected_order, tol=256.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call ut%test(ti)%check(name="derivative_order(): differentiated partition", group="core_curve", &
            res=sum(Dgc_order), expected=0.0_rk, tol=256.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call rational_order%derivative_order(&
            parameters    = 0.25_rk,&
            order = 4,&
            Dgc   = Dgc_order_elem,&
            elem  = [2,1,0])
        call ut%test(ti)%check(name="derivative_order(): local element selection", group="core_curve", &
            res=Dgc_order_elem, expected=[-magnitude,magnitude,0.0_rk], tol=256.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call rational_order%derivative_order(&
            order = 4,&
            Dgc   = Dgc_order_vector,&
            parameters    = [0.25_rk,0.5_rk])
        call ut%test(ti)%check(name="derivative_order(): vector parameters", group="core_curve", &
            res=Dgc_order_vector(1,:), expected=expected_order, tol=256.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call rational_order%derivative_order_active(&
            parameters           = 0.25_rk,&
            order        = 4,&
            first_active = first_scalar,&
            Dgc          = Dgc_active_scalar)
        call ut%test(ti)%check(name="derivative_order_active(): rational values", group="core_curve", &
            res=Dgc_active_scalar, expected=expected_order, tol=256.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        Xc_active = 0.0_rk
        Wc_active = [1.0_rk,1.2_rk,0.7_rk,1.5_rk,0.9_rk]
        call active_curve%define(&
            knots_u = [0.0_rk,0.0_rk,0.0_rk,0.2_rk,0.65_rk,1.0_rk,1.0_rk,1.0_rk],&
            points   = Xc_active,&
            weights   = Wc_active)
        call active_curve%derivative_order(&
            order = 2,&
            Dgc   = Dgc_dense,&
            parameters    = [0.1_rk,0.4_rk,0.9_rk])
        call active_curve%derivative_order_active(&
            parameters           = [0.1_rk,0.4_rk,0.9_rk],&
            order        = 2,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        allocate(Dgc_reconstructed(size(Dgc_dense,1),size(Dgc_dense,2)), source=0.0_rk)
        do point = 1, size(first_active)
            do local = 0, size(Dgc_active,1)-1
                Dgc_reconstructed(point,first_active(point)+local) = Dgc_active(local+1,point)
            end do
        end do
        call ut%test(ti)%check(name="derivative_order_active(): dense reconstruction", group="core_curve", &
            res=Dgc_reconstructed, expected=Dgc_dense, tol=128.0_rk*epsilon(1.0_rk)*max(1.0_rk,maxval(abs(Dgc_dense))))
        ti = ti + 1

        call ut%test(ti)%check(name="derivative_order_active(): compact shape", group="core_curve", &
            res=shape(Dgc_active), expected=[3,3])
        ti = ti + 1

        call ut%test(ti)%check(name="derivative_order_active(): lower memory", group="core_curve", &
            res=size(Dgc_active) < size(Dgc_dense), expected=.true.)
        ti = ti + 1

        call active_curve%derivative_order_active(&
            parameters           = 0.4_rk,&
            order        = 2,&
            first_active = first_scalar,&
            Dgc          = Dgc_active_scalar)
        call ut%test(ti)%check(name="derivative_order_active(): scalar vector agreement", group="core_curve", &
            res=Dgc_active_scalar, expected=Dgc_active(:,2), tol=128.0_rk*epsilon(1.0_rk)*max(1.0_rk,maxval(abs(Dgc_active(:,2)))))
        ti = ti + 1

        call empty_active%derivative_order_active(&
            parameters           = 0.5_rk,&
            order        = 0,&
            first_active = first_scalar,&
            Dgc          = Dgc_empty)
        call ut%test(ti)%check(name="derivative_order_active(): unset curve", group="core_curve", &
            res=size(Dgc_empty), expected=0)
        ti = ti + 1
    end subroutine check_derivative_orders

    subroutine check_element_invariants(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)

        type(curve_t) :: curve
        real(rk) :: hessian_knot(6), hessian_Xc(3,2), hessian_Wc(3), dL
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:)

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        hessian_Xc(1,:) = [0.0_rk, 0.0_rk]
        hessian_Xc(2,:) = [0.5_rk, 0.0_rk]
        hessian_Xc(3,:) = [1.0_rk, 1.0_rk]
        call curve%define(&
            knots_u   = hessian_knot,&
            points     = hessian_Xc,&
            degree = 2)
        call curve%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dL          = dL,&
            quadrature_order      = 1)
        call ut%test(ti)%check(name="ansatz Hessian diagnostic", group="core_curve", &
            res=curve%err%ok, expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian partition", group="core_curve", &
            res=sum(T), expected=1.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz gradient partition", group="core_curve", &
            res=maxval(abs(sum(dT_dX, dim=1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz second derivative partition", group="core_curve", &
            res=sum(d2T_dX2), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz x chain rule", group="core_curve", &
            res=sum(d2T_dX2*hessian_Xc(:,1)), expected=-0.5_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz y chain rule", group="core_curve", &
            res=sum(d2T_dX2*hessian_Xc(:,2)), expected=0.5_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz positive measure", group="core_curve", &
            res=dL > 0.0_rk, expected=.true.)
        ti = ti + 1

        hessian_Wc = [1.0_rk, 1.2_rk, 0.8_rk]
        call curve%clear()
        call curve%define(&
            knots_u   = hessian_knot,&
            points     = hessian_Xc,&
            weights     = hessian_Wc,&
            degree = 2)
        call curve%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dL          = dL,&
            quadrature_order      = 1)
        call ut%test(ti)%check(name="rational ansatz partition", group="core_curve", &
            res=sum(T), expected=1.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz gradient partition", group="core_curve", &
            res=maxval(abs(sum(dT_dX, dim=1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz Hessian partition", group="core_curve", &
            res=sum(d2T_dX2), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz Hessian finite", group="core_curve", &
            res=all(ieee_is_finite(d2T_dX2)), expected=.true.)
        ti = ti + 1

        call curve%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dL          = dL,&
            quadrature_order      = 0)
        call ut%test(ti)%check(name="ansatz invalid quadrature", group="core_curve", &
            res=.not. curve%err%ok .and. size(T) == 0 .and. size(dT_dX) == 0 .and. size(d2T_dX2) == 0 .and. abs(dL) <= &
                tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_element_invariants

    subroutine check_knot_families(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: FIT_TOL = 2.0e-6_rk
        real(rk), parameter :: INVARIANT_TOL = 4096.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: REFINEMENT_TOL = 2.0e-10_rk

        real(rk), parameter :: NURBS_FIT_TOL = 1.0e-4_rk
        type(curve_t) :: family_curve, refined_curve
        real(rk) :: family_knot(9), xi, dL, fit_error
        real(rk), allocatable :: active(:), Xt_family(:), Xg_family(:,:), Xg_reference(:,:)
        real(rk), allocatable :: T(:), dT(:), d2T(:), Tgrid(:,:), dT_dX(:,:), elevated_knot(:)
        integer, allocatable :: elem(:,:)
        integer :: family

        do family = 1, nfamily
            family_knot = knot_family(:,family)
            active = splines%active_knots(family_knot, 6, 2)
            xi = 0.5_rk*(active(1) + active(2))
            call family_curve%define(&
                knots_u   = family_knot,&
                points     = family_Xc,&
                degree = 2)
            call family_curve%sample(counts=9)
            Xt_family = family_curve%parameters()
            Xg_reference = family_curve%samples()
            call ut%test(ti)%check(name=trim(family_name(family))//": sample domain", group="core_curve", &
                res=[Xt_family(1), Xt_family(size(Xt_family))], &
                expected=[splines%knot_start(family_knot,6,2), splines%knot_end(family_knot,6,2)], tol=0.0_rk)
            ti = ti + 1

            call ut%test(ti)%check(name=trim(family_name(family))//": finite geometry", group="core_curve", &
                res=all(ieee_is_finite(Xg_reference)), expected=.true.)
            ti = ti + 1

            elem = family_curve%sample_cells()
            call ut%test(ti)%check(name=trim(family_name(family))//": sample connectivity", group="core_curve", &
                res=size(elem,1), expected=8)
            ti = ti + 1

            call family_curve%basis(counts=3, Tgc=Tgrid)
            elem = family_curve%sample_cells()
            call ut%test(ti)%check(name=trim(family_name(family))//": basis connectivity", group="core_curve", &
                res=size(elem,1), expected=8)
            ti = ti + 1

            call family_curve%basis(xi, T)
            call family_curve%derivative(xi, dT, T)
            call family_curve%derivative2(xi, d2T, dT, T)
            call ut%test(ti)%check(name=trim(family_name(family))//": basis partition", group="core_curve", &
                res=sum(T), expected=1.0_rk, tol=INVARIANT_TOL)
            ti = ti + 1

            call ut%test(ti)%check(name=trim(family_name(family))//": derivative partition", group="core_curve", &
                res=sum(dT), expected=0.0_rk, tol=INVARIANT_TOL)
            ti = ti + 1

            call ut%test(ti)%check(name=trim(family_name(family))//": second derivative partition", group="core_curve", &
                res=sum(d2T), expected=0.0_rk, tol=INVARIANT_TOL)
            ti = ti + 1

            elem = family_curve%elements()
            call ut%test(ti)%check(name=trim(family_name(family))//": element count", group="core_curve", &
                res=size(elem,1), expected=splines%active_span_count(family_knot,6,2))
            ti = ti + 1

            call ut%test(ti)%check(name=trim(family_name(family))//": element bounds", group="core_curve", &
                res=minval(elem) >= 1 .and. maxval(elem) <= 6, expected=.true.)
            ti = ti + 1

            call family_curve%ansatz(&
                ie       = 1,&
                ig       = 1,&
                Tgc      = T,&
                dTgc_dXg = dT_dX,&
                dL       = dL,&
                quadrature_order   = 3)
            call ut%test(ti)%check(name=trim(family_name(family))//": ansatz", group="core_curve", &
                res=dL > 0.0_rk, expected=.true.)
            ti = ti + 1

            call refined_curve%define(&
                knots_u   = family_knot,&
                points     = family_Xc,&
                degree = 2)
            call refined_curve%insert_knots([xi], [1])
            call refined_curve%sample(parameters=Xt_family)
            Xg_family = refined_curve%samples()
            call ut%test(ti)%check(name=trim(family_name(family))//": insertion geometry", group="core_curve", &
                res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
            ti = ti + 1

            call refined_curve%remove_knots([xi], [1])
            call refined_curve%sample(parameters=Xt_family)
            Xg_family = refined_curve%samples()
            call ut%test(ti)%check(name=trim(family_name(family))//": removal geometry", group="core_curve", &
                res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
            ti = ti + 1

            call refined_curve%define(&
                knots_u   = family_knot,&
                points     = family_Xc,&
                degree = 2)
            call refined_curve%elevate_degree(1)
            elevated_knot = refined_curve%knots()
            call ut%test(ti)%check(name=trim(family_name(family))//": elevated knot", group="core_curve", &
                res=splines%valid_knot_vector(elevated_knot,refined_curve%control_count(),refined_curve%degree()), expected=.true.)
            ti = ti + 1

            call ut%test(ti)%check(name=trim(family_name(family))//": elevated domain", group="core_curve", &
                res=[ splines%knot_start(elevated_knot,refined_curve%control_count(),refined_curve%degree()),&
                    splines%knot_end(elevated_knot,refined_curve%control_count(),refined_curve%degree())], &
                expected=[splines%knot_start(family_knot,6,2), splines%knot_end(family_knot,6,2)], tol=0.0_rk)
            ti = ti + 1

            call refined_curve%sample(parameters=Xt_family)
            Xg_family = refined_curve%samples()
            call ut%test(ti)%check(name=trim(family_name(family))//": elevation geometry", group="core_curve", &
                res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
            ti = ti + 1

            call refined_curve%define(&
                knots_u   = family_knot,&
                points     = family_Xc,&
                degree = 2)
            call refined_curve%fit_bspline(Xt_family, Xg_reference, size(Xt_family))
            call refined_curve%sample(parameters=Xt_family)
            Xg_family = refined_curve%samples()
            fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))
            call ut%test(ti)%check(name=trim(family_name(family))//": B-spline fit", group="core_curve", &
                res=fit_error, expected=0.0_rk, tol=FIT_TOL)
            ti = ti + 1

            call family_curve%define(&
                knots_u   = family_knot,&
                points     = family_Xc,&
                weights     = family_Wc,&
                degree = 2)
            call family_curve%sample(parameters=Xt_family)
            Xg_reference = family_curve%samples()
            call refined_curve%clear()
            call refined_curve%define(&
                knots_u   = family_knot,&
                points     = family_Xc,&
                degree = 2)
            call refined_curve%fit_nurbs(&
                parameters    = Xt_family,&
                points = Xg_reference,&
                counts = size(Xt_family),&
                max_iterations = 1000)
            call refined_curve%sample(parameters=Xt_family)
            Xg_family = refined_curve%samples()
            fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))
            call ut%test(ti)%check(name=trim(family_name(family))//": NURBS fit", group="core_curve", &
                res=fit_error, expected=0.0_rk, tol=NURBS_FIT_TOL)
            ti = ti + 1

        end do
    end subroutine check_knot_families

    subroutine check_full_break_refinement(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: full_break_curve
        real(rk) :: full_break_knot(9), nonopen_knot(9), full_break_Xc(6,3), full_break_Wc(6)
        real(rk) :: boundary_Xc(3,3), removable_Xc(6,3), removable_Wc(6), full_break_Xt(9)
        real(rk), allocatable :: full_break_Xg(:,:), full_break_reference(:,:), boundary_knot(:)

        full_break_knot = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.5_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        full_break_Xc = reshape([&
            0.0_rk, 0.0_rk, 0.0_rk,&
            0.2_rk, 0.8_rk, 0.1_rk,&
            0.5_rk, 0.0_rk, 0.2_rk,&
            0.5_rk, 2.0_rk, 0.3_rk,&
            0.8_rk, 2.8_rk, 0.4_rk,&
            1.0_rk, 2.0_rk, 0.5_rk], shape(full_break_Xc), order=[2,1])
        boundary_Xc = full_break_Xc(1:3,:)
        full_break_Wc = [1.0_rk, 0.7_rk, 1.2_rk, 0.9_rk, 1.3_rk, 1.0_rk]
        full_break_Xt = [0.0_rk, 0.125_rk, 0.25_rk, 0.375_rk, 0.5_rk, &
            0.625_rk, 0.75_rk, 0.875_rk, 1.0_rk]
        call full_break_curve%define(full_break_knot, full_break_Xc, full_break_Wc, degree=2)
        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_reference = full_break_curve%samples()
        call full_break_curve%elevate_degree(1)
        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_Xg = full_break_curve%samples()
        call ut%test(ti)%check(name="full-break elevation geometry", group="core_curve", &
            res=full_break_Xg, expected=full_break_reference, tol=5.0e-12_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="full-break elevation degree", group="core_curve", &
            res=full_break_curve%degree(), expected=3)
        ti = ti + 1

        nonopen_knot = [-2.0_rk, -1.0_rk, 0.0_rk, 0.5_rk, 0.5_rk, 0.5_rk, 1.0_rk, 2.0_rk, 3.0_rk]
        call full_break_curve%clear()
        call full_break_curve%define(nonopen_knot, full_break_Xc, full_break_Wc, degree=2)
        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_reference = full_break_curve%samples()
        call full_break_curve%elevate_degree(1)
        call ut%test(ti)%check(name="unclamped full-break elevation diagnostic", group="core_curve", &
            res=full_break_curve%err%ok, expected=.true.)
        ti = ti + 1

        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_Xg = full_break_curve%samples()
        call ut%test(ti)%check(name="unclamped full-break elevation geometry", group="core_curve", &
            res=full_break_Xg, expected=full_break_reference, tol=2.0e-11_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="unclamped full-break elevation degree", group="core_curve", &
            res=full_break_curve%degree(), expected=3)
        ti = ti + 1

        removable_Xc = full_break_Xc
        removable_Wc = full_break_Wc
        removable_Xc(4,:) = removable_Xc(3,:)
        removable_Wc(4) = removable_Wc(3)
        call full_break_curve%clear()
        call full_break_curve%define(&
            knots_u   = full_break_knot,&
            points     = removable_Xc,&
            weights     = removable_Wc,&
            degree = 2)
        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_reference = full_break_curve%samples()
        call full_break_curve%remove_knots(&
            knots = [0.5_rk],&
            multiplicity   = [1])
        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_Xg = full_break_curve%samples()
        boundary_knot = full_break_curve%knots()
        call ut%test(ti)%check(name="full-break removal geometry", group="core_curve", &
            res=full_break_Xg, expected=full_break_reference, tol=5.0e-12_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="full-break removal multiplicity", group="core_curve", &
            res=count(abs(boundary_knot - 0.5_rk) <= 16.0_rk*epsilon(1.0_rk)), expected=2)
        ti = ti + 1

        call full_break_curve%insert_knots(&
            knots = [0.5_rk],&
            multiplicity   = [1])
        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_Xg = full_break_curve%samples()
        boundary_knot = full_break_curve%knots()
        call ut%test(ti)%check(name="full-break reinsertion geometry", group="core_curve", &
            res=full_break_Xg, expected=full_break_reference, tol=5.0e-12_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="full-break reinsertion multiplicity", group="core_curve", &
            res=count(abs(boundary_knot - 0.5_rk) <= 16.0_rk*epsilon(1.0_rk)), expected=3)
        ti = ti + 1

        call full_break_curve%clear()
        call full_break_curve%define(&
            knots_u = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk],&
            points   = boundary_Xc)
        boundary_knot = full_break_curve%knots()
        call full_break_curve%remove_knots([0.0_rk], [1])
        call full_break_curve%err%reset()
        call ut%test(ti)%check(name="boundary removal state", group="core_curve", &
            res=full_break_curve%knots(), expected=boundary_knot, tol=0.0_rk)
        ti = ti + 1

        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_reference = full_break_curve%samples()
        call full_break_curve%insert_knots(&
            knots = [0.5_rk],&
            multiplicity   = [3])
        call full_break_curve%sample(parameters=full_break_Xt)
        full_break_Xg = full_break_curve%samples()
        boundary_knot = full_break_curve%knots()
        call ut%test(ti)%check(name="new full-break insertion geometry", group="core_curve", &
            res=full_break_Xg, expected=full_break_reference, tol=5.0e-12_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="new full-break insertion multiplicity", group="core_curve", &
            res=count(abs(boundary_knot - 0.5_rk) <= 16.0_rk*epsilon(1.0_rk)), expected=3)
        ti = ti + 1
    end subroutine check_full_break_refinement

    subroutine check_periodic_parameters(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: PERIODIC_TOL = 4096.0_rk*epsilon(1.0_rk)

        type(curve_t) :: periodic_curve
        real(rk), allocatable :: T_start(:), T_end(:), dT_start(:), dT_end(:)

        call periodic_curve%define(periodic_knot, periodic_Xc, degree=2, wrap_parameters=.true.)
        call ut%test(ti)%check(name="periodic B-spline parameter wrapping", group="core_curve", &
            res=periodic_curve%parameter_wrapping(), expected=.true.)
        ti = ti + 1

        call splines%curve_basis(0.0_rk, periodic_knot, 2, 6, tgc=T_start, dtgc=dT_start)
        call splines%curve_basis(4.0_rk, periodic_knot, 2, 6, tgc=T_end, dtgc=dT_end)
        call ut%test(ti)%check(name="explicit periodic B-spline position", group="core_curve", &
            res=matmul(T_end,periodic_Xc), expected=matmul(T_start,periodic_Xc), tol=PERIODIC_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="explicit periodic B-spline tangent", group="core_curve", &
            res=matmul(dT_end,periodic_Xc), expected=matmul(dT_start,periodic_Xc), tol=PERIODIC_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="wrapped periodic B-spline geometry", group="core_curve", &
            res=periodic_curve%evaluate(10.75_rk), expected=periodic_curve%evaluate(2.75_rk), tol=PERIODIC_TOL)
        ti = ti + 1

        call periodic_curve%derivative(2.75_rk, dT_start, T_start)
        call periodic_curve%derivative(-1.25_rk, dT_end, T_end)
        call ut%test(ti)%check(name="wrapped periodic B-spline basis", group="core_curve", &
            res=T_end, expected=T_start, tol=PERIODIC_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="wrapped periodic B-spline derivative", group="core_curve", &
            res=dT_end, expected=dT_start, tol=PERIODIC_TOL)
        ti = ti + 1

        call periodic_curve%define(periodic_knot, periodic_Xc, periodic_Wc, degree=2, wrap_parameters=.true.)
        call splines%curve_basis(0.0_rk, periodic_knot, 2, 6, tgc=T_start, dtgc=dT_start, wc=periodic_Wc)
        call splines%curve_basis(4.0_rk, periodic_knot, 2, 6, tgc=T_end, dtgc=dT_end, wc=periodic_Wc)
        call ut%test(ti)%check(name="explicit periodic NURBS position", group="core_curve", &
            res=matmul(T_end,periodic_Xc), expected=matmul(T_start,periodic_Xc), tol=PERIODIC_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="explicit periodic NURBS tangent", group="core_curve", &
            res=matmul(dT_end,periodic_Xc), expected=matmul(dT_start,periodic_Xc), tol=PERIODIC_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="wrapped periodic NURBS geometry", group="core_curve", &
            res=periodic_curve%evaluate(10.75_rk), expected=periodic_curve%evaluate(2.75_rk), tol=PERIODIC_TOL)
        ti = ti + 1

        call periodic_curve%derivative(2.75_rk, dT_start, T_start)
        call periodic_curve%derivative(-1.25_rk, dT_end, T_end)
        call ut%test(ti)%check(name="wrapped periodic NURBS basis", group="core_curve", &
            res=T_end, expected=T_start, tol=PERIODIC_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="wrapped periodic NURBS derivative", group="core_curve", &
            res=dT_end, expected=dT_start, tol=PERIODIC_TOL)
        ti = ti + 1

        call periodic_curve%insert_knots([3.5_rk], [1])
        call ut%test(ti)%check(name="parameter wrapping after curve refinement", group="core_curve", &
            res=periodic_curve%parameter_wrapping(), expected=.true.)
        ti = ti + 1
    end subroutine check_periodic_parameters

    subroutine check_periodic_curve_refinement(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: PERIODIC_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(curve_t) :: periodic_curve

        call periodic_curve%define(periodic_knot, periodic_Xc, periodic_Wc, degree=2, wrap_parameters=.true.)
        call periodic_curve%insert_knots([2.0_rk], [1])

        call ut%test(ti)%check(name="periodic curve refinement wrapping", group="core_curve", &
            res=periodic_curve%evaluate(10.75_rk), expected=periodic_curve%evaluate(2.75_rk), tol=PERIODIC_TOL)
        ti = ti + 1
    end subroutine check_periodic_curve_refinement

    subroutine check_periodic_curve_iges_properties(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: periodic_curve
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call periodic_curve%define(periodic_knot, periodic_Xc, periodic_Wc, degree=2, wrap_parameters=.true.)
        call periodic_curve%export_iges(output_dir//"forcad_periodic_curve.iges")
        found = .false.
        open(newunit=iges_unit, file=output_dir//"forcad_periodic_curve.iges", status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(iges_unit, "(A)", iostat=ios) iges_line
                if (ios /= 0) exit
                if (index(iges_line, "126,5,2,0,1,0,1") > 0) then
                    found = .true.
                    exit
                end if
            end do
            close(iges_unit)
        end if

        call ut%test(ti)%check(name="periodic curve IGES properties", group="core_curve", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_periodic_curve_iges_properties

    subroutine check_scalar_definition(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: nurbs_curve_tol = 1.0e-5_rk

        type(curve_t) :: rank_one_curve, copied_curve
        real(rk) :: rank_one_knot(6), rank_one_Xc(3), rank_one_Wc(3), expected_Xc(3,3)

        rank_one_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        rank_one_Xc = [0.0_rk, 1.0_rk, 2.0_rk]
        rank_one_Wc = [1.0_rk, 0.75_rk, 1.0_rk]
        expected_Xc = 0.0_rk
        expected_Xc(:,1) = rank_one_Xc
        call rank_one_curve%define(rank_one_knot, rank_one_Xc, rank_one_Wc)
        call ut%test(ti)%check(name="rank-one definition degree", group="core_curve", &
            res=rank_one_curve%degree(1), expected=2)
        ti = ti + 1

        call ut%test(ti)%check(name="rank-one definition control count", group="core_curve", &
            res=rank_one_curve%control_count(1), expected=3)
        ti = ti + 1

        call ut%test(ti)%check(name="curve invalid degree direction", group="core_curve", &
            res=rank_one_curve%degree(2), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="curve invalid control-count direction", group="core_curve", &
            res=rank_one_curve%control_count(2), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="rank-one definition embedding", group="core_curve", &
            res=rank_one_curve%control_points(), expected=expected_Xc, tol=0.0_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="rank-one rational midpoint", group="core_curve", &
            res=rank_one_curve%evaluate(0.5_rk), expected=[1.0_rk, 0.0_rk, 0.0_rk], tol=nurbs_curve_tol)
        ti = ti + 1

        copied_curve = rank_one_curve
        call rank_one_curve%set_control_points(5.0_rk, 1, 1)
        call ut%test(ti)%check(name="curve intrinsic assignment deep copy", group="core_curve", &
            res=copied_curve%control_points(1,1), expected=0.0_rk, tol=0.0_rk)
        ti = ti + 1
    end subroutine check_scalar_definition

    subroutine check_rejects_geometry_changing(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(8) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(5,3) = reshape([&
            0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [5,3])
        type(curve_t) :: curve
        real(rk), allocatable :: knot_after(:), Xc_after(:,:)
        logical :: preserved

        call curve%define(knot, Xc)
        call curve%remove_knots([0.5_rk], [1])

        knot_after = curve%knots()
        Xc_after = curve%control_points()
        preserved = curve%err%ok .and. size(knot_after) == size(knot) .and. &
            size(Xc_after,1) == size(Xc,1) .and. size(Xc_after,2) == size(Xc,2)
        if (preserved) preserved = maxval(abs(knot_after-knot)) <= epsilon(1.0_rk) .and. &
            maxval(abs(Xc_after-Xc)) <= epsilon(1.0_rk)

        call ut%test(ti)%check(name="curve rejects geometry-changing removal", group="core_curve", &
            res=preserved, expected=.true.)
        ti = ti + 1
    end subroutine check_rejects_geometry_changing

    subroutine check_define_clears_old_curve_controls(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: Xc(2,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk], [2,2])
        type(curve_t) :: curve

        call curve%define(&
            degree = 1,&
            counts     = 2,&
            points     = Xc)
        call curve%define(&
            breaks_u    = [0.0_rk,0.5_rk,1.0_rk],&
            degree     = 2,&
            continuity_u = [-1,1,-1])

        call ut%test(ti)%check(name="define clears old curve controls", group="core_curve", &
            res=size(curve%control_points(),1), expected=0)
        ti = ti + 1
    end subroutine check_define_clears_old_curve_controls

    subroutine check_wrapped_open_curve_iges(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: filename = "forcad_wrapped_open_curve.iges"
        type(curve_t) :: curve
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk], [2,2])
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call curve%define(&
            knots_u            = knot,&
            points              = Xc,&
            degree          = 1,&
            wrap_parameters = .true.)
        call curve%export_iges(output_dir//filename)
        found = .false.
        open(newunit=iges_unit, file=output_dir//filename, status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(iges_unit, "(A)", iostat=ios) iges_line
                if (ios /= 0) exit
                if (index(iges_line, "126,1,1,0,0,1,0") > 0) then
                    found = .true.
                    exit
                end if
            end do
            close(iges_unit)
        end if
        open(newunit=iges_unit, file=output_dir//filename, status="old", iostat=ios)
        if (ios == 0) close(iges_unit, status="delete")

        call ut%test(ti)%check(name="wrapped open curve IGES properties", group="core_curve", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_wrapped_open_curve_iges

    subroutine check_clamped_circle_iges_properties(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: filename = "forcad_closed_circle.iges"
        type(curve_t) :: curve
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call curve%circle([0.0_rk,0.0_rk,0.0_rk], 1.0_rk)
        call curve%export_iges(output_dir//filename)
        found = .false.
        open(newunit=iges_unit, file=output_dir//filename, status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(iges_unit, "(A)", iostat=ios) iges_line
                if (ios /= 0) exit
                if (index(iges_line, "126,6,2,0,1,0,0") > 0) then
                    found = .true.
                    exit
                end if
            end do
            close(iges_unit)
        end if
        open(newunit=iges_unit, file=output_dir//filename, status="old", iostat=ios)
        if (ios == 0) close(iges_unit, status="delete")

        call ut%test(ti)%check(name="clamped circle IGES properties", group="core_curve", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_clamped_circle_iges_properties

    subroutine check_periodic_refinement_iges(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: filename = "forcad_refined_periodic_curve.iges"
        type(curve_t) :: curve
        character(len=512) :: iges_line
        integer :: iges_unit, ios
        logical :: found

        call curve%define(periodic_knot, periodic_Xc, periodic_Wc, degree=2, wrap_parameters=.true.)
        call curve%insert_knots([3.5_rk], [1])
        call curve%export_iges(output_dir//filename)
        found = .false.
        open(newunit=iges_unit, file=output_dir//filename, status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(iges_unit, "(A)", iostat=ios) iges_line
                if (ios /= 0) exit
                if (index(iges_line, "126,6,2,0,1,0,1") > 0) then
                    found = .true.
                    exit
                end if
            end do
            close(iges_unit)
        end if
        open(newunit=iges_unit, file=output_dir//filename, status="old", iostat=ios)
        if (ios == 0) close(iges_unit, status="delete")

        call ut%test(ti)%check(name="periodic refinement IGES properties", group="core_curve", &
            res=found, expected=.true.)
        ti = ti + 1
    end subroutine check_periodic_refinement_iges

    subroutine check_curve_periodic_topology_query(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve

        call curve%define(periodic_knot, periodic_Xc, periodic_Wc, degree=2)

        call ut%test(ti)%check(name="curve periodic topology query", group="core_curve", &
            res=curve%parameter_topology() == "periodic", expected=.true.)
        ti = ti + 1
    end subroutine check_curve_periodic_topology_query

    subroutine check_wrapped_curve_bounded_topology(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk], [2,2])

        call curve%define(&
            knots_u            = knot,&
            points              = Xc,&
            degree          = 1,&
            wrap_parameters = .true.)

        call ut%test(ti)%check(name="wrapped curve bounded topology", group="core_curve", &
            res=curve%parameter_topology() == "bounded", expected=.true.)
        ti = ti + 1
    end subroutine check_wrapped_curve_bounded_topology

    subroutine check_curve_periodic_dof_map(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve
        integer, parameter :: expected_map(6) = [1,2,3,4,1,2]
        integer, allocatable :: map(:)

        call curve%define(periodic_knot, periodic_Xc, degree=2)
        map = curve%dof_map()

        call ut%test(ti)%check(name="curve periodic DOF map", group="core_curve", &
            res=map, expected=expected_map)
        ti = ti + 1
    end subroutine check_curve_periodic_dof_map

    subroutine check_elevated_periodic_topology(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve

        call curve%define(periodic_knot, periodic_Xc, periodic_Wc, degree=2)
        call curve%elevate_degree(1)

        call ut%test(ti)%check(name="curve elevated periodic topology", group="core_curve", &
            res=curve%parameter_topology() == "periodic", expected=.true.)
        ti = ti + 1
    end subroutine check_elevated_periodic_topology

    subroutine check_periodic_elevation_geometry(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 16384.0_rk*epsilon(1.0_rk)
        type(curve_t) :: curve
        real(rk), parameter :: Xt(6) = [0.0_rk,0.2_rk,0.9_rk,1.9_rk,3.1_rk,4.0_rk]
        real(rk) :: actual(6,2), expected(6,2)
        integer :: i

        call curve%define(periodic_knot, periodic_Xc, periodic_Wc, degree=2)
        do i = 1, size(Xt)
            expected(i,:) = curve%evaluate(Xt(i))
        end do
        call curve%elevate_degree(1)
        do i = 1, size(Xt)
            actual(i,:) = curve%evaluate(Xt(i))
        end do

        call ut%test(ti)%check(name="curve periodic elevation geometry", group="core_curve", &
            res=actual, expected=expected, tol=tol)
        ti = ti + 1
    end subroutine check_periodic_elevation_geometry

    subroutine check_periodic_curve_removal_cyclic(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve

        real(rk), allocatable :: points(:,:), weights(:)
        integer, allocatable :: removed(:)
        integer :: weighted
        logical :: correct

        correct = .true.
        do weighted = 0, 1
            if (allocated(weights)) deallocate(weights)
            if (weighted==1) weights = periodic_Wc*1.0e-200_rk
            call curve%define(periodic_knot, periodic_Xc, weights, degree=2)
            points = curve%evaluate([0.0_rk,0.2_rk,1.1_rk,3.9_rk,4.0_rk])
            call curve%insert_knots([1.1_rk],[1])
            call curve%remove_knots([1.1_rk],[1],removed)
            correct = correct .and. curve%err%ok .and. all(removed==1) .and. curve%control_count()==6 .and. &
                curve%parameter_topology()=="periodic"
            if (correct) correct = maxval(abs(curve%evaluate([0.0_rk,0.2_rk,1.1_rk,3.9_rk,4.0_rk])-points))<1.0e-12_rk
        end do

        call ut%test(ti)%check(name="periodic curve removal preserves cyclic geometry", group="core_curve", &
            res=correct, expected=.true.)
        ti = ti + 1
    end subroutine check_periodic_curve_removal_cyclic

    subroutine check_periodic_curve_seam_basis(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 4096.0_rk*epsilon(1.0_rk)
        type(curve_t) :: curve
        real(rk), allocatable :: T_start(:), T_end(:), dT_start(:), dT_end(:)
        real(rk) :: folded_start(4,2), folded_end(4,2)
        integer, allocatable :: map(:)
        integer :: i

        call curve%define(periodic_knot, periodic_Xc, periodic_Wc, degree=2)
        call curve%derivative(0.0_rk, dT_start, T_start)
        call curve%derivative(4.0_rk, dT_end, T_end)
        map = curve%dof_map()
        folded_start = 0.0_rk
        folded_end = 0.0_rk
        do i = 1, size(map)
            folded_start(map(i),1) = folded_start(map(i),1) + T_start(i)
            folded_start(map(i),2) = folded_start(map(i),2) + dT_start(i)
            folded_end(map(i),1) = folded_end(map(i),1) + T_end(i)
            folded_end(map(i),2) = folded_end(map(i),2) + dT_end(i)
        end do

        call ut%test(ti)%check(name="periodic curve seam basis", group="core_curve", &
            res=folded_end, expected=folded_start, tol=tol)
        ti = ti + 1
    end subroutine check_periodic_curve_seam_basis

    subroutine check_mapping_policy(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: knots(4) = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        real(rk), parameter :: collapsed(2, 2) = 0.0_rk
        real(rk), parameter :: reversed(2, 1) = reshape([1.0_rk, 0.0_rk], [2, 1])
        real(rk), parameter :: diagonal(2, 2) = reshape([0.0_rk, 1.0_rk, 0.0_rk, 1.0_rk], [2, 2])
        type(curve_t) :: patch
        real(rk), allocatable :: basis(:), gradient(:, :), second(:)
        real(rk) :: length

        call patch%define(knots, collapsed, degree=1)
        call patch%ansatz(1, 1, basis, gradient, length, quadrature_order=1, d2Tgc_dXg2=second, strict=.true.)
        call ut%test(ti)%check(name="strict curve rejects zero tangent", group="core_curve", &
            res=.not. patch%err%ok .and. abs(length) <= tiny(1.0_rk) .and. &
                maxval(abs(gradient)) <= tiny(1.0_rk) .and. maxval(abs(second)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1

        ! Orientation is significant for a one-coordinate mapping.
        call patch%err%reset()
        call patch%define(knots, reversed, degree=1)
        call patch%ansatz(1, 1, basis, gradient, length, quadrature_order=1, strict=.true.)
        call ut%test(ti)%check(name="strict curve rejects reversed map", group="core_curve", &
            res=.not. patch%err%ok .and. abs(length) <= tiny(1.0_rk) .and. &
                maxval(abs(gradient)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1

        call patch%err%reset()
        call patch%define(knots, diagonal, degree=1)
        call patch%ansatz(1, 1, basis, gradient, length, quadrature_order=1, strict=.true.)
        call ut%test(ti)%check(name="strict curve accepts regular map", group="core_curve", &
            res=patch%err%ok .and. length > 0.0_rk .and. all(ieee_is_finite(gradient)), expected=.true.)
        ti = ti + 1
    end subroutine check_mapping_policy

    subroutine check_put_nurbs_curve_cache(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 128.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,3) = reshape([&
            0.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: X(3,1) = reshape([&
            0.0_rk,0.25_rk,1.0_rk], [3,1])
        type(curve_t) :: curve
        real(rk), allocatable :: Xt(:), Xg(:,:)
        integer, allocatable :: elem(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt
        integer :: id

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            degree = 1)
        call curve%sample(counts=7)
        call curve%to_nurbs(X)
        call curve%nearest_sample(&
            point   = [0.5_rk,0.0_rk,0.0_rk],&
            position = nearest_Xg,&
            parameters = nearest_Xt,&
            id         = id)
        Xt = curve%parameters()
        Xg = curve%samples()
        elem = curve%sample_cells()

        call ut%test(ti)%check(name="to_nurbs curve cache replacement", group="core_curve", &
            res=curve%err%ok .and. curve%sample_count() == 3 .and. &
                size(Xt) == 3 .and. all(shape(Xg) == [3,3]) .and. &
                all(shape(elem) == [2,2]) .and. id == 2 .and. &
                maxval(abs(Xt-[0.0_rk,0.25_rk,1.0_rk])) <= tol .and. &
                abs(nearest_Xt-0.25_rk) <= tol .and. &
                maxval(abs(nearest_Xg-[0.5_rk,0.0_rk,0.0_rk])) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_put_nurbs_curve_cache

    subroutine check_nurbs_fit_rejects_increasing(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 128.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xt(9) = [&
            0.0_rk,0.125_rk,0.25_rk,0.375_rk,0.5_rk,&
            0.625_rk,0.75_rk,0.875_rk,1.0_rk]
        real(rk), parameter :: Xdata(9,1) = reshape([&
            -0.52613569629176171_rk,-2.7932097690057072_rk,&
            -0.12457766409497265_rk,-1.0921215668918383_rk,&
            -0.10431650515569141_rk,-1.1755376952645962_rk,&
            -2.2127487058295481_rk,0.02135077665918364_rk,&
            -0.26585387032100716_rk], [9,1])
        real(rk), parameter :: Xc(4,1) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk], [4,1])
        type(curve_t) :: curve
        real(rk), allocatable :: Wc(:)
        logical :: fit_failed

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            degree = 2)
        call curve%fit_nurbs(&
            parameters       = Xt,&
            points    = Xdata,&
            counts    = 9,&
            max_iterations    = 2,&
            tolerance      = 0.0_rk,&
            damping      = 0.0_rk,&
            weight_regularization = 0.0_rk)
        fit_failed = .not. curve%err%ok
        call curve%err%reset()
        Wc = curve%stored_weights()

        call ut%test(ti)%check(name="NURBS fit rejects increasing trial", group="core_curve", &
            res=fit_failed .and. size(Wc) == 4 .and. &
                maxval(abs(Wc-1.0_rk)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_nurbs_fit_rejects_increasing

    subroutine check_boundary_projected(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,1) = reshape([0.0_rk,1.0_rk], [2,1])
        type(curve_t) :: curve
        real(rk) :: nearest_Xt, nearest_Xg(1)

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            degree = 1)
        call curve%closest_point(&
            point   = [-1.0_rk],&
            tolerance        = tol,&
            max_iterations      = 5,&
            parameters = nearest_Xt,&
            position = nearest_Xg)

        call ut%test(ti)%check(name="curve boundary projected stationarity", group="core_curve", &
            res=curve%err%ok .and. abs(nearest_Xt) <= tol .and. &
                abs(nearest_Xg(1)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_boundary_projected

    subroutine check_projection_accepts_one_side(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 64.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: breakpoint = 4.0_rk/9.0_rk
        real(rk), parameter :: knot(6) = [&
            0.0_rk,0.0_rk,breakpoint,breakpoint,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,1) = reshape([&
            100.0_rk,100.0_rk,0.0_rk,1.0e-6_rk], [4,1])
        type(curve_t) :: curve
        real(rk) :: nearest_Xt, nearest_Xg(1)
        logical :: converged

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            degree = 1)
        call curve%closest_point(&
            point   = [-0.1_rk],&
            tolerance        = 0.0_rk,&
            max_iterations      = 5,&
            parameters = nearest_Xt,&
            position = nearest_Xg)
        converged = curve%err%ok
        call curve%err%reset()

        call ut%test(ti)%check(name="curve projection accepts a discontinuous one-sided minimum", group="core_curve", &
            res=converged .and. abs(nearest_Xt-breakpoint) <= tol .and. &
                abs(nearest_Xg(1)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_projection_accepts_one_side

    subroutine check_projective_scale_invariance(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 4096.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.5_rk], [2,2])
        real(rk), parameter :: Wc(2) = [1.0_rk,2.0_rk]
        type(curve_t) :: reference, small_scale, large_scale
        real(rk), allocatable :: Xg_ref(:), Xg_small(:), Xg_large(:)
        real(rk), allocatable :: T_ref(:), T_small(:), T_large(:)
        real(rk), allocatable :: dT_ref(:), dT_small(:), dT_large(:)
        real(rk), allocatable :: d2T_ref(:), d2T_small(:), d2T_large(:)

        call reference%define(knots_u=knot, points=Xc, weights=Wc, degree=1)
        call small_scale%define(knots_u=knot, points=Xc, weights=1.0e-200_rk*Wc, degree=1)
        call large_scale%define(knots_u=knot, points=Xc, weights=1.0e200_rk*Wc, degree=1)
        Xg_ref = reference%evaluate(0.37_rk)
        Xg_small = small_scale%evaluate(0.37_rk)
        Xg_large = large_scale%evaluate(0.37_rk)
        call reference%derivative2(0.37_rk, d2T_ref, dT_ref, T_ref)
        call small_scale%derivative2(0.37_rk, d2T_small, dT_small, T_small)
        call large_scale%derivative2(0.37_rk, d2T_large, dT_large, T_large)

        call ut%test(ti)%check(name="curve projective-scale invariance", group="core_curve", &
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

    subroutine check_length_weight_scale_iga_meas(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk), parameter :: scales(3) = [1.0e-200_rk,1.0_rk,1.0e200_rk]
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measures(:)
        real(rk) :: length
        integer :: geometry, gauge
        logical :: correct

        correct = .true.
        do geometry = 1, 3
            do gauge = 1, 3
                call curve%define(points=reshape([0.0_rk,scales(geometry)],[2,1]),weights=scales(gauge)*[1.0_rk,2.0_rk])
                call curve%length(length,quadrature_order=16)
                call curve%ansatz_element(1,basis,gradient,measures,quadrature_order=16)
                correct = correct .and. curve%err%ok .and. ieee_is_finite(length) .and. &
                    abs(length/scales(geometry)-1.0_rk)<1.0e-12_rk .and. &
                    abs(sum(measures)/scales(geometry)-length/scales(geometry))<1.0e-12_rk
            end do
        end do
        call ut%test(ti)%check(name="curve length weight-scale invariance and IGA measure parity", &
            res=correct,expected=.true.,msg="Rational arc length lost gauge invariance, geometry scale, or IGA parity.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_length_weight_scale_iga_meas

    subroutine check_refinement_tiny_weights(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 2.0e-11_rk
        real(rk), parameter :: knot(6) = [&
            0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xt(7) = [&
            0.0_rk,0.13_rk,0.31_rk,0.5_rk,0.72_rk,0.91_rk,1.0_rk]
        real(rk), parameter :: Xc(3,2) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,0.0_rk,1.0_rk,0.0_rk], [3,2])
        real(rk), parameter :: Wc(3) = 1.0e-200_rk*[1.0_rk,2.0_rk,1.0_rk]
        type(curve_t) :: curve
        real(rk), allocatable :: Xg_ref(:,:), Xg_insert(:,:), Xg_remove(:,:), Xg_elevate(:,:)
        real(rk), allocatable :: Wc_after(:)

        call curve%define(knots_u=knot, points=Xc, weights=Wc, degree=2)
        call curve%sample(parameters=Xt)
        Xg_ref = curve%samples()
        call curve%insert_knots([0.5_rk], [1])
        call curve%sample(parameters=Xt)
        Xg_insert = curve%samples()
        call curve%remove_knots([0.5_rk], [1])
        call curve%sample(parameters=Xt)
        Xg_remove = curve%samples()
        call curve%elevate_degree(1)
        call curve%sample(parameters=Xt)
        Xg_elevate = curve%samples()
        Wc_after = curve%stored_weights()

        call ut%test(ti)%check(name="curve refinement preserves tiny weights", group="core_curve", &
            res=curve%err%ok .and. all(ieee_is_finite(Xg_elevate)) .and. &
                all(ieee_is_finite(Wc_after)) .and. all(Wc_after > 0.0_rk) .and. &
                maxval(Wc_after) < 1.0e-190_rk .and. &
                maxval(abs(Xg_insert-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_remove-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_elevate-Xg_ref)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_refinement_tiny_weights

    subroutine check_curve_control_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: empty_Xc(:,:), nonfinite_Xc(:,:)
        type(curve_t) :: empty_curve, nonfinite_curve

        allocate(empty_Xc(2,0), nonfinite_Xc(2,1), source=0.0_rk)
        nonfinite_Xc(2,1) = ieee_value(0.0_rk,ieee_quiet_nan)
        call empty_curve%define(&
            knots_u   = knot,&
            points     = empty_Xc,&
            degree = 1)
        call nonfinite_curve%define(&
            knots_u   = knot,&
            points     = nonfinite_Xc,&
            degree = 1)

        call ut%test(ti)%check(name="curve control validation", group="core_curve", &
            res=.not. empty_curve%err%ok .and. .not. nonfinite_curve%err%ok, expected=.true.)
        ti = ti + 1
    end subroutine check_curve_control_validation

    subroutine check_scaled_curve_nearest_point(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_scale = 1.0e-8_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,1) = reshape([0.0_rk,geometry_scale], [2,1])
        type(curve_t) :: curve
        real(rk) :: nearest_Xt, nearest_Xg(1)

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            degree = 1)
        call curve%closest_point(&
            point   = [0.51_rk*geometry_scale],&
            tolerance        = 1.0e-28_rk,&
            max_iterations      = 8,&
            parameters = nearest_Xt,&
            position = nearest_Xg)

        call ut%test(ti)%check(name="scaled curve nearest point", group="core_curve", &
            res=curve%err%ok .and. abs(nearest_Xt-0.51_rk) <= 1.0e-12_rk .and. &
                abs(nearest_Xg(1)-0.51_rk*geometry_scale) <= 1.0e-20_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_scaled_curve_nearest_point

    subroutine check_fit_inputs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: rows=2
        type(curve_t) :: patch
        real(rk) :: parameters(rows+1,1), points(rows+1,1)
        integer :: i,j
        logical :: unchanged

        do i=1,rows
            do j=1,1
                parameters(i,j)=real(ibits(i-1,j-1,1),rk)
            end do
            points(i,1)=real(i,rk)
        end do
        parameters(rows+1,:)=ieee_value(0.0_rk,ieee_quiet_nan)
        points(rows+1,1)=parameters(rows+1,1)
        call patch%define(points=points(1:rows,:))
        call patch%sample(counts=2)
        call patch%fit_bspline(parameters(:,1),points(1:rows-1,:),2)
        unchanged=patch%err%get_code()==1334
        call patch%err%reset()
        call ut%test(ti)%check(name="curve short fit rows preserve samples",group="core_curve", &
            res=unchanged.and.patch%has_samples(),expected=.true.)
        ti=ti+1

        call patch%fit_nurbs(parameters(:,1),points(2:,:),2)
        unchanged=patch%err%get_code()==1335
        call patch%err%reset()
        call ut%test(ti)%check(name="curve nonfinite rational data leave controls intact",group="core_curve", &
            res=unchanged.and.all(patch%control_points()==points(:rows,:)),expected=.true.)
        ti=ti+1

        call patch%fit_bspline(parameters(:,1),points,2)
        call ut%test(ti)%check(name="curve successful fit ignores spare rows and invalidates samples",group="core_curve", &
            res=patch%err%ok.and..not.patch%has_samples(),expected=.true.)
        ti=ti+1
    end subroutine check_fit_inputs

    subroutine check_rational_polynomial_fit(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,1) = reshape([0.0_rk,1.0_rk], [2,1])
        real(rk), parameter :: Wc(2) = [1.0_rk,2.0_rk]
        real(rk), parameter :: Xt(2) = [0.0_rk,1.0_rk]
        real(rk), parameter :: Xdata(2,1) = reshape([0.0_rk,1.0_rk], [2,1])
        type(curve_t) :: curve
        real(rk), allocatable :: Xc_after(:,:)
        logical :: rejected

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            weights     = Wc,&
            degree = 1)
        call curve%fit_bspline(Xt, Xdata, 2)
        rejected = .not. curve%err%ok
        call curve%err%reset()
        Xc_after = curve%control_points()

        call ut%test(ti)%check(name="curve rational polynomial-fit rejection", group="core_curve", &
            res=rejected .and. maxval(abs(Xc_after-Xc)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_rational_polynomial_fit

    subroutine check_curve_qr_fitting_fallback(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,1) = reshape([0.0_rk,1.0_rk], [2,1])
        real(rk), parameter :: Xt(2) = [0.0_rk,1.0e-8_rk]
        real(rk), parameter :: Xdata(2,1) = reshape([3.0_rk,3.0_rk+2.0e-8_rk], [2,1])
        real(rk), parameter :: expected(2,1) = reshape([3.0_rk,5.0_rk], [2,1])
        type(curve_t) :: curve
        real(rk), allocatable :: Xc_after(:,:)

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            degree = 1)
        call curve%fit_bspline(Xt, Xdata, 2)
        Xc_after = curve%control_points()

        call ut%test(ti)%check(name="curve QR fitting fallback", group="core_curve", &
            res=curve%err%ok .and. maxval(abs(Xc_after-expected)) <= 1.0e-6_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_curve_qr_fitting_fallback

    subroutine check_ansatz_element_curve_batch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 2.0e-11_rk
        real(rk), parameter :: knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.45_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            0.0_rk,0.7_rk,1.5_rk,2.2_rk,&
            0.0_rk,0.9_rk,-0.2_rk,0.4_rk], [4,2])
        real(rk), parameter :: Wc(4) = [1.0_rk,0.65_rk,1.4_rk,0.9_rk]
        type(curve_t) :: curve
        integer, allocatable :: elem(:,:)
        real(rk), allocatable :: T(:,:), dT(:,:,:), dL(:), Xg(:,:), d2T(:,:)
        real(rk), allocatable :: T_point(:), dT_point(:,:), d2T_point(:)
        real(rk), allocatable :: jacobians(:,:,:), point(:), jacobian(:,:), parameters(:), weights(:), nearby(:,:)
        real(rk) :: dL_point, max_error, max_fd_error
        real(rk), parameter :: step = 1.0e-6_rk
        integer :: ig
        logical :: correct

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            weights     = Wc,&
            degree = 2)
        elem = curve%elements()
        call curve%ansatz_element(&
            ie          = 2,&
            Tgc         = T,&
            dTgc_dXg    = dT,&
            dL          = dL,&
            quadrature_order      = 4,&
            Xg          = Xg,&
            d2Tgc_dXg2  = d2T, dXg_dXt=jacobians)

        call integration%gauss_legendre([knot(4),knot(5)],3,parameters,weights)
        max_error = 0.0_rk
        max_fd_error = 0.0_rk
        do ig = 1, 4
            call curve%ansatz(&
                ie          = 2,&
                ig          = ig,&
                Tgc         = T_point,&
                dTgc_dXg    = dT_point,&
                dL          = dL_point,&
                quadrature_order      = 4,&
                d2Tgc_dXg2  = d2T_point, Xg=point, dXg_dXt=jacobian)
            max_error = max(max_error,maxval(abs(T(:,ig)-T_point)))
            max_error = max(max_error,maxval(abs(dT(:,:,ig)-dT_point)))
            max_error = max(max_error,maxval(abs(d2T(:,ig)-d2T_point)))
            max_error = max(max_error,abs(dL(ig)-dL_point),maxval(abs(point-Xg(:,ig))), &
                maxval(abs(jacobian-jacobians(:,:,ig))))
            nearby = curve%evaluate([parameters(ig)-step,parameters(ig)+step])
            max_fd_error = max(max_fd_error,maxval(abs(jacobian(:,1)-(nearby(2,:)-nearby(1,:))/(2.0_rk*step))))
            max_error = max(&
                max_error,&
                maxval(abs(Xg(:,ig)-matmul(T_point,Xc(elem(2,:),:)))))
        end do
        correct = curve%err%ok .and. max_error <= tol .and. max_fd_error<1.0e-7_rk .and. &
            maxval(abs(sum(T,dim=1)-1.0_rk)) <= tol .and. &
            maxval(abs(sum(dT,dim=1))) <= tol .and. &
            maxval(abs(sum(d2T,dim=1))) <= tol

        call curve%ansatz_element(&
            ie       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT,&
            dL       = dL,&
            quadrature_order   = 2, dXg_dXt=jacobians)
        correct = correct .and. size(T,1) == 3 .and. size(T,2) == 2 .and. &
            size(dT,1) == 3 .and. size(dT,2) == 2 .and. size(dT,3) == 2 .and. &
            size(dL) == 2 .and. all(shape(jacobians)==[2,1,2]) .and. maxval(abs(sum(T,dim=1)-1.0_rk)) <= tol

        call ut%test(ti)%check(name="ansatz_element curve batch parity", group="core_curve", &
            res=correct, expected=.true.)
        ti = ti + 1
    end subroutine check_ansatz_element_curve_batch

    subroutine check_ansatz_element_curve_strict(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,1) = reshape([1.0_rk,0.0_rk], [2,1])
        type(curve_t) :: curve
        type(diagnostic) :: err
        real(rk), allocatable :: jacobians(:,:,:), point(:), jacobian(:,:), values(:), gradients(:,:)
        real(rk) :: measure
        logical :: correct
        real(rk), allocatable :: T(:,:), dT(:,:,:), dL(:), Xg(:,:), d2T(:,:)

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            degree = 1)
        call curve%ansatz_element(&
            ie          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT,&
            dL          = dL,&
            Xg          = Xg,&
            d2Tgc_dXg2  = d2T,&
            strict      = .true., dXg_dXt=jacobians)
        call curve%ansatz(1,1,values,gradients,measure,strict=.true.,diagnostic=err,Xg=point,dXg_dXt=jacobian)

        correct = .not.err%ok .and. all(point==0.0_rk) .and. all(jacobian==0.0_rk)
        call curve%err%reset()
        call curve%define(points=reshape([0.0_rk,ieee_next_after(0.0_rk,1.0_rk)],[2,1]))
        call curve%ansatz(1,1,values,gradients,measure,diagnostic=err,Xg=point,dXg_dXt=jacobian)
        correct = correct .and. .not.err%ok .and. all(values==0.0_rk) .and. all(gradients==0.0_rk) .and. &
            all(point==0.0_rk) .and. all(jacobian==0.0_rk) .and. measure==0.0_rk
        call curve%define(knots_u=[0.0_rk,0.0_rk,0.125_rk,0.125_rk], &
            points=reshape([huge(1.0_rk)/4.0_rk,huge(1.0_rk)/4.0_rk],[2,1]))
        call curve%ansatz(1,1,values,gradients,measure,diagnostic=err,dXg_dXt=jacobian)
        ! A constant curve has a representable zero tangent even at a large translation.
        correct = correct .and. err%ok .and. measure==0.0_rk .and. all(jacobian==0.0_rk)
        call curve%define(knots_u=[0.0_rk,0.0_rk,0.125_rk,0.125_rk], &
            points=reshape([0.0_rk,huge(1.0_rk)/4.0_rk],[2,1]))
        call curve%ansatz(1,1,values,gradients,measure,diagnostic=err,dXg_dXt=jacobian)
        correct = correct .and. .not.err%ok .and. all(jacobian==0.0_rk)
        call ut%test(ti)%check(name="ansatz_element curve strict orientation", group="core_curve", &
            res=correct .and. &
                all(jacobians==0.0_rk) .and. maxval(abs(T)) <= tiny(1.0_rk) .and. &
                maxval(abs(dT)) <= tiny(1.0_rk) .and. maxval(abs(dL)) <= tiny(1.0_rk) .and. &
                maxval(abs(Xg)) <= tiny(1.0_rk) .and. maxval(abs(d2T)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_ansatz_element_curve_strict

    subroutine check_affine_curve_covariance_cache(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot(7) = [&
            0.0_rk,0.0_rk,0.0_rk,0.4_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(4,2) = reshape([&
            -0.5_rk,0.4_rk,1.6_rk,2.3_rk,&
            0.2_rk,1.1_rk,-0.3_rk,0.7_rk], [4,2])
        real(rk), parameter :: Wc(4) = [1.0_rk,0.7_rk,1.4_rk,0.9_rk]
        real(rk), parameter :: Xt(6) = [0.0_rk,0.13_rk,0.31_rk,0.57_rk,0.82_rk,1.0_rk]
        real(rk), parameter :: linear(2,2) = reshape([&
            1.2_rk,-0.25_rk,0.35_rk,0.8_rk], [2,2])
        real(rk), parameter :: translation(2) = [0.7_rk,-1.1_rk]
        real(rk), parameter :: center(2) = [0.3_rk,0.5_rk]
        type(curve_t) :: curve
        real(rk), allocatable :: Xc_expected(:, :), Xg_expected(:, :)
        real(rk), allocatable :: Wc_before(:), knot_before(:), Xt_before(:)
        real(rk) :: point_before(2), point_after(2), point_expected(2)
        logical :: correct

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            weights     = Wc,&
            degree = 2)
        call curve%sample(parameters = Xt)
        Xc_expected = affine_points(curve%control_points(), linear, translation, center)
        Xg_expected = affine_points(curve%samples(), linear, translation, center)
        Wc_before = curve%stored_weights()
        knot_before = curve%knots()
        Xt_before = curve%parameters()
        point_before = curve%evaluate(0.37_rk)
        point_expected = center + matmul(linear,point_before-center) + translation

        call curve%transform(linear=linear, offset=translation, pivot=center)
        point_after = curve%evaluate(0.37_rk)

        correct = curve%err%ok .and. &
            maxval(abs(curve%control_points()-Xc_expected)) <= tol .and. &
            maxval(abs(curve%samples()-Xg_expected)) <= tol .and. &
            maxval(abs(point_after-point_expected)) <= tol .and. &
            maxval(abs(curve%stored_weights()-Wc_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(curve%knots()-knot_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(curve%parameters()-Xt_before)) <= tiny(1.0_rk)

        call ut%test(ti)%check(name="affine curve covariance and cache", group="core_curve", &
            res=correct, expected=.true.)
        ti = ti + 1
    end subroutine check_affine_curve_covariance_cache

    subroutine check_invalid_curve_affine_shape(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(2,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.5_rk], [2,2])
        real(rk), parameter :: bad_linear(3,3) = reshape([&
            1.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk], [3,3])
        type(curve_t) :: curve
        real(rk), allocatable :: Xc_before(:,:), Xg_before(:,:)

        call curve%define(&
            knots_u   = knot,&
            points     = Xc,&
            degree = 1)
        call curve%sample(counts = 7)
        Xc_before = curve%control_points()
        Xg_before = curve%samples()

        call curve%transform(linear = bad_linear)
        call curve%err%reset()

        call ut%test(ti)%check(name="invalid curve affine shape is atomic", group="core_curve", &
            res=maxval(abs(curve%control_points()-Xc_before)) <= tiny(1.0_rk) .and. &
                maxval(abs(curve%samples()-Xg_before)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_invalid_curve_affine_shape

    subroutine check_retained_basis_samples(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk), parameter :: controls(3,1) = reshape([0.0_rk,0.5_rk,1.0_rk],[3,1])
        real(rk), parameter :: samples(3) = [0.0_rk,0.5_rk,1.0_rk]
        real(rk), allocatable :: values(:,:), cached_values(:,:), after_values(:,:), points(:,:)
        real(rk), allocatable :: parameters(:)
        real(rk) :: nearest_Xt, nearest_Xg(1)
        integer, allocatable :: connectivity(:,:), after_connectivity(:,:)
        integer :: method, representation
        logical :: correct
        character(len=80) :: name

        do representation = 1, 2
            if (representation == 1) then
                call curve%define(points=controls)
            else
                call curve%define(points=controls,weights=[1.0_rk,2.0_rk,1.0_rk])
            end if
            call curve%sample(parameters=samples)
            points = curve%samples()
            connectivity = curve%sample_cells()
            call curve%basis(Tgc=cached_values)
            do method = 1, 4
                select case (method)
                case (1)
                    call curve%basis(parameters=[0.2_rk,0.4_rk,0.6_rk],Tgc=values)
                case (2)
                    call curve%derivative(counts=7,dTgc=values)
                case (3)
                    call curve%derivative2(parameters=[0.1_rk,0.8_rk],d2Tgc=values)
                case default
                    call curve%derivative_order(order=3,counts=4,Dgc=values)
                end select
                parameters = curve%parameters()
                after_connectivity = curve%sample_cells()
                call curve%basis(Tgc=after_values)
                call curve%nearest_sample(point=[1.0_rk],position=nearest_Xg,parameters=nearest_Xt)
                correct = curve%err%ok .and. curve%sample_count() == 3 .and. size(parameters) == 3
                if (correct) correct = maxval(abs(parameters-samples)) <= tiny(1.0_rk) .and. &
                    maxval(abs(curve%samples()-points)) <= tiny(1.0_rk) .and. &
                    all(after_connectivity == connectivity) .and. &
                    maxval(abs(after_values-cached_values)) <= tiny(1.0_rk) .and. &
                    abs(nearest_Xt-1.0_rk) <= tiny(1.0_rk) .and. &
                    abs(nearest_Xg(1)-1.0_rk) <= tiny(1.0_rk)
                write(name,"(a,i0,a,i0)") "curve query preserves samples: method ",method,", representation ",representation
                call ut%test(ti)%check(name=trim(name),res=correct,expected=.true., &
                    msg="A basis query changed sampled point/parameter pairing.",group="core_curve")
                ti = ti + 1
            end do
        end do
    end subroutine check_retained_basis_samples

    subroutine check_curve_nonfinite_geometry_point(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk), parameter :: controls(2,1) = reshape([0.0_rk,1.0_rk],[2,1])
        real(rk), allocatable :: values(:,:), parameters(:), scalar_values(:), point(:)
        real(rk) :: nan
        integer :: method, invalid
        logical :: rejected
        character(len=80) :: name

        call curve%define(points=controls)
        call curve%sample(counts=3)
        nan = ieee_value(0.0_rk,ieee_quiet_nan)
        do method = 1, 4
            do invalid = 1, 3
                select case (invalid)
                case (1)
                    if (allocated(parameters)) deallocate(parameters)
                    allocate(parameters(0))
                case (2)
                    parameters = [nan]
                case default
                    parameters = [0.5_rk]
                end select
                select case (method)
                case (1)
                    if (invalid == 3) then
                        call curve%basis(counts=0,Tgc=values)
                    else
                        call curve%basis(parameters=parameters,Tgc=values)
                    end if
                case (2)
                    if (invalid == 3) then
                        call curve%derivative(counts=0,dTgc=values)
                    else
                        call curve%derivative(parameters=parameters,dTgc=values)
                    end if
                case (3)
                    if (invalid == 3) then
                        call curve%derivative2(counts=0,d2Tgc=values)
                    else
                        call curve%derivative2(parameters=parameters,d2Tgc=values)
                    end if
                case default
                    if (invalid == 3) then
                        call curve%derivative_order(order=1,counts=0,Dgc=values)
                    else
                        call curve%derivative_order(order=1,parameters=parameters,Dgc=values)
                    end if
                end select
                rejected = .not. curve%err%ok .and. size(values) == 0
                call curve%err%reset()
                rejected = rejected .and. curve%sample_count() == 3 .and. size(curve%parameters()) == 3
                write(name,"(a,i0,a,i0)") "curve invalid vector query: method ",method,", input ",invalid
                call ut%test(ti)%check(name=trim(name),res=rejected,expected=.true., &
                    msg="Invalid vector input was accepted or changed the sampling cache.",group="core_curve")
                ti = ti + 1
            end do
            select case (method)
            case (1)
                call curve%basis(parameters=nan,Tgc=scalar_values)
            case (2)
                call curve%derivative(parameters=nan,dTgc=scalar_values)
            case (3)
                call curve%derivative2(parameters=nan,d2Tgc=scalar_values)
            case default
                call curve%derivative_order(parameters=nan,order=1,Dgc=scalar_values)
            end select
            rejected = .not. curve%err%ok .and. size(scalar_values) == 0
            call curve%err%reset()
            write(name,"(a,i0)") "curve nonfinite scalar query: method ",method
            call ut%test(ti)%check(name=trim(name),res=rejected,expected=.true., &
                msg="A nonfinite scalar parameter reached an evaluation kernel.",group="core_curve")
            ti = ti + 1
        end do
        point = curve%evaluate(nan)
        call ut%test(ti)%check(name="curve nonfinite geometry point",res=size(point)==0,expected=.true., &
            msg="A nonfinite physical point query did not return an empty result.",group="core_curve")
        ti = ti + 1

        call curve%sample(parameters=[nan])
        rejected = .not. curve%err%ok
        call curve%err%reset()
        parameters = curve%parameters()
        point = curve%samples(3)
        rejected = rejected .and. curve%sample_count()==3 .and. size(parameters)==3 .and. &
            abs(point(1)-1.0_rk)<=tiny(1.0_rk)
        call ut%test(ti)%check(name="curve nonfinite sampling is atomic",res=rejected,expected=.true., &
            msg="Rejected sampling replaced a valid point/parameter cache.",group="core_curve")
        ti = ti + 1
    end subroutine check_curve_nonfinite_geometry_point

    subroutine check_element_numbering(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve, fresh
        real(rk), parameter :: controls(2,1) = reshape([0.0_rk,1.0_rk],[2,1])
        real(rk), allocatable :: invalid_controls(:,:), values(:,:), before(:,:), point(:)
        integer, allocatable :: elements(:,:)
        logical :: rejected
        integer :: invalid
        character(len=80) :: name

        call curve%define(points=controls)
        call curve%sample(counts=3)
        before = curve%samples()
        do invalid = 1, 3
            if (allocated(invalid_controls)) deallocate(invalid_controls)
            select case (invalid)
            case (1)
                allocate(invalid_controls(0,1))
            case (2)
                allocate(invalid_controls(2,0))
            case default
                invalid_controls = controls
                invalid_controls(1,1) = ieee_value(0.0_rk,ieee_quiet_nan)
            end select
            call curve%define(points=invalid_controls)
            rejected = .not. curve%err%ok
            call curve%err%reset()
            point = curve%evaluate(0.5_rk)
            rejected = rejected .and. curve%control_count()==2 .and. curve%degree()==1 .and. &
                maxval(abs(curve%control_points()-controls))<=tiny(1.0_rk) .and. &
                maxval(abs(curve%samples()-before))<=tiny(1.0_rk) .and. &
                abs(point(1)-0.5_rk)<=tiny(1.0_rk)
            write(name,"(a,i0)") "curve rejected Bezier controls preserve geometry ",invalid
            call ut%test(ti)%check(name=trim(name),res=rejected,expected=.true., &
                msg="Invalid Bezier controls mutated a valid curve.",group="core_curve")
            ti = ti + 1
        end do

        elements = fresh%elements()
        rejected = all(shape(elements)==[0,0])
        elements = curve%elements()
        rejected = rejected .and. all(shape(elements)==[1,2])
        if (rejected) rejected = all(elements(1,:)==[1,2])
        call ut%test(ti)%check(name="curve elements follow the current space", &
            res=rejected,expected=.true.,group="core_curve")
        ti = ti + 1

        fresh = curve
        rejected = fresh%has_samples().and.fresh%coordinate_count()==size(controls,2)
        call fresh%clear()
        rejected = rejected.and..not.fresh%has_samples().and.fresh%coordinate_count()==0.and.fresh%control_count()==0
        call ut%test(ti)%check(name="curve effective weight and scalar index bounds", &
            res=rejected.and.abs(fresh%control_points(1,1))<=tiny(1.0_rk).and.abs(fresh%samples(1,1))<=tiny(1.0_rk).and. &
                abs(fresh%weight(1))<=tiny(1.0_rk).and.abs(fresh%knots(1))<=tiny(1.0_rk).and. &
                abs(curve%control_points(0,1))<=tiny(1.0_rk).and.abs(curve%samples(4,1))<=tiny(1.0_rk).and. &
                curve%weight(1)==1.0_rk.and.size(curve%stored_weights())==0.and.abs(curve%knots(0))<=tiny(1.0_rk),expected=.true., &
            msg="Implicit control weights are one and invalid indices return zero.",group="core_curve")
        ti = ti + 1

        call fresh%define(points=controls)
        call fresh%basis(parameters=[0.2_rk,0.4_rk],Tgc=values)
        rejected = fresh%err%ok .and. fresh%sample_count()==0 .and. size(fresh%parameters())==0
        call fresh%basis(Tgc=values)
        rejected = rejected.and..not.fresh%err%ok.and.size(values)==0
        call ut%test(ti)%check(name="curve explicit basis query leaves sampling absent", &
            res=rejected,expected=.true.,msg="An explicit basis query created unrelated sampling state.", &
            group="core_curve")
        ti = ti + 1
    end subroutine check_element_numbering

    subroutine check_nonfinite_controls(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk), parameter :: controls(2,1) = reshape([0.0_rk,1.0_rk],[2,1])
        real(rk), parameter :: knots(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: invalid_controls(2,1)
        logical :: rejected
        integer :: method
        character(len=80) :: name

        call curve%define(points=controls)
        invalid_controls = controls
        invalid_controls(2,1) = ieee_value(0.0_rk,ieee_quiet_nan)
        do method = 1, 3
            select case (method)
            case (1)
                call curve%define(knots_u=knots,points=invalid_controls(:,1))
            case (2)
                call curve%define(breaks_u=[0.0_rk,1.0_rk],degree=1,continuity_u=[-1,-1],points=invalid_controls)
            case default
                call curve%define(degree=1,counts=2,points=invalid_controls)
            end select
            rejected = .not. curve%err%ok
            call curve%err%reset()
            rejected = rejected .and. maxval(abs(curve%control_points()-controls))<=tiny(1.0_rk)
            write(name,"(a,i0)") "curve constructors reject nonfinite coordinates ",method
            call ut%test(ti)%check(name=trim(name),res=rejected,expected=.true., &
                msg="A constructor accepted nonfinite controls or changed valid geometry.",group="core_curve")
            ti = ti + 1
        end do
    end subroutine check_nonfinite_controls

    subroutine check_extreme_measures(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        type(diagnostic) :: err
        real(rk), allocatable :: basis(:), gradient(:,:), second(:)
        real(rk), allocatable :: values(:,:), gradients(:,:,:), measures(:), seconds(:,:)
        real(rk), allocatable :: point(:), jacobian(:,:), points(:,:), jacobians(:,:,:)
        real(rk) :: geometry_scale, measure, length
        integer :: scale_case
        logical :: correct
        character(len=80) :: name

        do scale_case = 1, 2
            geometry_scale = 1.0e-200_rk
            if (scale_case == 2) geometry_scale = 1.0e200_rk
            call curve%define(points=reshape([0.0_rk,geometry_scale],[2,1]))
            call curve%ansatz(1,1,basis,gradient,measure,quadrature_order=2,d2Tgc_dXg2=second,strict=.true.,diagnostic=err, &
                Xg=point,dXg_dXt=jacobian)
            correct = err%ok .and. all(ieee_is_finite(gradient)) .and. all(ieee_is_finite(second))
            if (correct) correct = maxval(abs(gradient(:,1)*geometry_scale-[-1.0_rk,1.0_rk]))<1.0e-12_rk .and. &
                abs(measure/geometry_scale-0.5_rk)<1.0e-12_rk
            call curve%ansatz_element(1,values,gradients,measures,quadrature_order=2,d2Tgc_dXg2=seconds,strict=.true., &
                diagnostic=err, &
                Xg=points,dXg_dXt=jacobians)
            correct = correct .and. maxval(abs(jacobian/geometry_scale-1.0_rk))<1.0e-12_rk .and. &
                maxval(abs(jacobians/geometry_scale-1.0_rk))<1.0e-12_rk .and. all(point==points(:,1))
            correct = correct .and. err%ok .and. all(ieee_is_finite(gradients)) .and. all(ieee_is_finite(seconds))
            if (correct) correct = maxval(abs(gradients(:,1,1)*geometry_scale-[-1.0_rk,1.0_rk]))<1.0e-12_rk .and. &
                abs(sum(measures)/geometry_scale-1.0_rk)<1.0e-12_rk
            call curve%length(length,quadrature_order=2)
            correct = correct .and. abs(length/geometry_scale-1.0_rk)<1.0e-12_rk
            write(name,"(a,i0)") "existing curve analysis avoids squared-norm range loss ",scale_case
            call ut%test(ti)%check(name=trim(name),res=correct,expected=.true., &
                msg="Representable curve measures or first derivatives lost scale.",group="core_curve")
            ti = ti+1
        end do
    end subroutine check_extreme_measures

    subroutine check_existing_curve_ansatz_supports(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        type(diagnostic) :: err
        real(rk), allocatable :: basis(:), gradient(:,:), reference(:), reference_gradient(:,:)
        real(rk), allocatable :: values(:,:), gradients(:,:,:), measures(:), reference_values(:,:)
        real(rk), allocatable :: point(:), jacobian(:,:), points(:,:), jacobians(:,:,:)
        real(rk), allocatable :: reference_point(:), reference_jacobian(:,:), reference_points(:,:), reference_jacobians(:,:,:)
        real(rk) :: measure
        logical :: correct(8), sticky
        integer :: query

        call curve%define(points=reshape([0.0_rk,0.5_rk,1.0_rk,0.0_rk,0.6_rk,0.1_rk],[3,2]), &
            weights=[1.0_rk,2.0_rk,1.0_rk])
        call curve%ansatz(1,1,reference,reference_gradient,measure,quadrature_order=2,diagnostic=err, &
            Xg=reference_point,dXg_dXt=reference_jacobian)
        call curve%ansatz_element(1,reference_values,gradients,measures,quadrature_order=2,diagnostic=err, &
            Xg=reference_points,dXg_dXt=reference_jacobians)
        call curve%basis(parameters=ieee_value(0.0_rk,ieee_quiet_nan),Tgc=basis)
        sticky = .not. curve%err%ok

        !$omp parallel do default(none) shared(curve,correct,reference,reference_gradient,reference_point,reference_jacobian) &
        !$omp private(query,err,basis,gradient,measure,point,jacobian)
        do query = 1, 8
            if (mod(query,2)==0) then
                call curve%ansatz(1,1,basis,gradient,measure,quadrature_order=2,diagnostic=err,Xg=point,dXg_dXt=jacobian)
                correct(query) = err%ok
                if (correct(query)) correct(query) = maxval(abs(basis-reference))<1.0e-13_rk .and. &
                    maxval(abs(gradient-reference_gradient))<1.0e-12_rk .and. &
                    all(point==reference_point).and.all(jacobian==reference_jacobian)
            else
                call curve%ansatz(1,1,basis,gradient,measure,quadrature_order=0,diagnostic=err,Xg=point,dXg_dXt=jacobian)
                correct(query) = .not.err%ok.and.size(basis)==0.and.size(gradient)==0.and.size(point)==0.and.size(jacobian)==0
            end if
        end do
        !$omp end parallel do
        call ut%test(ti)%check(name="existing curve ansatz supports caller-owned parallel diagnostics", &
            res=sticky.and.all(correct).and..not.curve%err%ok,expected=.true., &
            msg="Private errors changed shared geometry diagnostics or rational evaluation.",group="core_curve")
        ti = ti+1

        !$omp parallel do default(none) shared(curve,correct,reference_values,reference_points,reference_jacobians) &
        !$omp private(query,err,values,gradients,measures,points,jacobians)
        do query = 1, 8
            if (mod(query,2)==0) then
                call curve%ansatz_element(1,values,gradients,measures,quadrature_order=2,diagnostic=err,Xg=points,dXg_dXt=jacobians)
                correct(query) = err%ok
                if (correct(query)) correct(query) = maxval(abs(values-reference_values))<1.0e-13_rk .and. &
                    all(points==reference_points).and.all(jacobians==reference_jacobians)
            else
                call curve%ansatz_element(0,values,gradients,measures,quadrature_order=2,diagnostic=err,Xg=points,dXg_dXt=jacobians)
                correct(query) = .not.err%ok.and.size(values)==0.and.size(gradients)==0.and.size(measures)==0 .and. &
                    size(points)==0.and.size(jacobians)==0
            end if
        end do
        !$omp end parallel do
        call curve%err%reset()
        call curve%define(points=reshape([0.0_rk,1.0_rk],[2,1]))
        call curve%fit_bspline([0.0_rk,1.0_rk],reshape([real(rk) ::],[2,0]),2)
        sticky=curve%err%get_code()==1334
        call curve%err%reset()
        call ut%test(ti)%check(name="An empty fit cannot overwrite a valid control net",group="core_curve", &
            res=sticky.and.curve%coordinate_count()==1.and.all(curve%control_points()==reshape([0.0_rk,1.0_rk],[2,1])), &
            expected=.true.)
        ti=ti+1
        ! Exercise the separate strict diagnostic path on a basis without a physical geometry.
        call curve%clear()
        call curve%define(breaks_u=[0.0_rk,1.0_rk],degree=1,continuity_u=[-1,-1])
        call curve%ansatz(1,1,basis,gradient,measure,strict=.true.,diagnostic=err,dXg_dXt=jacobian)
        correct(1) = correct(1).and..not.err%ok.and.size(basis)==0.and.size(jacobian)==0
        call curve%ansatz_element(1,values,gradients,measures,strict=.true.,diagnostic=err,dXg_dXt=jacobians)
        correct(1) = correct(1).and..not.err%ok.and.size(values)==0.and.size(jacobians)==0
        call curve%basis(parameters=ieee_value(0.0_rk,ieee_quiet_nan),Tgc=basis)
        call ut%test(ti)%check(name="Element buffers support independent parallel diagnostics", &
            res=all(correct).and..not.curve%err%ok,expected=.true., &
            msg="Per-element caller diagnostics touched the shared object error state.",group="core_curve")
        ti = ti+1
    end subroutine check_existing_curve_ansatz_supports

    subroutine check_bulk_controls_preserve_grid(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve, polynomial
        real(rk), parameter :: controls(3,2) = reshape([0.0_rk,0.5_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk],[3,2])
        real(rk), parameter :: parameters(4) = [0.0_rk,0.2_rk,0.7_rk,1.0_rk]
        real(rk), allocatable :: points(:,:), changed(:,:), weights(:), midpoint(:)
        integer, allocatable :: display(:,:), elements(:,:)
        real(rk) :: invalid, bad_controls(3,2), nearest(2), nearest_parameter
        logical :: correct
        integer :: request, nearest_id

        invalid = ieee_value(0.0_rk,ieee_quiet_nan)
        call curve%define(points=controls)
        call curve%sample(parameters=parameters)
        points = curve%samples()
        elements = curve%elements()
        changed = 2.0_rk*controls+3.0_rk
        call curve%set_control_points(points=changed)
        correct = curve%err%ok .and. curve%sample_count()==0 .and. size(curve%samples())==0 .and. &
            size(curve%sample_cells())==0 .and. all(curve%elements()==elements)
        correct = correct .and. maxval(abs(curve%parameters()-parameters))<tiny(1.0_rk)
        correct = correct .and. size(curve%sample_cells())==0 .and. size(curve%samples(1))==0
        call curve%export_samples(output_dir//"curve_invalidated_samples.vtk")
        correct = correct .and. .not. curve%err%ok
        call curve%err%reset()
        call curve%nearest_sample([0.0_rk,0.0_rk],nearest,nearest_parameter,nearest_id)
        correct = correct .and. nearest_id==0 .and. maxval(abs(nearest))<tiny(1.0_rk) .and. &
            abs(nearest_parameter)<tiny(1.0_rk)
        call curve%sample()
        correct = correct .and. curve%err%ok .and. curve%sample_count()==size(parameters)
        if (correct) correct = maxval(abs(curve%samples()-(2.0_rk*points+3.0_rk)))<1.0e-14_rk
        call ut%test(ti)%check(name="Bulk control edits preserve the grid and refresh coordinates", &
            res=correct,expected=.true.,msg="A bulk edit retained stale samples or lost fixed topology/grid data.", &
            group="core_curve")
        ti = ti+1

        call curve%set_weights(weights=[1.0_rk,2.0_rk,1.0_rk])
        correct = curve%err%ok .and. curve%is_rational() .and. curve%sample_count()==0
        call curve%sample()
        midpoint = (changed(1,:)+4.0_rk*changed(2,:)+changed(3,:))/6.0_rk
        correct = correct .and. maxval(abs(curve%evaluate(0.5_rk)-midpoint))<1.0e-14_rk
        call curve%set_weights(value=1.0_rk,index=2)
        correct = correct .and. .not. curve%is_rational() .and. curve%sample_count()==0
        call curve%sample()
        call polynomial%define(points=controls)
        call polynomial%set_weights(value=2.0_rk,index=2)
        correct = correct .and. polynomial%err%ok .and. polynomial%is_rational()
        correct = correct .and. maxval(abs(polynomial%stored_weights()-[1.0_rk,2.0_rk,1.0_rk]))<tiny(1.0_rk)
        call ut%test(ti)%check(name="curve bulk and scalar weights support implicit unit weights", &
            res=correct,expected=.true.,msg="Weight edits did not classify or refresh polynomial/rational geometry.", &
            group="core_curve")
        ti = ti+1

        points = curve%samples()
        display = curve%sample_cells()
        bad_controls = changed
        bad_controls(2,2) = invalid
        correct = .true.
        do request = 1, 4
            select case (request)
            case (1)
                call curve%set_control_points(points=changed(:2,:))
            case (2)
                call curve%set_control_points(points=bad_controls)
            case (3)
                call curve%set_control_points(value=invalid,index=2,coordinate=2)
            case default
                call curve%set_control_points(value=1.0_rk,index=4,coordinate=1)
            end select
            correct = correct .and. .not. curve%err%ok
            call curve%err%reset()
            correct = correct .and. all(shape(curve%control_points())==shape(changed))
            if (correct) correct = maxval(abs(curve%control_points()-changed))<tiny(1.0_rk) .and. &
                maxval(abs(curve%samples()-points))<tiny(1.0_rk) .and. all(curve%sample_cells()==display)
        end do
        call ut%test(ti)%check(name="curve rejected scalar and bulk controls are atomic", &
            res=correct,expected=.true.,msg="Invalid control edits changed controls or sampling caches.", &
            group="core_curve")
        ti = ti+1

        weights = curve%stored_weights()
        correct = .true.
        do request = 1, 4
            select case (request)
            case (1)
                call curve%set_weights(weights=[1.0_rk,1.0_rk])
            case (2)
                call curve%set_weights(weights=[1.0_rk,-1.0_rk,1.0_rk])
            case (3)
                call curve%set_weights(weights=[1.0_rk,invalid,1.0_rk])
            case default
                call curve%set_weights(value=invalid,index=2)
            end select
            correct = correct .and. .not. curve%err%ok
            call curve%err%reset()
            if (correct) correct = maxval(abs(curve%stored_weights()-weights))<tiny(1.0_rk) .and. &
                maxval(abs(curve%samples()-points))<tiny(1.0_rk) .and. .not. curve%is_rational()
        end do
        call polynomial%define(points=controls)
        call polynomial%set_weights(value=-1.0_rk,index=2)
        correct = correct .and. .not. polynomial%err%ok
        call polynomial%err%reset()
        correct = correct .and. size(polynomial%stored_weights())==0 .and. .not. polynomial%is_rational()
        call ut%test(ti)%check(name="curve rejected weights preserve caches and implicit weights", &
            res=correct,expected=.true.,msg="An invalid weight edit changed stored or implicit weights.", &
            group="core_curve")
        ti = ti+1

        correct = .true.
        do request = 1, 3
            select case (request)
            case (1)
                call curve%sample(counts=0)
            case (2)
                call curve%sample(parameters=[real(rk) ::])
            case default
                call curve%sample(parameters=[0.0_rk,invalid,1.0_rk])
            end select
            correct = correct .and. .not. curve%err%ok
            call curve%err%reset()
            correct = correct .and. curve%sample_count()==size(parameters)
            if (correct) correct = maxval(abs(curve%parameters()-parameters))<tiny(1.0_rk) .and. &
                maxval(abs(curve%samples()-points))<tiny(1.0_rk) .and. all(curve%sample_cells()==display)
        end do
        call curve%sample(counts=0,parameters=parameters)
        correct = correct .and. curve%err%ok .and. curve%sample_count()==size(parameters)
        call ut%test(ti)%check(name="curve sampling is atomic and explicit parameters take precedence", &
            res=correct,expected=.true.,msg="A rejected sample request changed a cache or precedence changed.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_bulk_controls_preserve_grid

    subroutine check_hessians_preserve_analytic(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk), allocatable :: second(:), first(:), basis(:), seconds(:,:), firsts(:,:), bases(:,:)
        real(rk) :: expected_second(3), expected_first(3), expected_basis(3), weight_scale
        logical :: correct
        integer :: model, outputs

        correct = .true.
        do model = 1, 3
            if (model==1) then
                call curve%define(points=reshape([0.0_rk,0.5_rk,1.0_rk],[3,1]))
                expected_second = [2.0_rk,-4.0_rk,2.0_rk]
                expected_first = [-1.0_rk,0.0_rk,1.0_rk]
                expected_basis = [0.25_rk,0.5_rk,0.25_rk]
            else
                weight_scale = 1.0e200_rk
                if (model==3) weight_scale = 1.0e-200_rk
                call curve%define(points=reshape([0.0_rk,0.5_rk,1.0_rk],[3,1]), &
                    weights=weight_scale*[1.0_rk,2.0_rk,1.0_rk])
                expected_second = [16.0_rk,-32.0_rk,16.0_rk]/9.0_rk
                expected_first = [-2.0_rk,0.0_rk,2.0_rk]/3.0_rk
                expected_basis = [1.0_rk,4.0_rk,1.0_rk]/6.0_rk
            end if
            do outputs = 0, 3
                select case (outputs)
                case (0)
                    call curve%derivative2(0.5_rk,second)
                    call curve%derivative2(parameters=[0.5_rk],d2Tgc=seconds)
                case (1)
                    call curve%derivative2(0.5_rk,second,dTgc=first)
                    call curve%derivative2(parameters=[0.5_rk],d2Tgc=seconds,dTgc=firsts)
                case (2)
                    call curve%derivative2(0.5_rk,second,Tgc=basis)
                    call curve%derivative2(parameters=[0.5_rk],d2Tgc=seconds,Tgc=bases)
                case default
                    call curve%derivative2(0.5_rk,second,first,basis)
                    call curve%derivative2(parameters=[0.5_rk],d2Tgc=seconds,dTgc=firsts,Tgc=bases)
                end select
                correct = correct .and. curve%err%ok .and. maxval(abs(second-expected_second))<1.0e-13_rk .and. &
                    maxval(abs(seconds(1,:)-expected_second))<1.0e-13_rk
                if (outputs==1 .or. outputs==3) correct = correct .and. &
                    maxval(abs(first-expected_first))<1.0e-13_rk .and. maxval(abs(firsts(1,:)-expected_first))<1.0e-13_rk
                if (outputs==2 .or. outputs==3) correct = correct .and. &
                    maxval(abs(basis-expected_basis))<1.0e-13_rk .and. maxval(abs(bases(1,:)-expected_basis))<1.0e-13_rk
            end do
        end do
        call ut%test(ti)%check(name="Analytic Hessians for all optional output combinations", &
            res=correct,expected=.true.,msg="Polynomial or rational second derivatives lost an output or weight scale.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_hessians_preserve_analytic

    subroutine check_selected_hessians_preserve(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        integer, parameter :: selected(7) = [3,1,3,0,-1,5,4]
        real(rk), parameter :: step = 1.0e-6_rk
        real(rk), allocatable :: plus(:), minus(:), reference_first(:), reference_basis(:)
        real(rk), allocatable :: second(:), first(:), basis(:)
        real(rk) :: expected_second(7), expected_first(7), expected_basis(7)
        logical :: correct
        integer :: output, index

        call curve%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,0.4_rk,1.0_rk,1.0_rk,1.0_rk], &
            points=reshape([0.0_rk,0.3_rk,0.7_rk,1.0_rk],[4,1]),weights=[1.0_rk,2.0_rk,0.5_rk,3.0_rk], &
            wrap_parameters=.true.)
        call curve%derivative(0.2_rk+step,plus)
        call curve%derivative(0.2_rk-step,minus)
        call curve%derivative(0.2_rk,reference_first,reference_basis)
        expected_second = 0.0_rk
        expected_first = 0.0_rk
        expected_basis = 0.0_rk
        do output = 1, size(selected)
            index = selected(output)
            if (index<1 .or. index>4) cycle
            expected_second(output) = (plus(index)-minus(index))/(2.0_rk*step)
            expected_first(output) = reference_first(index)
            expected_basis(output) = reference_basis(index)
        end do
        call curve%derivative2(1.2_rk,second,first,basis,elem=selected)
        correct = curve%err%ok .and. size(second)==size(selected)
        if (correct) correct = maxval(abs(second-expected_second))<2.0e-7_rk .and. &
            maxval(abs(first-expected_first))<1.0e-13_rk .and. maxval(abs(basis-expected_basis))<1.0e-13_rk
        call curve%derivative2(1.2_rk,second,elem=selected)
        correct = correct .and. maxval(abs(second-expected_second))<2.0e-7_rk
        call curve%derivative2(0.2_rk,second,first,basis,elem=[integer ::])
        correct = correct .and. curve%err%ok .and. size(second)==0 .and. size(first)==0 .and. size(basis)==0
        call ut%test(ti)%check(name="Selected Hessians retain normalization and index order", &
            res=correct,expected=.true.,msg="Selected Hessians changed derivatives, wrapping, duplicates, or invalid indices.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_selected_hessians_preserve

    subroutine check_batched_evaluate_accepts(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve, unset
        real(rk), parameter :: controls(3,2) = reshape([0.0_rk,0.5_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk],[3,2])
        real(rk), parameter :: weights(3) = [1.0_rk,2.0_rk,1.0_rk]
        real(rk), allocatable :: batch(:,:), cached(:,:), empty(:,:), rejected(:,:), parameters(:)
        real(rk) :: inputs(6), expected(3,2), basis(3), u
        integer, allocatable :: display(:,:)
        logical :: correct
        integer :: point

        call curve%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk], &
            points=controls,weights=weights,wrap_parameters=.true.)
        call curve%sample(counts=5)
        cached = curve%samples()
        parameters = curve%parameters()
        display = curve%sample_cells()
        inputs = [0.1_rk,0.0_rk,0.4_rk,0.0_rk,1.2_rk,0.0_rk]
        inputs(2::2) = ieee_value(0.0_rk,ieee_quiet_nan)
        batch = curve%evaluate(inputs(1::2))
        do point = 1, 3
            u = modulo(inputs(2*point-1),1.0_rk)
            basis = [(1.0_rk-u)**2,2.0_rk*u*(1.0_rk-u),u**2]*weights
            basis = basis/sum(basis)
            expected(point,:) = matmul(basis,controls)
        end do
        correct = all(shape(batch)==[3,2])
        if (correct) correct = maxval(abs(batch-expected))<1.0e-13_rk
        empty = curve%evaluate([real(rk) ::])
        rejected = unset%evaluate([0.2_rk])
        correct = correct .and. all(shape(empty)==[0,2]) .and. all(shape(rejected)==[0,0])
        rejected = curve%evaluate(inputs)
        correct = correct .and. all(shape(rejected)==[0,0]) .and. curve%err%ok .and. curve%sample_count()==5
        correct = correct .and. maxval(abs(curve%samples()-cached))<tiny(1.0_rk) .and. &
            maxval(abs(curve%parameters()-parameters))<tiny(1.0_rk) .and. all(curve%sample_cells()==display)
        call ut%test(ti)%check(name="curve batched evaluate accepts strides and preserves caches", &
            res=correct,expected=.true.,msg="Batch evaluation changed caches, wrapping, or empty/invalid shapes.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_batched_evaluate_accepts

    subroutine check_geometry_basis_derivatives(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk), parameter :: controls(3,2) = reshape([0.0_rk,0.4_rk,1.0_rk,0.0_rk,0.7_rk,0.2_rk],[3,2])
        real(rk), parameter :: u = 0.37_rk, step = 1.0e-4_rk
        real(rk), allocatable :: points(:,:), basis(:), first(:), second(:)
        logical :: correct
        integer :: model

        correct = .true.
        do model = 1, 3
            select case (model)
            case (1)
                call curve%define(points=controls)
            case (2)
                call curve%define(points=controls,weights=[1.0_rk,2.0_rk,0.7_rk])
            case default
                call curve%define(points=controls,weights=[1.0_rk,1.0_rk+8.0_rk*epsilon(1.0_rk),1.0_rk])
            end select
            points = curve%evaluate([u-step,u,u+step])
            call curve%basis(u,basis)
            call curve%derivative(u,first)
            call curve%derivative2(u,second)
            correct = correct .and. curve%err%ok .and. maxval(abs(points(2,:)-matmul(basis,controls)))<1.0e-13_rk
            correct = correct .and. maxval(abs((points(3,:)-points(1,:))/(2.0_rk*step)- &
                matmul(first,controls)))<2.0e-7_rk
            correct = correct .and. maxval(abs((points(3,:)-2.0_rk*points(2,:)+points(1,:))/step**2- &
                matmul(second,controls)))<2.0e-6_rk
            if (model==3) correct = correct .and. curve%is_rational()
        end do
        call ut%test(ti)%check(name="Geometry and basis derivatives agree with central differences", &
            res=correct,expected=.true.,msg="Unified evaluation changed basis derivatives or uniform-weight classification.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_geometry_basis_derivatives

    subroutine check_curve_basis_weights(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: knots(6) = [0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        integer, parameter :: selected(4) = [3,1,3,0]
        real(rk), parameter :: polynomial(4) = [0.09_rk,0.49_rk,0.09_rk,0.0_rk]
        real(rk), parameter :: derivative(4) = [0.6_rk,-1.4_rk,0.6_rk,0.0_rk]
        real(rk), allocatable :: values(:), first(:), values_only(:)
        real(rk) :: weights(4), expected(4), expected_first(4), weight_scale
        logical :: correct
        integer :: gauge

        correct = .true.
        do gauge = 1, 2
            weight_scale = 1.0e200_rk
            if (gauge==2) weight_scale = 1.0e-200_rk
            weights = [2.0_rk,1.0_rk,4.0_rk,3.0_rk]
            expected = polynomial*weights/1.03_rk
            expected_first = (derivative*weights-expected*2.2_rk)/1.03_rk
            call splines%curve_basis(0.3_rk, knots, 2, 3, tgc=values_only, wc=weight_scale*weights, elem=selected)
            call splines%curve_basis(0.3_rk, knots, 2, 3, tgc=values, dtgc=first, wc=weight_scale*weights, elem=selected)
            correct = correct .and. maxval(abs(values-expected))<1.0e-13_rk .and. &
                maxval(abs(values_only-expected))<1.0e-13_rk .and. maxval(abs(first-expected_first))<1.0e-13_rk
        end do
        weights = [3.0_rk,1.0_rk,3.0_rk,1.0_rk]
        expected = polynomial*weights/1.6_rk
        expected_first = (derivative*weights-expected*2.0_rk)/1.6_rk
        call splines%curve_basis(0.3_rk, knots, 2, 3, tgc=values_only, wc=[1.0_rk,2.0_rk,3.0_rk], elem=selected)
        call splines%curve_basis(0.3_rk, knots, 2, 3, tgc=values, dtgc=first, wc=[1.0_rk,2.0_rk,3.0_rk], elem=selected)
        correct = correct .and. maxval(abs(values-expected))<1.0e-13_rk .and. &
            maxval(abs(values_only-expected))<1.0e-13_rk .and. maxval(abs(first-expected_first))<1.0e-13_rk
        call ut%test(ti)%check(name="curve basis preserves local and global weights", &
            res=correct,expected=.true.,msg="Curve basis changed denominator support, selection, or weight scale.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_curve_basis_weights

    subroutine check_length_strict_policy_valid(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        type(diagnostic) :: err
        real(rk) :: length, strict_length, expected
        integer :: model
        logical :: correct

        correct = .true.
        do model = 1, 3
            select case (model)
            case (1)
                call curve%define(knots_u=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk], &
                    points=reshape([0.0_rk,1.0_rk,5.0_rk,5.0_rk],[4,1]))
            case (2)
                call curve%define(points=reshape([1.0_rk,0.0_rk],[2,1]))
            case default
                call curve%define(points=reshape([2.0_rk,2.0_rk],[2,1]))
            end select
            expected = merge(0.0_rk,1.0_rk,model==3)
            call curve%length(length)
            call curve%length(strict_length,strict=.true.,diagnostic=err)
            correct = correct .and. curve%err%ok .and. .not.err%ok .and. abs(length-expected)<1.0e-13_rk
            expected = merge(1.0_rk,0.0_rk,model==1)
            correct = correct .and. abs(strict_length-expected)<1.0e-13_rk
        end do
        call curve%define(knots_u=[0.0_rk,0.0_rk,1.0_rk,2.0_rk,2.0_rk], &
            points=reshape([0.0_rk,1.0e308_rk,0.0_rk],[3,1]))
        call curve%length(length,diagnostic=err)
        correct = correct .and. .not.err%ok .and. ieee_is_finite(length) .and. &
            length>0.0_rk
        call ut%test(ti)%check(name="curve length strict policy preserves valid partial measures", &
            res=correct,expected=.true.,msg="Zero or inverted tangents changed default measures or strict partial results.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_length_strict_policy_valid

    subroutine check_length_caller_bypass_sticky(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve, unset
        type(diagnostic) :: err
        real(rk), allocatable :: cached(:,:), parameters(:), rejected(:)
        integer, allocatable :: display(:,:)
        real(rk) :: length, reference
        logical :: correct

        call unset%length(length,diagnostic=err)
        correct = .not.err%ok .and. unset%err%ok .and. length==0.0_rk
        call curve%define(points=reshape([0.0_rk,1.0_rk],[2,1]),weights=[1.0_rk,2.0_rk])
        call curve%sample(counts=7)
        cached = curve%samples()
        parameters = curve%parameters()
        display = curve%sample_cells()
        call curve%length(reference,quadrature_order=16,diagnostic=err)
        call curve%length(length,quadrature_order=0,diagnostic=err)
        correct = correct .and. .not.err%ok .and. curve%err%ok .and. length==0.0_rk
        call curve%basis(ieee_value(0.0_rk,ieee_quiet_nan),rejected)
        call curve%length(length,quadrature_order=16,strict=.true.,diagnostic=err)
        correct = correct .and. .not.curve%err%ok .and. err%ok .and. abs(length-reference)<1.0e-13_rk
        call curve%length(length)
        correct = correct .and. .not.curve%err%ok .and. length==0.0_rk
        call curve%err%reset()
        correct = correct .and. curve%sample_count()==7 .and. all(curve%samples()==cached) .and. &
            all(curve%parameters()==parameters) .and. all(curve%sample_cells()==display)
        call curve%define(knots_u=[1.0_rk,1.0_rk,nearest(1.0_rk,1.0_rk),nearest(1.0_rk,1.0_rk)], &
            points=reshape([0.0_rk,1.0_rk],[2,1]))
        call curve%length(length,diagnostic=err)
        correct = correct .and. .not.err%ok .and. curve%err%ok .and. length==0.0_rk
        call ut%test(ti)%check(name="Length diagnostics preserve errors and caches", &
            res=correct,expected=.true.,msg="Length validation or private errors changed shared diagnostics or sampled geometry.", &
            group="core_curve")
        ti = ti+1
    end subroutine check_length_caller_bypass_sticky

    subroutine check_rational_endpoint_jets_use(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk) :: knots(5), weights(3), controls(3,1), expected(3), u, gauge, factor
        real(rk), allocatable :: values(:), first(:), second(:), higher(:)
        integer :: model, endpoint, scale_, order, active
        logical :: correct

        correct = .true.
        do model = 1, 2
            knots = [0.0_rk,0.0_rk,1.0_rk,1.0_rk,2.0_rk]
            weights = [1.0_rk,2.0_rk,9.0_rk]
            controls(:,1) = [0.0_rk,1.0_rk,100.0_rk]
            if (model==2) then
                knots = [-1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk]
                weights = [9.0_rk,1.0_rk,2.0_rk]
                controls(:,1) = [-100.0_rk,0.0_rk,1.0_rk]
            end if
            do scale_ = 1, 2
                gauge = 1.0e-200_rk
                if (scale_==2) gauge = 1.0e200_rk
                call curve%define(knots,controls,gauge*weights)
                do endpoint = 0, 1
                    u = real(endpoint,rk)
                    call curve%derivative2(u,second,first,values)
                    expected = 0.0_rk
                    expected(model:model+1) = [(1.0_rk-u)/(1.0_rk+u),2.0_rk*u/(1.0_rk+u)]
                    correct = correct .and. maxval(abs(values-expected))<1.0e-13_rk .and. &
                        abs(sum(curve%evaluate(u))-u)<1.0e-13_rk
                    do order = 1, 4
                        factor = real(product([(active,active=1,order)]),rk)*2.0_rk*(-1.0_rk)**(order+1)/(1.0_rk+u)**(order+1)
                        expected(model:model+1) = [-factor,factor]
                        call curve%derivative_order(parameters=u,order=order,Dgc=higher)
                        correct = correct .and. maxval(abs(higher-expected))<1.0e-12_rk
                        if (order==1) correct = correct .and. maxval(abs(first-expected))<1.0e-13_rk
                        if (order==2) correct = correct .and. maxval(abs(second-expected))<1.0e-13_rk
                    end do
                end do
            end do
        end do
        call ut%test(ti)%check(name="Rational endpoint derivatives use interior knot traces", &
            res=correct.and.curve%err%ok,expected=.true.,group="core_curve")
        ti = ti+1
    end subroutine check_rational_endpoint_jets_use

    subroutine check_refinement_endpoint_geometry(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve, unset
        real(rk), allocatable :: points(:,:), controls(:,:), Bs(:,:), weights(:), cached(:,:)
        integer, allocatable :: removed(:)
        logical :: correct

        controls = reshape([0.0_rk,1.0_rk],[2,1])
        call curve%define([-1.0_rk,0.0_rk,1.0_rk,2.0_rk],controls,[1.0_rk,2.0_rk])
        points = curve%evaluate([0.0_rk,0.37_rk,1.0_rk])
        call curve%insert_knots([0.0_rk,1.0_rk],[1,1],scalar_map=Bs)
        correct = curve%err%ok .and. maxval(abs(curve%evaluate([0.0_rk,0.37_rk,1.0_rk])-points))<1.0e-13_rk
        correct = correct .and. maxval(abs(matmul(Bs,controls)-curve%control_points()))<1.0e-13_rk
        controls(:,1) = [0.0_rk,1.0e100_rk]
        call curve%define(points=controls,weights=[1.0e-300_rk,2.0e-300_rk])
        call curve%insert_knots([1.0e-100_rk],[1],scalar_map=Bs)
        correct = correct .and. curve%err%ok .and. abs(Bs(2,2)/2.0e-100_rk-1.0_rk)<1.0e-13_rk .and. &
            abs(curve%control_points(2,1)-2.0_rk)<1.0e-13_rk
        points = matmul(Bs,controls)
        correct = correct .and. abs(points(2,1)-2.0_rk)<1.0e-13_rk
        call curve%define(knots_u=[0.0_rk,0.5_rk,1.0_rk],points=reshape([2.0_rk,5.0_rk],[2,1]),weights=[3.0_rk,7.0_rk])
        call curve%sample(counts=3)
        cached = curve%samples()
        weights = curve%stored_weights()
        call curve%insert_knots([0.25_rk],[0])
        call curve%elevate_degree(0)
        correct = correct .and. all(curve%stored_weights()==weights) .and. all(curve%samples()==cached)
        call curve%insert_knots([0.25_rk],[1])
        controls = curve%control_points()
        call curve%remove_knots([0.25_rk,2.0_rk],[1,1],removed)
        correct = correct .and. .not.curve%err%ok .and. all(removed==0)
        call curve%err%reset()
        correct = correct .and. all(curve%control_points()==controls)
        call curve%remove_knots([0.25_rk],[1],removed)
        call curve%elevate_degree(1,scalar_map=Bs)
        correct = correct .and. curve%err%ok .and. all(removed==1) .and. &
            maxval(abs(curve%evaluate([0.0_rk,0.5_rk,1.0_rk])-cached))<1.0e-13_rk
        call curve%define(points=reshape([0.0_rk,1.0_rk],[2,1]))
        call curve%insert_knots([1.0e-16_rk],[1])
        call curve%remove_knots([1.0e-16_rk],[1],removed)
        points = curve%evaluate([0.37_rk])
        correct = correct .and. curve%err%ok .and. all(removed==1) .and. curve%control_count()==2 .and. &
            abs(points(1,1)-0.37_rk)<1.0e-13_rk
        call unset%remove_knots([0.25_rk],[1],removed)
        correct = correct .and. .not.unset%err%ok .and. all(removed==0)
        call ut%test(ti)%check(name="Refinement preserves endpoints, weights and transfer maps", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti+1
    end subroutine check_refinement_endpoint_geometry

    subroutine check_spline_clears_derived_caches(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: geometry
        real(rk), parameter :: controls(2,1)=reshape([0.0_rk,1.0_rk],[2,1])
        real(rk), allocatable :: points(:,:), parameters(:), Bs(:,:), weights(:)
        logical :: correct
        integer :: i

        call geometry%define(points=controls)
        call geometry%sample(counts=3)
        points=geometry%samples()
        parameters=geometry%parameters()
        call geometry%define(points=controls,weights=[-1.0_rk,1.0_rk])
        correct=.not.geometry%err%ok
        call geometry%err%reset()
        correct=correct .and. all(geometry%samples()==points) .and. size(geometry%elements())>0 .and. &
            size(geometry%control_cells())>0 .and. size(geometry%sample_cells())>0
        call geometry%define(points=controls+10.0_rk)
        correct=correct .and. geometry%sample_count()==0 .and. size(geometry%samples())==0 .and. &
            size(geometry%elements())==2 .and. size(geometry%control_cells())==2 .and. &
            size(geometry%sample_cells())==0 .and. all(geometry%parameters()==parameters)
        call geometry%sample()
        correct=correct .and. maxval(abs(geometry%samples()-points-10.0_rk))<1.0e-13_rk
        call geometry%elevate_degree(1)
        correct=correct .and. geometry%degree()==2 .and. size(geometry%elements())==3 .and. &
            size(geometry%samples())==0
        call geometry%sample()
        call geometry%define(breaks_u=[0.0_rk,1.0_rk],degree=1,continuity_u=[-1,-1])
        correct=correct .and. geometry%err%ok .and. size(geometry%samples())==0 .and. &
            size(geometry%elements())==2 .and. size(geometry%control_cells())==0 .and. &
            size(geometry%sample_cells())==0 .and. all(geometry%parameters()==parameters)
        weights=[(0.1_rk*real(i,rk),i=1,2)]
        call geometry%define(points=controls+0.1_rk,weights=weights)
        call geometry%sample(counts=3)
        points=geometry%samples()
        call geometry%insert_knots([0.25_rk],[0],scalar_map=Bs)
        call geometry%elevate_degree(0)
        correct=correct .and. geometry%err%ok .and. all(geometry%control_points()==controls+0.1_rk) .and. &
            all(geometry%stored_weights()==weights) .and. all(geometry%samples()==points) .and. size(geometry%elements())>0 &
            .and. all(matmul(Bs,controls)==controls)
        call ut%test(ti)%check(name="Only valid spline replacements clear derived caches", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_spline_clears_derived_caches

    subroutine check_interval_extraction_rational(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, part, left, right
        real(rk), parameter :: parameters(6)=[0.1_rk,0.3_rk,0.49_rk,0.5_rk,0.7_rk,0.9_rk]
        real(rk), allocatable :: first(:), second(:), part_first(:), part_second(:)
        logical :: correct

        call source%define(knots_u=[-2.0_rk,-1.0_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk,1.0_rk,2.0_rk,3.0_rk], &
            points=reshape([0.0_rk,1.0_rk,2.0_rk,10.0_rk,11.0_rk,12.0_rk, &
                -1.0_rk,3.0_rk,4.0_rk,-3.0_rk,1.0_rk,8.0_rk],[6,2]), &
            weights=[1.0_rk,0.7_rk,2.0_rk,3.0_rk,0.8_rk,1.0_rk],degree=2)
        part=source%restrict(0.1_rk,0.9_rk)
        correct=part%err%ok .and. part%degree()==2 .and. .not.part%parameter_wrapping()
        if (correct) then
            correct=maxval(abs(part%evaluate(parameters)-source%evaluate(parameters)))<1.0e-11_rk
            call source%derivative2(parameters=0.3_rk,d2Tgc=second,dTgc=first)
            call part%derivative2(parameters=0.3_rk,d2Tgc=part_second,dTgc=part_first)
            correct=correct .and. maxval(abs(matmul(transpose(source%control_points()),first) &
                -matmul(transpose(part%control_points()),part_first)))<1.0e-11_rk .and. &
                maxval(abs(matmul(transpose(source%control_points()),second) &
                -matmul(transpose(part%control_points()),part_second)))<1.0e-10_rk
        end if
        call source%split(0.5_rk,left,right)
        if (left%err%ok .and. right%err%ok) then
            correct=correct .and. maxval(abs(left%evaluate(0.5_rk)-[2.0_rk,4.0_rk]))<1.0e-13_rk .and. &
                maxval(abs(right%evaluate(0.5_rk)-[10.0_rk,-3.0_rk]))<1.0e-13_rk
        else
            correct=.false.
        end if
        call source%define(knots_u=[0.0_rk,0.5_rk,1.0_rk],points=reshape([2.0_rk,5.0_rk],[2,1]),weights=[3.0_rk,7.0_rk])
        part=source%restrict(0.2_rk,0.8_rk)
        call part%split(0.5_rk,left,right)
        if (left%err%ok .and. right%err%ok) then
            correct=correct .and. part%degree()==0 .and. all(part%knots()==[0.2_rk,0.5_rk,0.8_rk]) &
                .and. maxval(abs(left%evaluate([0.2_rk,0.5_rk])-2.0_rk))<1.0e-13_rk &
                .and. maxval(abs(right%evaluate([0.5_rk,0.8_rk])-5.0_rk))<1.0e-13_rk
        else
            correct=.false.
        end if
        call ut%test(ti)%check(name="Restriction retains rational derivatives and both break traces", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_interval_extraction_rational

    subroutine check_restriction_cuts_periodic_data(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, part
        real(rk), parameter :: parameters(5)=[0.2_rk,0.4_rk,1.3_rk,3.2_rk,3.8_rk]
        real(rk), allocatable :: points(:,:), cached(:,:), grid(:)
        logical :: correct

        call source%define(periodic_knot, periodic_Xc, periodic_Wc*1.0e-200_rk, degree=2, wrap_parameters=.true.)
        call source%sample(parameters=parameters)
        cached=source%samples()
        grid=source%parameters()
        points=source%evaluate(parameters)
        part=source%restrict(parameters(1),parameters(5))
        correct=part%err%ok .and. source%err%ok .and. .not.part%parameter_wrapping()
        if (correct) correct=maxval(abs(part%evaluate(parameters)-points))<1.0e-12_rk .and. &
            size(part%samples())==0 .and. size(part%elements())>0
        correct=correct .and. all(source%samples()==cached) .and. all(source%parameters()==grid)
        call source%define(knots_u=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],points=reshape([0.0_rk,1.0_rk],[2,1]), &
            wrap_parameters=.true.)
        part=source%restrict(0.2_rk,1.0_rk)
        if (part%err%ok) then
            correct=correct .and. maxval(abs(part%evaluate(1.0_rk)-1.0_rk))<1.0e-13_rk .and. &
                all(source%evaluate(1.0_rk)==0.0_rk)
        else
            correct=.false.
        end if
        call ut%test(ti)%check(name="Periodic restriction leaves source caches unchanged", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_restriction_cuts_periodic_data

    subroutine check_restriction_split_fail(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, missing, part, left, right
        real(rk), allocatable :: cached(:,:), grid(:)
        real(rk) :: subnormal
        logical :: correct

        call source%define(points=reshape([0.0_rk,1.0_rk],[2,1]))
        call source%sample(counts=3)
        cached=source%samples()
        grid=source%parameters()
        part=source%restrict(0.8_rk,0.2_rk)
        correct=.not.part%err%ok
        part=source%restrict(-0.1_rk,0.5_rk)
        correct=correct .and. .not.part%err%ok
        part=source%restrict(0.0_rk,ieee_value(0.0_rk,ieee_quiet_nan))
        correct=correct .and. .not.part%err%ok
        call source%split(0.0_rk,left,right)
        correct=correct .and. .not.left%err%ok .and. .not.right%err%ok
        call left%err%reset()
        call right%err%reset()
        correct=correct .and. size(left%control_points())==0 .and. size(right%control_points())==0
        part=missing%restrict(0.0_rk,1.0_rk)
        call missing%split(0.5_rk,left,right)
        correct=correct .and. .not.part%err%ok .and. .not.left%err%ok .and. .not.right%err%ok
        call source%err%set(code=100,severity=1,category="regression",message="Source diagnostic", &
            location="curve split test",suggestion="Preserve this diagnostic.")
        part=source%restrict(0.2_rk,0.8_rk)
        call source%split(0.5_rk,left,right)
        correct=correct .and. .not.source%err%ok .and. .not.part%err%ok .and. .not.left%err%ok .and. .not.right%err%ok
        call source%err%reset()
        correct=correct .and. all(source%samples()==cached) .and. all(source%parameters()==grid)
        subnormal=nearest(0.0_rk,1.0_rk)
        call source%define(points=reshape([subnormal,0.0_rk],[2,1]),weights=[subnormal,huge(1.0_rk)])
        call source%split(0.5_rk,left,right)
        correct=correct .and. source%err%ok .and. .not.left%err%ok .and. .not.right%err%ok
        call left%err%reset()
        call right%err%reset()
        correct=correct .and. size(left%control_points())==0 .and. size(right%control_points())==0
        call ut%test(ti)%check(name="Failed restriction and split preserve geometry and diagnostics", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_restriction_split_fail

    subroutine check_reversal_complete_knots(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, reversed, restored
        real(rk), parameter :: parameters(4)=[0.1_rk,0.3_rk,0.7_rk,0.9_rk]
        real(rk), allocatable :: original(:), reflected(:), controls(:,:), weights(:)
        integer :: k
        logical :: correct

        controls=reshape([0.0_rk,1.0_rk,2.0_rk,10.0_rk,11.0_rk,12.0_rk, &
            -1.0_rk,3.0_rk,4.0_rk,-3.0_rk,1.0_rk,8.0_rk],[6,2])
        weights=[1.0_rk,0.7_rk,2.0_rk,3.0_rk,0.8_rk,1.0_rk]
        call source%define(knots_u=[-4.0_rk,-2.0_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk,1.0_rk,2.0_rk,3.0_rk], &
            points=controls,weights=weights,degree=2)
        reversed=source%reverse()
        restored=reversed%reverse()
        correct=reversed%err%ok .and. restored%err%ok
        if (correct) then
            correct=all(reversed%control_points()==controls(6:1:-1,:)) .and. all(reversed%stored_weights()==weights(6:1:-1)) &
                .and. all(reversed%knots()==[-2.0_rk,-1.0_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk,1.0_rk,3.0_rk,5.0_rk]) &
                .and. all(restored%control_points()==controls) .and. all(restored%stored_weights()==weights) &
                .and. maxval(abs(reversed%evaluate(parameters)-source%evaluate(1.0_rk-parameters)))<1.0e-12_rk &
                .and. maxval(abs(reversed%evaluate(0.5_rk)-[2.0_rk,4.0_rk]))<1.0e-13_rk
            do k=1,4
                call source%derivative_order(0.7_rk,k,original)
                call reversed%derivative_order(0.3_rk,k,reflected)
                correct=correct .and. maxval(abs(reflected-(-1.0_rk)**k*original(6:1:-1))) &
                    <1.0e-10_rk*max(1.0_rk,maxval(abs(original)))
            end do
        end if
        call source%define(knots_u=[0.0_rk,0.5_rk,1.0_rk],points=reshape([2.0_rk,5.0_rk],[2,1]),degree=0)
        reversed=source%reverse()
        correct=correct .and. reversed%err%ok
        if (reversed%err%ok) correct=correct .and. all(reversed%evaluate(0.5_rk)==2.0_rk)
        call source%define(knots_u=[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk], &
            points=reshape([1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk, &
                0.0_rk,1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk],[6,2]), &
            weights=[1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk],degree=2,wrap_parameters=.true.)
        reversed=source%reverse()
        correct=correct .and. reversed%err%ok
        if (reversed%err%ok) correct=correct .and. reversed%parameter_wrapping() &
            .and. all(reversed%dof_map()==[1,2,3,4,1,2]) &
            .and. maxval(abs(reversed%evaluate([0.0_rk,0.7_rk,4.0_rk])-source%evaluate([4.0_rk,3.3_rk,0.0_rk])))<1.0e-12_rk
        call ut%test(ti)%check(name="Reversal preserves knots, rational jets and periodic topology", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
        restored=source%reparameterize(axes=[1])
        correct=restored%is_valid()
        if (correct) correct=all(restored%control_points()==source%control_points()) .and. all(restored%knots()==source%knots())
        restored=source%reparameterize(axes=[-1])
        correct=correct .and. restored%is_valid()
        if (restored%err%ok) correct=correct .and. restored%parameter_wrapping() .and. &
            all(restored%knots()==reversed%knots()) .and. all(restored%stored_weights()==reversed%stored_weights()) .and. &
            all(restored%control_points()==reversed%control_points())
        restored=source%reparameterize(axes=[integer ::])
        correct=correct .and. .not.restored%is_valid() .and. .not.restored%err%ok
        restored=source%reparameterize(axes=[not(huge(0))])
        correct=correct .and. .not.restored%err%ok .and. source%is_valid()
        ! Reflecting this discontinuity about zero must retain its exact dyadic location.
        call source%define(knots_u=[-1.0_rk,-1.0_rk,2.0_rk**(-56),2.0_rk**(-56),1.0_rk,1.0_rk],degree=1, &
            points=reshape([1.0_rk,2.0_rk,7.0_rk,8.0_rk],[4,1]))
        restored=source%reparameterize(axes=[-1])
        correct=correct .and. restored%is_valid()
        if (restored%err%ok) correct=correct .and. &
            all(restored%knots()==[-1.0_rk,-1.0_rk,-2.0_rk**(-56),-2.0_rk**(-56),1.0_rk,1.0_rk]) .and. &
            all(restored%evaluate(-2.0_rk**(-56),side=-1)==7.0_rk) .and. all(restored%evaluate(-2.0_rk**(-56),side=1)==2.0_rk)
        call ut%test(ti)%check(name="Signed axes preserve periodic reversal and exact breaks", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_reversal_complete_knots

    subroutine check_affine_domain_mapping_exterior(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, mapped
        real(rk), allocatable :: original(:), transformed(:), cached(:,:), grid(:), controls(:,:), weights(:)
        integer :: k
        logical :: correct

        controls=reshape([0.0_rk,1.0_rk,2.0_rk,4.0_rk,0.0_rk,3.0_rk,-1.0_rk,2.0_rk],[4,2])
        weights=[1.0_rk,0.7_rk,2.0_rk,3.0_rk]
        call source%define(knots_u=[-2.0_rk,-1.0_rk,0.0_rk,0.5_rk,1.0_rk,2.0_rk,3.0_rk], &
            points=controls,weights=weights,degree=2,wrap_parameters=.true.)
        call source%sample(counts=7)
        cached=source%samples()
        grid=source%parameters()
        mapped=source%reparameterize(2.0_rk,6.0_rk)
        correct=mapped%err%ok .and. source%err%ok
        if (correct) then
            correct=all(mapped%knots()==[-6.0_rk,-2.0_rk,2.0_rk,4.0_rk,6.0_rk,10.0_rk,14.0_rk]) &
                .and. all(mapped%control_points()==controls) .and. all(mapped%stored_weights()==weights) &
                .and. mapped%parameter_wrapping() .and. mapped%degree()==2 &
                .and. size(mapped%samples())==0 .and. size(mapped%elements())>0 &
                .and. maxval(abs(mapped%evaluate([2.0_rk,3.0_rk,5.0_rk,6.0_rk,7.0_rk]) &
                -source%evaluate([0.0_rk,0.25_rk,0.75_rk,1.0_rk,1.25_rk])))<1.0e-12_rk
            do k=1,4
                call source%derivative_order(0.3_rk,k,original)
                call mapped%derivative_order(3.2_rk,k,transformed)
                correct=correct .and. maxval(abs(transformed-original/4.0_rk**k)) &
                    <1.0e-11_rk*max(1.0_rk,maxval(abs(original)))
            end do
            call mapped%set_control_points(99.0_rk,index=1,coordinate=1)
            correct=correct .and. all(source%control_points()==controls)
        end if
        correct=correct .and. all(source%samples()==cached) .and. all(source%parameters()==grid)
        call source%define(points=reshape([0.0_rk,1.0_rk],[2,1]))
        call source%to_nurbs(reshape([-huge(1.0_rk),0.0_rk,huge(1.0_rk)],[3,1]))
        correct=correct .and. source%err%ok
        if (source%err%ok) correct=correct .and. all(source%parameters()==[0.0_rk,0.5_rk,1.0_rk]) &
            .and. maxval(abs(source%samples()-reshape([0.0_rk,0.5_rk,1.0_rk],[3,1])))<1.0e-14_rk
        call ut%test(ti)%check(name="Affine mapping preserves exterior knots and derivative scaling", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_affine_domain_mapping_exterior

    subroutine check_parameter_mapping_rejects(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, missing, result, reversed
        real(rk), allocatable :: cached(:,:), grid(:)
        real(rk) :: weights(3), nan
        logical :: correct

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        weights=[1.0_rk+20.0_rk*epsilon(1.0_rk),1.0_rk,1.0_rk+40.0_rk*epsilon(1.0_rk)]
        call source%define(points=reshape([0.0_rk,1.0_rk,0.0_rk],[3,1]),weights=weights)
        call source%sample(counts=3)
        cached=source%samples()
        grid=source%parameters()
        reversed=source%reverse()
        correct=source%is_rational() .and. reversed%is_rational() .and. reversed%err%ok
        if (reversed%err%ok) correct=correct .and. all(reversed%stored_weights()==weights(3:1:-1)) &
            .and. maxval(abs(reversed%evaluate([0.2_rk,0.8_rk])-source%evaluate([0.8_rk,0.2_rk])))<1.0e-14_rk
        result=source%reparameterize(2.0_rk,2.0_rk)
        correct=correct .and. .not.result%err%ok
        result=source%reparameterize(2.0_rk,1.0_rk)
        correct=correct .and. .not.result%err%ok
        result=source%reparameterize(0.0_rk,nan)
        correct=correct .and. .not.result%err%ok
        result=missing%reverse()
        correct=correct .and. .not.result%err%ok
        result=missing%reparameterize(0.0_rk,1.0_rk)
        correct=correct .and. .not.result%err%ok
        call source%err%set(code=100,severity=1,category="regression",message="Source diagnostic", &
            location="curve parameter mapping test",suggestion="Preserve this diagnostic.")
        result=source%reverse()
        reversed=source%reparameterize(0.0_rk,2.0_rk)
        correct=correct .and. .not.result%err%ok .and. .not.reversed%err%ok .and. .not.source%err%ok
        call source%err%reset()
        correct=correct .and. all(source%samples()==cached) .and. all(source%parameters()==grid)
        call source%to_nurbs(reshape([0.0_rk,nan,1.0_rk],[3,1]))
        correct=correct .and. .not.source%err%ok
        call source%err%reset()
        correct=correct .and. all(source%samples()==cached) .and. all(source%parameters()==grid)
        call source%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,nearest(0.5_rk,1.0_rk),1.0_rk,1.0_rk,1.0_rk], &
            points=reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk],[5,1]),degree=2)
        result=source%reparameterize(1.0_rk,2.0_rk)
        correct=correct .and. .not.result%err%ok
        call result%err%reset()
        correct=correct .and. size(result%control_points())==0 .and. source%err%ok
        call ut%test(ti)%check(name="Invalid and collapsed parameter intervals are rejected", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_parameter_mapping_rejects

    subroutine check_projection_covers_narrow_spans(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        type(diagnostic) :: status
        real(rk) :: parameter, point(1), target(1), cold_parameter
        logical :: correct

        call curve%define(knots_u=[0.0_rk,0.45_rk,0.46_rk,1.0_rk],points=reshape([10.0_rk,0.0_rk,20.0_rk],[3,1]),degree=0)
        call curve%closest_point([0.0_rk],1.0e-12_rk,20,parameter,point,diagnostic=status)
        correct=status%ok .and. parameter>=0.45_rk .and. parameter<0.46_rk .and. all(point==0.0_rk)
        call curve%define(knots_u=[-1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,2.0_rk], &
            points=reshape([0.0_rk,2.0_rk,4.0_rk],[3,1]),weights=[1.0_rk,2.0_rk,0.7_rk],degree=2,wrap_parameters=.true.)
        target=curve%evaluate(0.37_rk)
        call curve%closest_point(target,1.0e-12_rk,40,parameter,point,diagnostic=status)
        cold_parameter=parameter
        correct=correct .and. status%ok .and. abs(parameter-0.37_rk)<1.0e-9_rk &
            .and. maxval(abs(point-target))<1.0e-10_rk
        call curve%set_weights([1.0_rk,2.0_rk,0.7_rk]*1.0e200_rk)
        call curve%closest_point(target,1.0e-12_rk,40,parameter,point,initial_parameters=0.35_rk,diagnostic=status)
        correct=correct .and. status%ok .and. abs(parameter-cold_parameter)<1.0e-9_rk &
            .and. maxval(abs(point-curve%evaluate(parameter)))<1.0e-13_rk
        call ut%test(ti)%check(name="Projection handles narrow spans and rational warm starts", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_projection_covers_narrow_spans

    subroutine check_projection_validates_shapes(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve, missing
        type(diagnostic) :: status
        real(rk), allocatable :: cached(:,:), grid(:)
        real(rk) :: parameter, point(1), wrong_shape(2), nan
        integer, allocatable :: display(:,:)
        logical :: correct

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call missing%closest_point([0.0_rk],0.0_rk,10,parameter,point,diagnostic=status)
        correct=.not.status%ok .and. parameter==0.0_rk .and. all(point==0.0_rk) .and. missing%err%ok
        call curve%define(points=reshape([0.0_rk,2.0_rk],[2,1]))
        call curve%sample(counts=5)
        cached=curve%samples()
        grid=curve%parameters()
        display=curve%sample_cells()
        call curve%closest_point([real(rk) ::],0.0_rk,10,parameter,point,diagnostic=status)
        correct=correct .and. status%get_code()==1305 .and. parameter==0.0_rk .and. all(point==0.0_rk)
        call curve%closest_point([0.3_rk],0.0_rk,10,parameter,wrong_shape,diagnostic=status)
        correct=correct .and. status%get_code()==1306 .and. all(wrong_shape==0.0_rk)
        call curve%closest_point([nan],0.0_rk,10,parameter,point,diagnostic=status)
        correct=correct .and. status%get_code()==1307 .and. status%has_error() .and. &
            status%get_category()=="analysis" .and. status%get_location()=="closest_point" .and. &
            status%get_message()=="The query contains a nonfinite coordinate." .and. &
            status%get_suggestion()=="Use only finite coordinates for the query point."
        call curve%closest_point([0.3_rk],-1.0_rk,10,parameter,point,diagnostic=status)
        correct=correct .and. status%get_code()==1308
        call curve%closest_point([0.3_rk],nan,10,parameter,point,diagnostic=status)
        correct=correct .and. status%get_code()==1308
        call curve%closest_point([0.3_rk],0.0_rk,-1,parameter,point,diagnostic=status)
        correct=correct .and. status%get_code()==1309
        call curve%closest_point([0.3_rk],0.0_rk,10,parameter,point,initial_parameters=1.1_rk,diagnostic=status)
        correct=correct .and. status%get_code()==1312
        call curve%closest_point([0.3_rk],1.0e-12_rk,0,parameter,point,diagnostic=status)
        correct=correct .and. status%get_code()==1316 .and. parameter>=0.0_rk .and. parameter<=1.0_rk &
            .and. all(point==curve%evaluate(parameter))
        call curve%err%set(code=100,severity=1,category="regression",location="curve projection test", &
            message="Source diagnostic",suggestion="Preserve this diagnostic.")
        call curve%closest_point([0.3_rk],1.0e-12_rk,20,parameter,point)
        correct=correct .and. .not.curve%err%ok .and. parameter==0.0_rk .and. all(point==0.0_rk)
        call curve%closest_point([0.3_rk],1.0e-12_rk,20,parameter,point,diagnostic=status)
        correct=correct .and. status%ok .and. .not.curve%err%ok .and. abs(parameter-0.15_rk)<1.0e-10_rk
        call curve%err%reset()
        correct=correct .and. all(curve%samples()==cached) .and. all(curve%parameters()==grid) &
            .and. all(curve%sample_cells()==display)
        call ut%test(ti)%check(name="Projection rejects invalid controls without cache changes", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_projection_validates_shapes

    subroutine check_nearest_searches_preserve(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        type(diagnostic) :: status
        real(rk) :: point(2), continuous(1), parameter, magnitude
        integer :: id, k
        logical :: correct

        correct=.true.
        do k=1,2
            magnitude=1.0e200_rk
            if (k==2) magnitude=1.0e-200_rk
            call curve%define(points=reshape([2.0_rk*magnitude,magnitude],[2,1]))
            call curve%sample(parameters=[0.0_rk,1.0_rk])
            call curve%nearest_sample([0.0_rk,99.0_rk],point,parameter,id)
            correct=correct .and. id==2 .and. parameter==1.0_rk &
                .and. point(1)==magnitude .and. point(2)==0.0_rk
        end do
        call curve%define(points=reshape([-1.0_rk,1.0_rk],[2,1]))
        call curve%sample(parameters=[0.0_rk,1.0_rk])
        call curve%nearest_sample([0.0_rk,99.0_rk],point,parameter,id)
        correct=correct .and. id==1 .and. parameter==0.0_rk .and. all(point==[-1.0_rk,0.0_rk])
        call curve%nearest_sample([ieee_value(0.0_rk,ieee_quiet_nan),0.0_rk],point,parameter,id)
        correct=correct .and. id==0 .and. parameter==0.0_rk .and. all(point==0.0_rk) .and. curve%err%ok
        call curve%define(knots_u=[0.0_rk,0.3_rk,0.6_rk,1.0_rk], &
            points=reshape([2.0e-300_rk,1.0e-300_rk,1.0_rk],[3,1]),degree=0)
        call curve%closest_point([0.0_rk],1.0e-12_rk,20,parameter,continuous,diagnostic=status)
        correct=correct .and. status%ok .and. parameter>=0.3_rk .and. parameter<0.6_rk &
            .and. all(continuous==1.0e-300_rk)
        call curve%define(points=reshape([1.0e-300_rk,1.0e-300_rk],[2,1]))
        call curve%closest_point([1.0e300_rk],1.0e-12_rk,20,parameter,continuous,diagnostic=status)
        correct=correct .and. status%ok .and. all(continuous==1.0e-300_rk)
        call curve%define(knots_u=[1.0_rk,1.0_rk,1.5_rk,1.5_rk,2.0_rk,2.0_rk], &
            points=reshape([10.0_rk,0.0_rk,100.0_rk,100.0_rk],[4,1]),degree=1)
        call curve%closest_point([0.0_rk],1.0e-12_rk,20,parameter,continuous,diagnostic=status)
        correct=correct .and. status%ok .and. parameter>=1.0_rk .and. parameter<1.5_rk &
            .and. maxval(abs(continuous))<1.0e-10_rk &
            .and. maxval(abs(continuous-curve%evaluate(parameter)))<1.0e-12_rk
        call curve%define(knots_u=[0.0_rk,0.0_rk,0.45_rk,0.45_rk,0.46_rk,0.46_rk,1.0_rk,1.0_rk], &
            points=reshape([10.0_rk,20.0_rk,0.0_rk,1.0e-300_rk,1.0_rk,2.0_rk],[6,1]),degree=1)
        call curve%closest_point([0.37e-300_rk],1.0e-12_rk,30,parameter,continuous,diagnostic=status)
        correct=correct .and. status%ok .and. abs(parameter-0.4537_rk)<1.0e-10_rk &
            .and. maxval(abs(continuous-0.37e-300_rk))/1.0e-300_rk<1.0e-10_rk
        call curve%define(points=reshape([1.0e-300_rk,1.0e300_rk],[2,1]))
        call curve%closest_point([1.0e-300_rk],1.0e-12_rk,20,parameter,continuous,initial_parameters=0.0_rk,diagnostic=status)
        correct=correct .and. status%ok .and. parameter==0.0_rk .and. all(continuous==1.0e-300_rk)
        call curve%define(knots_u=[1.0e16_rk,1.0e16_rk,1.0e16_rk+4,1.0e16_rk+4], &
            points=reshape([0.0_rk,1.0_rk],[2,1]),degree=1)
        call curve%closest_point([0.25_rk],1.0e-12_rk,20,parameter,continuous,diagnostic=status)
        correct=correct .and. .not.status%ok .and. all(continuous==curve%evaluate(parameter))
        call ut%test(ti)%check(name="Nearest searches retain scale and one-sided traces", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_nearest_searches_preserve

    subroutine check_knot_removal_bounds_rational(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, coarse
        real(rk), parameter :: delta=0.125_rk, knots(5)=[0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(3,2), weights(3), gauge, shift, bound, observed
        real(rk), allocatable :: parameters(:), points(:,:), cached(:,:)
        integer, allocatable :: removed(:)
        integer :: model, translated
        logical :: correct

        parameters=cad_grid%linspace(0.0_rk,1.0_rk,101)
        correct=.true.
        do model=1,5
            gauge=1.0_rk
            if(model==2) gauge=1.0e-200_rk
            if(model==3) gauge=1.0e200_rk
            weights=gauge*[1.0_rk,2.0_rk,1.0_rk]
            if(model==5) then
                gauge=tiny(gauge)/32
                weights=[gauge,nearest(gauge,1.0_rk),gauge]
            end if
            if(model==4) weights=[1.0_rk,1.0_rk+48.0_rk*epsilon(1.0_rk),1.0_rk]
            do translated=0,1
                shift=1024.0_rk*real(translated,rk)
                controls(:,1)=shift+[0.0_rk,delta,0.0_rk]
                controls(:,2)=-shift
                call source%define(knots_u=knots,points=controls,weights=weights,degree=1)
                call source%sample(counts=5)
                points=source%evaluate(parameters)
                cached=source%samples()
                coarse=source
                call coarse%remove_knots([0.5_rk],[1],removed,error_bound=bound)
                correct=correct .and. coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk &
                    .and. all(coarse%samples()==cached)
                call coarse%remove_knots([0.5_rk],[1],removed,tolerance=0.5_rk*delta,error_bound=bound)
                correct=correct .and. coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk &
                    .and. all(coarse%control_points()==controls) .and. all(coarse%samples()==cached)
                call coarse%remove_knots([0.5_rk],[1],removed,tolerance=4.0_rk*delta,error_bound=bound)
                correct=correct .and. coarse%err%ok .and. all(removed==1) .and. coarse%control_count()==2
                if(coarse%err%ok .and. coarse%control_count()==2) then
                    observed=maxval(sqrt(sum((points-coarse%evaluate(parameters))**2,dim=2)))
                    correct=correct .and. abs(observed-delta)<1.0e-11_rk .and. observed<=bound+1.0e-11_rk &
                        .and. bound<=4.0_rk*delta .and. size(coarse%samples())==0
                end if
                correct=correct .and. source%err%ok .and. all(source%samples()==cached)
            end do
        end do
        call ut%test(ti)%check(name="Knot removal bounds error across weight gauges and translations", &
            res=correct,expected=.true., &
            msg="A rational kink has exact maximum error delta, including a rational-to-polynomial candidate.", &
            group="core_curve")
        ti = ti + 1
    end subroutine check_knot_removal_bounds_rational

    subroutine check_removal_reports_enforces_call(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, coarse
        real(rk), parameter :: delta=0.125_rk
        real(rk), parameter :: knots(8)=[0.0_rk,0.0_rk,0.25_rk,0.5_rk,0.5_rk,0.75_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: parameters(:), points(:,:)
        real(rk) :: bound, observed
        integer, allocatable :: removed(:)
        logical :: correct

        call source%define(knots_u=knots,points=reshape([0.0_rk,delta,0.0_rk,0.0_rk,delta/8.0_rk,0.0_rk],[6,1]), &
            weights=[1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk],degree=1)
        parameters=cad_grid%linspace(0.0_rk,1.0_rk,101)
        points=source%evaluate(parameters)
        coarse=source
        call coarse%remove_knots([0.25_rk,0.75_rk],[1,1],removed,tolerance=4.0_rk*delta,error_bound=bound)
        correct=coarse%err%ok .and. all(removed==1)
        if(coarse%err%ok) then
            observed=maxval(abs(points-coarse%evaluate(parameters)))
            correct=correct .and. abs(observed-delta)<1.0e-13_rk .and. observed<=bound+1.0e-13_rk &
                .and. bound<=4.0_rk*delta
        end if
        coarse=source
        call coarse%remove_knots([0.25_rk,0.75_rk],[1,1],removed,tolerance=0.5_rk*delta,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. all(removed==[0,1])
        if(coarse%err%ok) then
            observed=maxval(abs(points-coarse%evaluate(parameters)))
            correct=correct .and. abs(observed-delta/8.0_rk)<1.0e-13_rk .and. observed<=bound+1.0e-13_rk &
                .and. bound<=0.5_rk*delta
        end if
        call source%define(knots_u=[0.0_rk,0.0_rk,0.25_rk,0.5_rk,0.75_rk,1.0_rk,1.0_rk], &
            points=reshape([0.0_rk,delta,0.0_rk,-delta,0.0_rk],[5,1]),degree=1)
        points=source%evaluate(parameters)
        coarse=source
        call coarse%remove_knots([0.25_rk,0.5_rk],[1,1],removed,tolerance=1.1_rk*delta,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. all(removed==[1,0]) .and. abs(bound-delta)<1.0e-13_rk
        if(coarse%err%ok) correct=correct &
            .and. abs(maxval(abs(points-coarse%evaluate(parameters)))-delta)<1.0e-13_rk
        call ut%test(ti)%check(name="Successive removals respect cumulative error limits", &
            res=correct,expected=.true., &
            msg="The last small removal must not hide the error of an earlier accepted large removal.", &
            group="core_curve")
        ti = ti + 1
    end subroutine check_removal_reports_enforces_call

    subroutine check_physical_knot_degree_zero_full(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, coarse
        real(rk), parameter :: delta=0.125_rk
        real(rk) :: bound, observed
        real(rk), allocatable :: points(:,:), parameters(:)
        integer, allocatable :: removed(:)
        logical :: correct

        parameters=[0.0_rk,0.25_rk,nearest(0.5_rk,-1.0_rk),0.5_rk,0.75_rk,1.0_rk]
        call source%define(knots_u=[0.0_rk,0.5_rk,1.0_rk],points=reshape([2.0_rk,2.0_rk+delta],[2,1]), &
            weights=[1.0_rk,2.0_rk],degree=0)
        points=source%evaluate(parameters)
        coarse=source
        call coarse%remove_knots([0.5_rk],[1],removed,tolerance=delta/4.0_rk,error_bound=bound)
        correct=coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk
        call coarse%remove_knots([0.5_rk],[1],removed,tolerance=4.0_rk*delta,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. all(removed==1)
        if(coarse%err%ok) then
            observed=maxval(abs(points-coarse%evaluate(parameters)))
            correct=correct .and. observed<=bound+1.0e-13_rk .and. bound<=4.0_rk*delta
        end if
        call source%define(knots_u=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk], &
            points=reshape([0.0_rk,delta,delta,0.0_rk],[4,1]),weights=[1.0_rk,2.0_rk,2.0_rk,1.0_rk],degree=1)
        points=source%evaluate(parameters)
        coarse=source
        call coarse%remove_knots([0.5_rk],[2],removed,tolerance=0.0_rk,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. all(removed==1) .and. bound==0.0_rk
        call coarse%remove_knots([0.5_rk],[1],removed,tolerance=4.0_rk*delta,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. all(removed==1) .and. coarse%control_count()==2
        if(coarse%err%ok) correct=correct .and. maxval(abs(points-coarse%evaluate(parameters)))<=bound+1.0e-13_rk
        call source%define(knots_u=[-1.0_rk,0.0_rk,0.5_rk,1.0_rk,2.0_rk], &
            points=reshape([0.0_rk,delta,0.0_rk],[3,1]),weights=[1.0_rk,2.0_rk,1.0_rk],degree=1)
        points=source%evaluate(parameters)
        coarse=source
        call coarse%remove_knots([0.5_rk],[1],removed,tolerance=4.0_rk*delta,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. all(removed==1) .and. coarse%control_count()==2
        if(coarse%err%ok .and. coarse%control_count()==2) correct=correct &
            .and. all(coarse%knots()==[-1.0_rk,0.0_rk,1.0_rk,2.0_rk]) &
            .and. maxval(abs(points-coarse%evaluate(parameters)))<=bound+1.0e-13_rk
        call source%define(knots_u=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk], &
            points=reshape([0.0_rk,delta,0.0_rk,0.0_rk],[4,1]),weights=[1.0_rk,2.0_rk,1.0_rk,1.0_rk], &
            degree=1,wrap_parameters=.true.)
        parameters=[-0.5_rk,0.0_rk,0.5_rk,1.0_rk,1.5_rk,2.5_rk,3.0_rk,3.5_rk]
        points=source%evaluate(parameters)
        coarse=source
        call coarse%remove_knots([1.0_rk],[1],removed,tolerance=4.0_rk*delta,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. all(removed==1) &
            .and. coarse%parameter_topology()=="periodic" .and. coarse%parameter_wrapping()
        if(coarse%err%ok) correct=correct &
            .and. maxval(abs(points-coarse%evaluate(parameters)))<=bound+1.0e-13_rk .and. bound<=4.0_rk*delta
        call ut%test(ti)%check(name="Exact knot removal handles degree zero and full breaks", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_physical_knot_degree_zero_full

    subroutine check_physical_knot_removal_updates(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, coarse, missing
        real(rk), allocatable :: cached(:,:), controls(:,:), weights(:), knots(:), parameters(:), points(:,:)
        real(rk) :: bound, invalid(3), observed
        real(rk), parameter :: interior=0.3541700649083794_rk
        integer, allocatable :: removed(:)
        integer :: i
        logical :: correct

        call source%define(knots_u=[0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk], &
            points=reshape([0.0_rk,0.125_rk,0.0_rk],[3,1]),weights=[1.0_rk,2.0_rk,1.0_rk])
        call source%sample(counts=5)
        cached=source%samples()
        controls=source%control_points()
        weights=source%stored_weights()
        knots=source%knots()
        invalid=[-1.0_rk,ieee_value(0.0_rk,ieee_quiet_nan),ieee_value(0.0_rk,ieee_positive_inf)]
        correct=.true.
        do i=1,size(invalid)
            coarse=source
            call coarse%remove_knots([0.5_rk],[1],removed,tolerance=invalid(i),error_bound=bound)
            correct=correct .and. .not.coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk
            call coarse%err%reset()
            correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%stored_weights()==weights) &
                .and. all(coarse%knots()==knots) .and. all(coarse%samples()==cached)
        end do
        coarse=source
        call coarse%remove_knots([0.5_rk,0.0_rk],[1,1],removed,tolerance=1.0_rk,error_bound=bound)
        correct=correct .and. .not.coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk
        call coarse%err%reset()
        correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%stored_weights()==weights) &
            .and. all(coarse%knots()==knots) .and. all(coarse%samples()==cached)
        call missing%remove_knots([0.5_rk],[1],removed,tolerance=1.0_rk,error_bound=bound)
        correct=correct .and. .not.missing%err%ok .and. all(removed==0) .and. bound==0.0_rk
        weights=nearest(0.0_rk,1.0_rk)*[7.0_rk,5.0_rk,3.0_rk,6.0_rk]
        controls=reshape([-0.6597211230285687_rk,-0.9373198454353695_rk, &
            -0.8581324356384112_rk,-0.1537996183124739_rk],[4,1])
        call source%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,interior,1.0_rk,1.0_rk,1.0_rk], &
            points=controls,weights=weights,degree=2)
        parameters=cad_grid%linspace(0.0_rk,1.0_rk,1001)
        points=source%evaluate(parameters)
        coarse=source
        call coarse%remove_knots([interior],[1],removed,tolerance=0.1_rk,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. bound<=0.1_rk
        if(coarse%err%ok) then
            observed=maxval(abs(points-coarse%evaluate(parameters)))
            correct=correct .and. observed<=bound+1.0e-12_rk
            if(all(removed==0)) correct=correct .and. bound==0.0_rk &
                .and. all(coarse%control_points()==controls) .and. all(coarse%stored_weights()==weights)
        end if
        controls=reshape([0.0_rk,1.0_rk,1.0e20_rk,1.0e20_rk,1.0e20_rk],[5,1])
        weights=[1.23456789e-300_rk,1.987654321e-300_rk,1.0e300_rk,1.0e300_rk,1.0e300_rk]
        call source%define(knots_u=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,0.75_rk,1.0_rk,1.0_rk], &
            points=controls,weights=weights,degree=1)
        knots=source%knots()
        points=source%evaluate([0.25_rk])
        coarse=source
        call coarse%remove_knots([0.75_rk],[0],removed,tolerance=0.0_rk,error_bound=bound)
        correct=correct .and. coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk
        call coarse%remove_knots([0.75_rk],[0],removed,tolerance=-1.0_rk,error_bound=bound)
        correct=correct .and. .not.coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk
        coarse=source
        call coarse%remove_knots([0.75_rk],[1],removed,tolerance=0.0_rk,error_bound=bound)
        correct=correct .and. .not.coarse%err%ok .and. all(removed==0) .and. bound==0.0_rk
        call coarse%err%reset()
        correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%stored_weights()==weights) &
            .and. all(coarse%knots()==knots) .and. all(coarse%evaluate([0.25_rk])==points)
        call ut%test(ti)%check(name="Atomic knot removal bounds error with subnormal weights", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_physical_knot_removal_updates

    subroutine check_bezier_extraction_has_analytic(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, piece
        type(diagnostic) :: err
        real(rk), parameter :: knot(7)=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(4,4), expected(3,3), t, u, h
        real(rk), allocatable :: C(:,:), bounds(:,:), values(:), bernstein(:)
        integer, allocatable :: ids(:), elements(:,:)
        integer :: i, ie, order
        logical :: correct

        controls=0.0_rk
        do i=1,4
            controls(i,i)=1.0_rk
        end do
        call source%define(knots_u=knot,points=controls,degree=2)
        elements=source%elements()
        correct=all(shape(elements)==[2,3])
        do ie=1,2
            call source%bezier(ie,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
            correct=correct .and. err%ok .and. piece%is_valid()
            if (.not.err%ok) cycle
            expected=0.0_rk
            expected(2,2)=1.0_rk
            if (ie==1) then
                expected(1,1)=1.0_rk
                expected(2,3)=0.5_rk
                expected(3,3)=0.5_rk
            else
                expected(1,1)=0.5_rk
                expected(2,1)=0.5_rk
                expected(3,3)=1.0_rk
            end if
            correct=correct .and. all(shape(C)==[3,3]) .and. all(shape(bounds)==[2,1])
            if (all(shape(C)==[3,3])) correct=correct .and. maxval(abs(C-expected))<1.0e-14_rk
            correct=correct .and. all(ids==[ie,ie+1,ie+2]) .and. all(ids==elements(ie,:)) &
                .and. all(bounds(:,1)==[0.5_rk*(ie-1),0.5_rk*ie])
            t=0.37_rk
            h=bounds(2,1)-bounds(1,1)
            u=bounds(1,1)+h*t
            do order=0,2
                bernstein=curve_bezier_test_jet(2,t,order,h)
                call source%derivative_order(parameters=u,order=order,Dgc=values)
                correct=correct .and. maxval(abs(values(ids)-matmul(C,bernstein)))<1.0e-12_rk
            end do
            correct=correct .and. maxval(abs(piece%control_points()-matmul(transpose(C),controls(ids,:))))<1.0e-14_rk
        end do
        ! Repeated active-endpoint knots shift the true support beyond control one.
        call source%define(knots_u=[-1.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,2.0_rk,2.0_rk], &
            points=reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk],[5,1]),degree=2)
        elements=source%elements()
        call source%bezier(1,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
        correct=correct .and. err%ok .and. all(shape(elements)==[1,3])
        if (err%ok) then
            expected=0.0_rk
            do i=1,3
                expected(i,i)=1.0_rk
            end do
            correct=correct .and. all(ids==[2,3,4]) .and. all(elements(1,:)==[2,3,4]) &
                .and. maxval(abs(C-expected))<1.0e-14_rk
        end if
        call source%bezier(1,diagnostic=err)
        call ut%test(ti)%check(name="Bezier extraction preserves support and derivative scaling", &
            res=correct.and.err%ok,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_bezier_extraction_has_analytic

    subroutine check_bezier_pieces_preserve(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, piece
        type(curve_t), allocatable :: pieces(:)
        type(diagnostic) :: err
        real(rk), parameter :: controls(4,2)=reshape([0.0_rk,1.0_rk,2.0_rk,4.0_rk, &
            1.0_rk,-1.0_rk,3.0_rk,0.0_rk],[4,2])
        real(rk) :: weights(4), gauge, u, homogeneous(4,3)
        real(rk), allocatable :: C(:,:), bounds(:,:), cached(:,:), parameters(:), second_controls(:,:)
        real(rk), allocatable :: expected(:,:), actual(:,:), values(:), piece_values(:), piece_weights(:), piece_controls(:,:)
        integer, allocatable :: ids(:), elements(:,:), display(:,:), polygon(:,:)
        integer :: ie, model, order, d
        logical :: correct

        correct=.true.
        do model=1,4
            call source%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,0.3_rk,1.0_rk,1.0_rk,1.0_rk],points=controls,degree=2)
            gauge=1.0_rk
            weights=1.3_rk
            if (model==3) gauge=1.0e-200_rk
            if (model==4) gauge=1.0e200_rk
            if (model>=3) weights=gauge*[1.0_rk,0.7_rk,2.0_rk,1.2_rk]
            if (model>1) call source%set_weights(weights)
            call source%sample(counts=7)
            cached=source%samples()
            parameters=source%parameters()
            elements=source%elements()
            display=source%sample_cells()
            polygon=source%control_cells()
            call source%bezier(pieces,diagnostic=err)
            correct=correct .and. err%ok .and. size(pieces)==2
            if (.not.err%ok .or. size(pieces)/=2) cycle
            do ie=1,size(pieces)
                call source%bezier(ie,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
                correct=correct .and. err%ok .and. pieces(ie)%is_valid() .and. piece%is_valid()
                if (.not.err%ok) cycle
                correct=correct .and. piece%degree()==2 .and. piece%control_count()==3 &
                    .and. piece%sample_count()==0 .and. size(piece%samples())==0 .and. size(piece%elements())>0 &
                    .and. .not.piece%parameter_wrapping() .and. all(ids==elements(ie,:)) &
                    .and. all(piece%knots()==[bounds(1,1),bounds(1,1),bounds(1,1), &
                        bounds(2,1),bounds(2,1),bounds(2,1)])
                if (model==1) then
                    correct=correct .and. size(piece%stored_weights())==0 &
                        .and. maxval(abs(piece%control_points()-matmul(transpose(C),controls(ids,:))))<1.0e-13_rk
                else
                    homogeneous(:,3)=weights/maxval(weights)
                    do d=1,2
                        homogeneous(:,d)=controls(:,d)*homogeneous(:,3)
                    end do
                    expected=matmul(transpose(C),homogeneous(ids,:))
                    expected=expected/maxval(expected(:,3))
                    piece_weights=piece%stored_weights()
                    if (size(piece_weights)==0) then
                        piece_weights=[1.0_rk,1.0_rk,1.0_rk]
                    else
                        piece_weights=piece_weights/maxval(piece_weights)
                    end if
                    piece_controls=piece%control_points()
                    actual=expected
                    actual(:,3)=piece_weights
                    do d=1,2
                        actual(:,d)=piece_controls(:,d)*piece_weights
                    end do
                    correct=correct .and. maxval(abs(actual-expected))<1.0e-12_rk
                end if
                u=bounds(1,1)+0.37_rk*(bounds(2,1)-bounds(1,1))
                correct=correct .and. maxval(abs(piece%evaluate(u)-source%evaluate(u)))<1.0e-12_rk &
                    .and. maxval(abs(pieces(ie)%evaluate(u)-source%evaluate(u)))<1.0e-12_rk
                do order=1,2
                    call source%derivative_order(parameters=u,order=order,Dgc=values)
                    call piece%derivative_order(parameters=u,order=order,Dgc=piece_values)
                    correct=correct .and. maxval(abs(matmul(values,controls) &
                        -matmul(piece_values,piece%control_points())))<1.0e-10_rk
                end do
            end do
            second_controls=pieces(2)%control_points()
            call pieces(1)%set_control_points(pieces(1)%control_points()+10.0_rk)
            correct=correct .and. all(pieces(2)%control_points()==second_controls) .and. source%err%ok &
                .and. all(source%control_points()==controls) .and. all(source%samples()==cached) &
                .and. all(source%parameters()==parameters) .and. all(source%elements()==elements) &
                .and. all(source%sample_cells()==display) .and. all(source%control_cells()==polygon)
            if (model>1) correct=correct .and. all(source%stored_weights()==weights)
        end do
        call ut%test(ti)%check(name="Bezier pieces retain homogeneous controls and rational jets", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_bezier_pieces_preserve

    subroutine check_bezier_decomposition_degree(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, piece
        type(curve_t), allocatable :: pieces(:)
        real(rk), allocatable :: knot(:), controls(:,:), weights(:), C(:,:), bounds(:,:), source_point(:), piece_point(:)
        real(rk), allocatable :: identity(:,:)
        integer, allocatable :: ids(:), elements(:,:)
        integer :: model, p, ie
        real(rk) :: u, expected
        logical :: correct

        correct=.true.
        do model=1,4
            select case(model)
            case(1)
                p=0
                knot=[0.0_rk,0.5_rk,1.0_rk]
                controls=reshape([2.0_rk,7.0_rk],[2,1])
                weights=[3.0_rk,5.0_rk]
            case(2)
                p=1
                knot=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk]
                controls=reshape([0.0_rk,1.0_rk,10.0_rk,12.0_rk],[4,1])
                weights=[1.0_rk,2.0_rk,3.0_rk,4.0_rk]
            case(3)
                p=2
                knot=[-2.0_rk,-1.0_rk,0.0_rk,0.4_rk,1.0_rk,2.0_rk,3.0_rk]
                controls=reshape([0.0_rk,1.0_rk,2.0_rk,4.0_rk],[4,1])
                weights=[1.0_rk,0.7_rk,1.3_rk,2.0_rk]
            case default
                p=2
                knot=[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk]
                controls=reshape([1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk],[6,1])
                weights=[1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]
            end select
            call source%define(knots_u=knot,points=controls,weights=weights,degree=p,wrap_parameters=model==4)
            if (model==4) correct=correct .and. source%parameter_topology()=="periodic"
            elements=source%elements()
            call source%bezier(pieces)
            correct=correct .and. size(pieces)==size(elements,1)
            do ie=1,size(pieces)
                call source%bezier(ie,piece,C=C,ids=ids,bounds=bounds)
                correct=correct .and. piece%is_valid()
                if (.not.piece%err%ok) cycle
                correct=correct .and. piece%control_count()==p+1 .and. piece%degree()==p &
                    .and. all(ids==elements(ie,:)) .and. .not.piece%parameter_wrapping()
                u=bounds(1,1)+0.37_rk*(bounds(2,1)-bounds(1,1))
                correct=correct .and. maxval(abs(piece%evaluate(u)-source%evaluate(u)))<1.0e-12_rk
            end do
            if (model<=2 .and. size(pieces)==2) then
                correct=correct .and. maxval(abs(pieces(1)%evaluate(0.5_rk)-merge(2.0_rk,1.0_rk,p==0)))<1.0e-13_rk &
                    .and. maxval(abs(pieces(2)%evaluate(0.5_rk)-merge(7.0_rk,10.0_rk,p==0)))<1.0e-13_rk
            end if
        end do
        ! Already Bernstein spans need no normalization of their distant exterior knots.
        do p=1,2
            if (p==1) then
                knot=[-1.0e300_rk,0.0_rk,1.0e-300_rk,1.0e300_rk]
                controls=reshape([1.0_rk,2.0_rk],[2,1])
                expected=1.5_rk
            else
                knot=[-1.0e300_rk,0.0_rk,0.0_rk,1.0e-300_rk,1.0e-300_rk,1.0e-300_rk]
                controls=reshape([1.0_rk,2.0_rk,4.0_rk],[3,1])
                expected=2.25_rk
            end if
            call source%define(knots_u=knot,points=controls,degree=p)
            call source%bezier(1,piece,C=C,bounds=bounds)
            correct=correct .and. piece%is_valid()
            if (.not.piece%err%ok) cycle
            identity=0.0_rk*C
            do ie=1,p+1
                identity(ie,ie)=1.0_rk
            end do
            correct=correct .and. all(C==identity) .and. all(bounds(:,1)==[0.0_rk,1.0e-300_rk]) &
                .and. all(piece%control_points()==controls)
            source_point=source%evaluate(0.5e-300_rk)
            piece_point=piece%evaluate(0.5e-300_rk)
            correct=correct .and. abs(piece_point(1)-source_point(1))<1.0e-13_rk &
                .and. abs(piece_point(1)-expected)<1.0e-13_rk
        end do
        ! Small relative weight differences can produce a finite geometric change.
        weights=[1.0_rk,1.0_rk+4.0e-15_rk,1.0_rk,2.0_rk]
        controls=reshape([1.0e14_rk,-1.0e14_rk,0.0_rk,1.0_rk],[4,1])
        call source%define(knots_u=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk],points=controls,weights=weights,degree=1)
        call source%bezier(1,piece)
        correct=correct .and. source%is_rational() .and. piece%is_rational() .and. piece%err%ok
        if (piece%err%ok) then
            source_point=source%evaluate(0.25_rk)
            piece_point=piece%evaluate(0.25_rk)
            expected=-1.0e14_rk*(weights(2)-weights(1))/(weights(1)+weights(2))
            correct=correct .and. abs(piece_point(1)-source_point(1))<0.02_rk &
                .and. abs(piece_point(1)-expected)<0.02_rk
        end if
        call ut%test(ti)%check(name="Bezier decomposition handles breaks and periodic spans", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_bezier_decomposition_degree

    subroutine check_bezier_failures_empty_outputs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, missing, piece
        type(curve_t), allocatable :: pieces(:)
        type(diagnostic) :: err
        real(rk), allocatable :: cached(:,:), parameters(:), C(:,:), bounds(:,:)
        integer, allocatable :: ids(:), elements(:,:), display(:,:)
        integer :: ie
        logical :: correct

        call source%define(points=reshape([0.0_rk,1.0_rk],[2,1]),weights=[1.0_rk,2.0_rk])
        call source%sample(counts=3)
        cached=source%samples()
        parameters=source%parameters()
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
        correct=correct .and. .not.piece%err%ok .and. .not.source%err%ok &
            .and. size(C)==0 .and. size(ids)==0 .and. size(bounds)==0
        call source%bezier(pieces)
        correct=correct .and. size(pieces)==0 .and. .not.source%err%ok
        call source%bezier(1,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
        correct=correct .and. err%ok .and. piece%is_valid() .and. .not.source%err%ok
        call source%bezier(pieces,diagnostic=err)
        correct=correct .and. err%ok .and. size(pieces)==1 .and. .not.source%err%ok
        call source%err%reset()
        correct=correct .and. all(source%control_points()==reshape([0.0_rk,1.0_rk],[2,1])) &
            .and. all(source%stored_weights()==[1.0_rk,2.0_rk]) .and. all(source%samples()==cached) &
            .and. all(source%parameters()==parameters) .and. all(source%elements()==elements) &
            .and. all(source%sample_cells()==display)
        ! A positive column that underflows cannot silently erase a large control.
        call source%define(knots_u=[-1.0e150_rk,-1.0e150_rk,-1.0e150_rk,-1.0e150_rk,0.0_rk,1.0_rk, &
            1.0e150_rk,1.0e150_rk,1.0e150_rk,1.0e150_rk], &
            points=reshape([1.0e300_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[5,1]),degree=4)
        call source%bezier(1,piece,C=C,ids=ids,bounds=bounds,diagnostic=err)
        correct=correct .and. .not.err%ok .and. .not.piece%err%ok .and. .not.piece%is_valid() &
            .and. all(shape(C)==[0,0]) .and. size(ids)==0 .and. all(shape(bounds)==[0,0])
        call source%bezier(1,ids=ids,bounds=bounds,diagnostic=err)
        correct=correct .and. err%ok .and. all(ids==[1,2,3,4,5]) .and. all(shape(bounds)==[2,1])
        if (err%ok) correct=correct .and. all(bounds(:,1)==[0.0_rk,1.0_rk])
        correct=correct .and. source%is_valid() .and. source%degree()==4 .and. source%control_count()==5 &
            .and. all(source%control_points()==reshape([1.0e300_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[5,1])) &
            .and. all(source%knots()==[-1.0e150_rk,-1.0e150_rk,-1.0e150_rk,-1.0e150_rk,0.0_rk,1.0_rk, &
            1.0e150_rk,1.0e150_rk,1.0e150_rk,1.0e150_rk])
        call ut%test(ti)%check(name="Failed Bezier extraction clears outputs and preserves source", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_bezier_failures_empty_outputs

    pure function curve_bezier_test_jet(p,t,order,h) result(values)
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
    end function curve_bezier_test_jet

    subroutine check_degree_reduction_recovers(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve,refined
        real(rk), parameter :: u=0.37_rk
        real(rk) :: bound, gauge
        real(rk), allocatable :: values(:), points(:,:), weights(:)
        integer :: reduced, model
        logical :: correct

        ! The first step is exact; a constant cannot reproduce the remaining line.
        call curve%define(points=reshape([0.0_rk,0.5_rk,1.0_rk],[3,1]))
        call curve%reduce_degree(2,0.0_rk,reduced,bound)
        correct=curve%err%ok .and. reduced==1 .and. bound==0.0_rk .and. curve%degree()==1
        if (curve%err%ok) correct=correct .and. abs(sum(curve%evaluate(u))-u)<1.0e-14_rk
        call curve%define(points=reshape([0.0_rk,0.0_rk,1.0_rk/3.0_rk,1.0_rk],[4,1]))
        call curve%reduce_degree(1,1.0e-12_rk,reduced,bound)
        correct=correct .and. curve%err%ok .and. reduced==1 .and. curve%degree()==2 &
            .and. bound<=1.0e-12_rk
        if (curve%err%ok) then
            correct=correct .and. abs(sum(curve%evaluate(u))-u*u)<1.0e-12_rk
            call curve%derivative_order(parameters=u,order=1,Dgc=values)
            correct=correct .and. abs(sum(matmul(values,curve%control_points()))-2*u)<1.0e-11_rk
            call curve%derivative_order(parameters=u,order=2,Dgc=values)
            correct=correct .and. abs(sum(matmul(values,curve%control_points()))-2.0_rk)<1.0e-11_rk
        end if
        do model=1,2
            gauge=1.0e-200_rk
            if (model==2) gauge=1.0e200_rk
            call curve%define(points=reshape([0.0_rk,2.0_rk/3.0_rk,1.0_rk],[3,1]), &
                weights=gauge*[1.0_rk,1.5_rk,2.0_rk])
            call curve%reduce_degree(1,1.0e-10_rk,reduced,bound)
            correct=correct .and. curve%err%ok .and. reduced==1 .and. curve%degree()==1 &
                .and. bound<=1.0e-10_rk
            if (.not.curve%err%ok) cycle
            weights=curve%stored_weights()
            correct=correct .and. all(ieee_is_finite(weights)) .and. all(weights>0.0_rk)
            correct=correct .and. abs(sum(curve%evaluate(u))-2*u/(1+u))<1.0e-10_rk
            call curve%derivative_order(parameters=u,order=1,Dgc=values)
            correct=correct .and. abs(sum(matmul(values,curve%control_points()))-2/(1+u)**2)<1.0e-9_rk
            call curve%derivative_order(parameters=u,order=2,Dgc=values)
            correct=correct .and. abs(sum(matmul(values,curve%control_points()))+4/(1+u)**3)<1.0e-9_rk
        end do
        call curve%define(points=reshape([0.0_rk,2.0_rk],[2,1]),weights=[1.0_rk,3.0_rk])
        call curve%reduce_degree(1,4.0_rk,reduced,bound)
        points=curve%evaluate([0.0_rk,u,1.0_rk])
        correct=correct .and. curve%err%ok .and. reduced==1 .and. curve%degree()==0 &
            .and. maxval(abs(points-1.5_rk))<1.0e-13_rk .and. bound<=4.0_rk
        ! Tiny endpoint weights must not turn a bounded net into a cyclic one.
        call curve%define(knots_u=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk],degree=1, &
            points=reshape([0.0_rk,1.0_rk,10.0_rk],[3,1]),weights=[1.0e-200_rk,1.0_rk,1.0e-200_rk])
        points=curve%evaluate([0.0_rk,0.37_rk,1.0_rk,1.63_rk,2.0_rk])
        correct=correct .and. curve%parameter_topology()=="bounded"
        refined=curve
        call refined%elevate_degree(1)
        correct=correct .and. refined%err%ok .and. refined%parameter_topology()=="bounded"
        if (refined%err%ok) correct=correct .and. maxval(abs(points &
            -refined%evaluate([0.0_rk,0.37_rk,1.0_rk,1.63_rk,2.0_rk])))<1.0e-12_rk
        refined=curve
        call refined%insert_knots([0.5_rk],[1])
        correct=correct .and. refined%err%ok .and. refined%parameter_topology()=="bounded"
        if (refined%err%ok) correct=correct .and. maxval(abs(points &
            -refined%evaluate([0.0_rk,0.37_rk,1.0_rk,1.63_rk,2.0_rk])))<1.0e-12_rk
        correct=correct .and. abs(sum(curve%evaluate(2.0_rk))-10.0_rk)<1.0e-12_rk
        call curve%reduce_degree(1,100.0_rk,reduced,bound)
        correct=correct .and. curve%err%ok .and. reduced==1 .and. curve%degree()==0 &
            .and. curve%parameter_topology()=="bounded" .and. bound<=100.0_rk
        if (curve%err%ok .and. reduced==1) correct=correct &
            .and. maxval(abs(points-curve%evaluate([0.0_rk,0.37_rk,1.0_rk,1.63_rk,2.0_rk])))<=bound+1.0e-12_rk
        call ut%test(ti)%check(name="Degree reduction recovers polynomial and rational jets", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_degree_reduction_recovers

    subroutine check_degree_enforces_physical_error(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, coarse
        real(rk), parameter :: delta=0.125_rk
        real(rk) :: controls(3,1), gauge, shift, bound, observed, peak
        real(rk), allocatable :: parameters(:), points(:,:), cached(:,:), grid(:), weights(:), knots(:)
        integer, allocatable :: elements(:,:), display(:,:)
        integer :: model, translated, reduced
        logical :: correct

        parameters=cad_grid%linspace(0.0_rk,1.0_rk,101)
        correct=.true.
        do model=1,3
            do translated=0,1
                shift=1024.0_rk*translated
                controls(:,1)=shift+[0.0_rk,delta,0.0_rk]
                call source%define(points=controls)
                if (model>1) then
                    gauge=1.0e-200_rk
                    if (model==3) gauge=1.0e200_rk
                    call source%set_weights(gauge*[1.0_rk,2.0_rk,1.0_rk])
                end if
                call source%sample(counts=5)
                points=source%evaluate(parameters)
                cached=source%samples()
                grid=source%parameters()
                weights=source%stored_weights()
                knots=source%knots()
                elements=source%elements()
                display=source%sample_cells()
                coarse=source
                call coarse%reduce_degree(1,delta/16,reduced,bound)
                correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
                    .and. all(coarse%control_points()==controls) .and. all(coarse%stored_weights()==weights) &
                    .and. all(coarse%knots()==knots) .and. all(coarse%samples()==cached) &
                    .and. all(coarse%elements()==elements) .and. all(coarse%sample_cells()==display)
                call coarse%reduce_degree(1,4*delta,reduced,bound)
                correct=correct .and. coarse%err%ok .and. reduced==1 .and. coarse%degree()==1
                if (coarse%err%ok .and. reduced==1) then
                    observed=maxval(abs(points-coarse%evaluate(parameters)))
                    peak=merge(delta/2,2*delta/3,model==1)
                    correct=correct .and. abs(observed-peak)<1.0e-10_rk .and. observed<=bound+1.0e-10_rk &
                        .and. bound<=4*delta .and. size(coarse%samples())==0 .and. size(coarse%elements())>0 &
                        .and. all(coarse%parameters()==grid)
                end if
                correct=correct .and. source%err%ok .and. all(source%samples()==cached)
            end do
        end do
        call source%define(points=reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk],[4,1]), &
            weights=[1.0_rk,0.01_rk,0.01_rk,1.0_rk])
        call source%sample(counts=5)
        cached=source%samples()
        coarse=source
        call coarse%reduce_degree(1,1.0e6_rk,reduced,bound)
        correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
            .and. all(coarse%stored_weights()==source%stored_weights()) .and. all(coarse%samples()==cached)
        call ut%test(ti)%check(name="Degree reduction respects error budgets and cache atomicity", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_degree_enforces_physical_error

    subroutine check_degree_reduction_restores_knot(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, coarse
        real(rk), allocatable :: knots(:), controls(:,:), parameters(:), points(:,:)
        real(rk) :: bound
        integer :: model, reduced
        logical :: correct

        parameters=[0.0_rk,0.17_rk,0.3_rk,nearest(0.5_rk,-1.0_rk),0.5_rk,0.73_rk,1.0_rk]
        correct=.true.
        do model=1,2
            if (model==1) then
                knots=[0.0_rk,0.0_rk,0.3_rk,0.7_rk,1.0_rk,1.0_rk]
            else
                knots=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk]
            end if
            controls=reshape([0.0_rk,1.0_rk,4.0_rk,3.0_rk],[4,1])
            call source%define(knots_u=knots,points=controls,weights=[1.0_rk,2.0_rk,0.7_rk,1.3_rk],degree=1)
            points=source%evaluate(parameters)
            coarse=source
            call coarse%elevate_degree(1)
            call coarse%reduce_degree(1,1.0e-10_rk,reduced,bound)
            correct=correct .and. coarse%err%ok .and. reduced==1 .and. coarse%degree()==1
            if (coarse%err%ok .and. reduced==1) correct=correct .and. all(coarse%knots()==knots) &
                .and. maxval(abs(coarse%evaluate(parameters)-points))<1.0e-10_rk .and. bound<=1.0e-10_rk
        end do
        call source%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk], &
            points=reshape([0.0_rk,0.25_rk,0.75_rk,1.0_rk],[4,1]),degree=2)
        call source%reduce_degree(1,1.0e-12_rk,reduced,bound)
        correct=correct .and. source%err%ok .and. reduced==1 .and. source%control_count()==2
        if (source%err%ok) correct=correct .and. all(source%knots()==[0.0_rk,0.0_rk,1.0_rk,1.0_rk])
        call source%define(knots_u=[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk], &
            points=reshape([-0.5_rk,0.5_rk,1.5_rk],[3,1]),degree=2,wrap_parameters=.true.)
        parameters=[-0.2_rk,0.0_rk,0.37_rk,1.0_rk,1.2_rk]
        points=source%evaluate(parameters)
        call source%reduce_degree(1,1.0e-12_rk,reduced,bound)
        correct=correct .and. source%err%ok .and. reduced==1 .and. source%parameter_wrapping()
        if (source%err%ok) correct=correct .and. all(source%knots()==[0.0_rk,0.0_rk,1.0_rk,1.0_rk]) &
            .and. maxval(abs(source%evaluate(parameters)-points))<1.0e-12_rk
        call source%define(knots_u=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk], &
            points=reshape([0.0_rk,1.0_rk,-1.0_rk,0.0_rk],[4,1]), &
            weights=[1.0_rk,2.0_rk,1.5_rk,1.0_rk],degree=1,wrap_parameters=.true.)
        parameters=[-0.2_rk,0.0_rk,0.37_rk,1.2_rk,2.7_rk,3.0_rk,3.2_rk]
        points=source%evaluate(parameters)
        coarse=source
        call coarse%elevate_degree(1)
        call coarse%reduce_degree(2,1.0e-9_rk,reduced,bound)
        correct=correct .and. coarse%err%ok .and. reduced==1 .and. coarse%degree()==1 &
            .and. coarse%parameter_topology()=="periodic" .and. coarse%parameter_wrapping()
        if (coarse%err%ok .and. reduced==1) then
            knots=coarse%knots()
            correct=correct .and. splines%knot_start(knots,coarse%control_count(),1)==0.0_rk &
                .and. splines%knot_end(knots,coarse%control_count(),1)==3.0_rk &
                .and. all(coarse%control_points(1)==coarse%control_points(coarse%control_count())) &
                .and. coarse%weight(1)==coarse%weight(coarse%control_count()) &
                .and. maxval(abs(coarse%evaluate(parameters)-points))<1.0e-9_rk
            call coarse%reduce_degree(1,100.0_rk,reduced,bound)
            correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
                .and. coarse%parameter_topology()=="periodic"
        end if
        call ut%test(ti)%check(name="Degree reduction restores continuity, breaks and active domains", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_degree_reduction_restores_knot

    subroutine check_degree_reduction_validates(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: source, coarse, missing
        real(rk), allocatable :: cached(:,:), parameters(:), controls(:,:), weights(:), knots(:)
        integer, allocatable :: elements(:,:), display(:,:)
        real(rk) :: tol, bound
        integer :: i,t,reduced
        logical :: correct

        call source%define(points=reshape([0.0_rk,0.5_rk,1.0_rk],[3,1]),weights=[1.0_rk,1.5_rk,2.0_rk])
        call source%sample(counts=5)
        cached=source%samples()
        parameters=source%parameters()
        controls=source%control_points()
        weights=source%stored_weights()
        knots=source%knots()
        elements=source%elements()
        display=source%sample_cells()
        correct=.true.
        do i=1,5
            coarse=source
            t=1
            tol=1.0_rk
            if (i==1) t=-1
            if (i==2) t=3
            if (i==3) tol=-1.0_rk
            if (i==4) tol=ieee_value(0.0_rk,ieee_quiet_nan)
            if (i==5) tol=ieee_value(0.0_rk,ieee_positive_inf)
            call coarse%reduce_degree(t,tol,reduced,bound)
            correct=correct .and. .not.coarse%err%ok .and. reduced==0 .and. bound==0.0_rk
            call coarse%err%reset()
            correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%stored_weights()==weights) &
                .and. all(coarse%knots()==knots) .and. all(coarse%samples()==cached) &
                .and. all(coarse%parameters()==parameters) .and. all(coarse%elements()==elements) &
                .and. all(coarse%sample_cells()==display)
        end do
        call coarse%reduce_degree(0,0.0_rk,reduced,bound)
        correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
            .and. all(coarse%samples()==cached) .and. all(coarse%elements()==elements)
        call coarse%err%set(code=100,severity=1,category="reduce_test",message="Keep this source diagnostic.", &
            location="reduce_degree",suggestion="Reset before mutation.")
        call coarse%reduce_degree(1,1.0_rk,reduced,bound)
        correct=correct .and. .not.coarse%err%ok .and. reduced==0 .and. bound==0.0_rk
        call coarse%err%reset()
        correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%samples()==cached)
        call missing%reduce_degree(1,1.0_rk,reduced,bound)
        correct=correct .and. .not.missing%err%ok .and. reduced==0 .and. bound==0.0_rk
        call coarse%define(points=reshape([2.0_rk],[1,1]))
        call coarse%reduce_degree(1,1.0_rk,reduced,bound)
        correct=correct .and. .not.coarse%err%ok .and. reduced==0 .and. bound==0.0_rk
        ! The stored period is finite; the guarded periodic workspace overflows.
        call source%define(knots_u=1.5e307_rk*[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk, &
            4.0_rk,5.0_rk,6.0_rk],degree=2,wrap_parameters=.true., &
            points=reshape([1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk, &
                0.0_rk,1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk],[6,2]))
        call source%sample(counts=3)
        cached=source%samples()
        parameters=source%parameters()
        controls=source%control_points()
        knots=source%knots()
        elements=source%elements()
        coarse=source
        call coarse%reduce_degree(1,100.0_rk,reduced,bound)
        correct=correct .and. .not.coarse%err%ok .and. reduced==0 .and. bound==0.0_rk
        call coarse%err%reset()
        correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%knots()==knots) &
            .and. all(coarse%samples()==cached) .and. all(coarse%parameters()==parameters) &
            .and. all(coarse%elements()==elements) .and. coarse%parameter_wrapping() &
            .and. coarse%parameter_topology()=="periodic"
        call ut%test(ti)%check(name="Rejected degree reduction leaves geometry and caches unchanged", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_degree_reduction_validates

    subroutine check_geometry_derivatives(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk) :: parameters(8), expected(4,2), gauge, value_, factorial_, shift
        real(rk), allocatable :: actual(:,:), scalar(:), evaluated(:,:)
        integer :: k,i,model
        logical :: correct

        parameters=ieee_value(0.0_rk,ieee_quiet_nan)
        parameters(1::2)=[0.0_rk,0.25_rk,0.67_rk,1.0_rk]
        call curve%define(points=reshape([0.0_rk,0.0_rk,1.0_rk,-2.0_rk,-0.5_rk,1.0_rk],[3,2]))
        correct=.true.
        do k=0,4
            expected=0.0_rk
            do i=1,4
                select case(k)
                case(0)
                    expected(i,:)=[parameters(2*i-1)**2,3*parameters(2*i-1)-2]
                case(1)
                    expected(i,:)=[2*parameters(2*i-1),3.0_rk]
                case(2)
                    expected(i,:)=[2.0_rk,0.0_rk]
                case default
                end select
            end do
            actual=curve%evaluate(parameters(1::2),order=k)
            correct=correct .and. all(shape(actual)==[4,2])
            if (all(shape(actual)==[4,2])) correct=correct .and. maxval(abs(actual-expected))<1.0e-12_rk
        end do
        do model=1,3
            gauge=1.0e-200_rk
            if (model==2) gauge=1.0e200_rk
            shift=0.0_rk
            if (model==3) shift=2.0_rk**50
            call curve%define(points=reshape([shift,shift+1,-shift,-shift-2],[2,2]),weights=gauge*[1.0_rk,2.0_rk])
            evaluated=curve%evaluate(parameters(1::2))
            actual=curve%evaluate(parameters(1::2),order=0)
            correct=correct .and. all(shape(actual)==shape(evaluated))
            if (all(shape(actual)==shape(evaluated))) correct=correct .and. all(actual==evaluated)
            factorial_=1.0_rk
            do k=1,5
                factorial_=factorial_*k
                do i=1,4
                    value_=2*(-1.0_rk)**(k+1)*factorial_/(1+parameters(2*i-1))**(k+1)
                    expected(i,:)=[value_,-2*value_]
                    scalar=curve%evaluate(parameters(2*i-1),order=k)
                    correct=correct .and. size(scalar)==2
                    if (size(scalar)==2) correct=correct .and. &
                        maxval(abs(scalar-expected(i,:)))<1.0e-10_rk*max(1.0_rk,abs(value_))
                end do
                actual=curve%evaluate(parameters(1::2),order=k)
                correct=correct .and. all(shape(actual)==[4,2])
                if (all(shape(actual)==[4,2])) correct=correct .and. &
                    maxval(abs(actual-expected))<1.0e-10_rk*max(1.0_rk,maxval(abs(expected)))
            end do
        end do
        ! The inactive huge first control must not erase the endpoint's tiny derivative.
        call curve%define(points=reshape([1.0e300_rk,0.0_rk,1.0e-300_rk],[3,1]))
        scalar=curve%evaluate(1.0_rk,order=1)
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. ieee_is_finite(scalar(1)) &
            .and. abs(scalar(1)/(2.0e-300_rk)-1.0_rk)<1.0e-12_rk
        call ut%test(ti)%check(name="Geometry derivatives agree with polynomial and rational jets", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_geometry_derivatives

    subroutine check_geometry_preserve_knot_traces(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk), parameter :: knot(9)=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(6,1)
        real(rk), allocatable :: actual(:,:), scalar(:), reference(:)
        logical :: correct

        controls(:,1)=[0.0_rk,0.0_rk,1.0_rk,10.0_rk,10.5_rk,13.0_rk]
        call curve%define(knots_u=knot,degree=2,points=controls)
        actual=curve%evaluate([-0.1_rk,0.25_rk,0.5_rk,0.75_rk,1.0_rk,1.1_rk],order=1)
        correct=all(shape(actual)==[6,1])
        if (all(shape(actual)==[6,1])) correct=correct .and. &
            maxval(abs(actual(:,1)-[0.0_rk,2.0_rk,2.0_rk,6.0_rk,10.0_rk,0.0_rk]))<1.0e-12_rk
        actual=curve%evaluate([nearest(0.5_rk,-1.0_rk),0.5_rk,1.0_rk],order=2)
        correct=correct .and. all(shape(actual)==[3,1])
        if (all(shape(actual)==[3,1])) correct=correct .and. &
            maxval(abs(actual(:,1)-[8.0_rk,16.0_rk,16.0_rk]))<1.0e-12_rk
        call curve%define(knots_u=knot,degree=2,points=controls,wrap_parameters=.true.)
        actual=curve%evaluate([1.0_rk,1.25_rk,-0.25_rk],order=1)
        correct=correct .and. all(shape(actual)==[3,1])
        if (all(shape(actual)==[3,1])) correct=correct .and. &
            maxval(abs(actual(:,1)-[0.0_rk,2.0_rk,6.0_rk]))<1.0e-12_rk
        call curve%define(knots_u=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk],degree=1, &
            points=reshape([0.0_rk,1.0_rk,3.0_rk],[3,1]))
        actual=curve%evaluate([0.0_rk,0.5_rk,1.0_rk,1.5_rk,2.0_rk],order=1)
        correct=correct .and. all(shape(actual)==[5,1])
        if (all(shape(actual)==[5,1])) correct=correct .and. &
            maxval(abs(actual(:,1)-[1.0_rk,1.0_rk,2.0_rk,2.0_rk,2.0_rk]))<1.0e-12_rk
        call curve%define(knots_u=[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk], &
            degree=2,points=reshape([1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk],[6,1]), &
            weights=[1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk],wrap_parameters=.true.)
        actual=curve%evaluate([-0.37_rk,0.0_rk,0.37_rk,4.0_rk,4.37_rk],order=3)
        reference=curve%evaluate(3.63_rk,order=3)
        scalar=curve%evaluate(0.37_rk,order=3)
        correct=correct .and. all(shape(actual)==[5,1]) .and. size(reference)==1 .and. size(scalar)==1
        if (all(shape(actual)==[5,1]) .and. size(reference)==1 .and. size(scalar)==1) correct=correct &
            .and. abs(actual(1,1)-reference(1))<1.0e-10_rk .and. abs(actual(2,1)-actual(4,1))<1.0e-10_rk &
            .and. abs(actual(3,1)-scalar(1))<1.0e-10_rk .and. abs(actual(5,1)-scalar(1))<1.0e-10_rk
        call ut%test(ti)%check(name="Geometry derivatives respect knot traces and wrapping", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_geometry_preserve_knot_traces

    subroutine check_geometry_derivative_empty_diag(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve,missing,extreme
        real(rk), allocatable :: scalar(:),actual(:,:),cached(:,:),parameters(:),controls(:,:),empty(:)
        integer, allocatable :: elements(:,:),display(:,:)
        real(rk) :: nan
        logical :: correct

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call curve%define(points=reshape([0.0_rk,0.5_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk],[3,2]))
        call curve%sample(counts=5)
        cached=curve%samples()
        parameters=curve%parameters()
        controls=curve%control_points()
        elements=curve%elements()
        display=curve%sample_cells()
        scalar=curve%evaluate(0.37_rk,order=2)
        correct=size(scalar)==2
        scalar=curve%evaluate(0.37_rk,order=-1)
        correct=correct .and. size(scalar)==0
        actual=curve%evaluate([0.2_rk,0.7_rk],order=-1)
        correct=correct .and. all(shape(actual)==0)
        actual=curve%evaluate([0.2_rk,nan],order=1)
        correct=correct .and. all(shape(actual)==0)
        scalar=missing%evaluate(0.37_rk,order=1)
        correct=correct .and. size(scalar)==0 .and. missing%err%ok
        allocate(empty(0), source=0.0_rk)
        actual=curve%evaluate(empty,order=2)
        correct=correct .and. all(shape(actual)==[0,2])
        actual=curve%evaluate(empty,order=-1)
        correct=correct .and. all(shape(actual)==0) .and. curve%err%ok
        call curve%err%set(code=100,severity=1,category="derivative_test",message="Preserve this diagnostic.", &
            location="evaluate",suggestion="Reset before querying.")
        scalar=curve%evaluate(0.37_rk,order=1)
        correct=correct .and. size(scalar)==0 .and. .not.curve%err%ok
        call curve%err%reset()
        correct=correct .and. all(curve%samples()==cached) .and. all(curve%parameters()==parameters) &
            .and. all(curve%control_points()==controls) .and. all(curve%elements()==elements) &
            .and. all(curve%sample_cells()==display)
        call extreme%define(points=reshape([-1.0e308_rk,1.0e308_rk],[2,1]))
        scalar=extreme%evaluate(0.5_rk,order=1)
        correct=correct .and. size(scalar)==0
        actual=extreme%evaluate([0.5_rk,-0.1_rk],order=1)
        correct=correct .and. all(shape(actual)==0)
        scalar=extreme%evaluate(0.5_rk,order=2)
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. scalar(1)==0.0_rk
        scalar=extreme%evaluate(-0.1_rk,order=1)
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. scalar(1)==0.0_rk
        call extreme%define(points=reshape([0.0_rk,1.0_rk],[2,1]),weights=[nearest(0.0_rk,1.0_rk),1.0_rk])
        scalar=extreme%evaluate(0.0_rk,order=1)
        correct=correct .and. size(scalar)==0 .and. extreme%err%ok
        ! A finite geometry derivative can require an unrepresentable basis jet.
        call extreme%define(points=reshape([0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0e300_rk],[5,1]), &
            weights=[1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0e-300_rk])
        scalar=extreme%evaluate(1.0e-20_rk,order=1)
        correct=correct .and. size(scalar)==0
        actual=extreme%evaluate([0.5_rk,1.0e-20_rk],order=1)
        correct=correct .and. all(shape(actual)==0)
        scalar=extreme%evaluate(1.0e-100_rk,order=1)
        correct=correct .and. size(scalar)==0
        call extreme%define(points=reshape([0.0_rk,0.0_rk,0.0_rk,1.0e300_rk],[4,1]))
        scalar=extreme%evaluate(1.0e-300_rk,order=1)
        correct=correct .and. size(scalar)==0 .and. extreme%err%ok
        call extreme%define(points=reshape([0.0_rk,1.0e300_rk],[2,1]), &
            weights=[1.0_rk,1.0_rk+epsilon(1.0_rk)])
        scalar=extreme%evaluate(0.3_rk,order=24)
        correct=correct .and. size(scalar)==0
        scalar=extreme%evaluate(0.3_rk,order=23)
        correct=correct .and. size(scalar)==0
        call extreme%define(points=reshape([1.0e300_rk,0.0_rk,1.0e300_rk,1.0e-300_rk],[4,1]))
        scalar=extreme%evaluate(0.5_rk,order=1)
        correct=correct .and. size(scalar)==0 .and. extreme%err%ok
        call ut%test(ti)%check(name="Derivative failures preserve diagnostics and caches", &
            res=correct,expected=.true.,group="core_curve")
        ti = ti + 1
    end subroutine check_geometry_derivative_empty_diag

    subroutine run_curve_tests(ut, ti, export_directory)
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
        call check_curve_exports(ut, ti, "NURBS", reference_weights)
        call check_curve_exports(ut, ti, "B-spline")
        call check_circular_arcs(ut, ti)
        call check_visualization_cells(ut, ti)
        call check_fit_bspline_rms_error(ut, ti)
        call check_fit_bspline_singular(ut, ti)
        call check_unclamped_domain(ut, ti)
        call check_define_non_open_curve_knot_vecto(ut, ti)
        call check_evaluate_outside_active_domain(ut, ti)
        call check_rational_curve_weight_scale(ut, ti)
        call check_derivative_differences(ut, ti)
        call check_unclamped_refinement(ut, ti)
        call check_refinement_after_insertion(ut, ti)
        call check_refinement_maps(ut, ti)
        call check_put_nurbs_curve_maps_control(ut, ti)
        call check_export_iges_curve_uses_nc_k(ut, ti)
        call check_closest_point_maxit_zero(ut, ti)
        call check_weight_validation(ut, ti)
        call check_rejected_refinement(ut, ti)
        call check_unset_queries(ut, ti)
        call check_derivative_orders(ut, ti)
        call check_element_invariants(ut, ti)
        call check_knot_families(ut, ti)
        call check_full_break_refinement(ut, ti)
        call check_periodic_parameters(ut, ti)
        call check_periodic_curve_refinement(ut, ti)
        call check_periodic_curve_iges_properties(ut, ti)
        call check_scalar_definition(ut, ti)
        call check_rejects_geometry_changing(ut, ti)
        call check_define_clears_old_curve_controls(ut, ti)
        call check_wrapped_open_curve_iges(ut, ti)
        call check_clamped_circle_iges_properties(ut, ti)
        call check_periodic_refinement_iges(ut, ti)
        call check_curve_periodic_topology_query(ut, ti)
        call check_wrapped_curve_bounded_topology(ut, ti)
        call check_curve_periodic_dof_map(ut, ti)
        call check_elevated_periodic_topology(ut, ti)
        call check_periodic_elevation_geometry(ut, ti)
        call check_periodic_curve_removal_cyclic(ut, ti)
        call check_periodic_curve_seam_basis(ut, ti)
        call check_mapping_policy(ut, ti)
        call check_put_nurbs_curve_cache(ut, ti)
        call check_nurbs_fit_rejects_increasing(ut, ti)
        call check_boundary_projected(ut, ti)
        call check_projection_accepts_one_side(ut, ti)
        call check_projective_scale_invariance(ut, ti)
        call check_length_weight_scale_iga_meas(ut, ti)
        call check_refinement_tiny_weights(ut, ti)
        call check_curve_control_validation(ut, ti)
        call check_scaled_curve_nearest_point(ut, ti)
        call check_fit_inputs(ut, ti)
        call check_rational_polynomial_fit(ut, ti)
        call check_curve_qr_fitting_fallback(ut, ti)
        call check_ansatz_element_curve_batch(ut, ti)
        call check_ansatz_element_curve_strict(ut, ti)
        call check_affine_curve_covariance_cache(ut, ti)
        call check_invalid_curve_affine_shape(ut, ti)
        call check_retained_basis_samples(ut, ti)
        call check_curve_nonfinite_geometry_point(ut, ti)
        call check_element_numbering(ut, ti)
        call check_nonfinite_controls(ut, ti)
        call check_extreme_measures(ut, ti)
        call check_existing_curve_ansatz_supports(ut, ti)
        call check_bulk_controls_preserve_grid(ut, ti)
        call check_hessians_preserve_analytic(ut, ti)
        call check_selected_hessians_preserve(ut, ti)
        call check_batched_evaluate_accepts(ut, ti)
        call check_geometry_basis_derivatives(ut, ti)
        call check_curve_basis_weights(ut, ti)
        call check_length_strict_policy_valid(ut, ti)
        call check_length_caller_bypass_sticky(ut, ti)
        call check_rational_endpoint_jets_use(ut, ti)
        call check_refinement_endpoint_geometry(ut, ti)
        call check_spline_clears_derived_caches(ut, ti)
        call check_interval_extraction_rational(ut, ti)
        call check_restriction_cuts_periodic_data(ut, ti)
        call check_restriction_split_fail(ut, ti)
        call check_reversal_complete_knots(ut, ti)
        call check_affine_domain_mapping_exterior(ut, ti)
        call check_parameter_mapping_rejects(ut, ti)
        call check_projection_covers_narrow_spans(ut, ti)
        call check_projection_validates_shapes(ut, ti)
        call check_nearest_searches_preserve(ut, ti)
        call check_knot_removal_bounds_rational(ut, ti)
        call check_removal_reports_enforces_call(ut, ti)
        call check_physical_knot_degree_zero_full(ut, ti)
        call check_physical_knot_removal_updates(ut, ti)
        call check_bezier_extraction_has_analytic(ut, ti)
        call check_bezier_pieces_preserve(ut, ti)
        call check_bezier_decomposition_degree(ut, ti)
        call check_bezier_failures_empty_outputs(ut, ti)
        call check_degree_reduction_recovers(ut, ti)
        call check_degree_enforces_physical_error(ut, ti)
        call check_degree_reduction_restores_knot(ut, ti)
        call check_degree_reduction_validates(ut, ti)
        call check_geometry_derivatives(ut, ti)
        call check_geometry_preserve_knot_traces(ut, ti)
        call check_geometry_derivative_empty_diag(ut, ti)
    end subroutine run_curve_tests

end module test_core_curve
