module test_core_volume
    use test_core_fixtures, only: quarter_turn, affine_points
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use forcad_core, only: diagnostic, rk, surface_t => surface, volume_t => volume, cad_grid => grid, algebra, splines, &
        cad_integration => integration
    use forunittest, only: unit_tests

    implicit none(type, external)

    private
    integer, parameter, public :: volume_checks = 350
    public :: run_volume_tests

    character(:), allocatable, private :: output_dir

    real(rk), parameter :: reference_points(8, 3) = reshape( &
        real([0, 5, 0, 5, 0, 5, 0, 5, 0, 0, 5, 5, 0, 0, 5, 5, 0, 0, 0, 0, 5, 5, 5, 5], rk), [8, 3])
    real(rk), parameter :: unit_points(8, 3) = reference_points(:, 1:3) / 5.0_rk
    real(rk), parameter :: reference_weights(8) = [1.0_rk, 0.9_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: reference_knots(4) = real([0, 0, 1, 1], rk)
    real(rk), parameter :: reference_tol = 4096.0_rk * epsilon(1.0_rk)

contains

    subroutine check_definition(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(volume_t) :: patch
        real(rk), parameter :: breaks(2) = [0.0_rk, 1.0_rk]
        real(rk), parameter :: grid(5) = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        real(rk), allocatable :: expected(:, :)

        call patch%define(reference_knots, reference_knots, reference_knots, reference_points, weights)
        call patch%sample(counts=[5, 5, 5])
        expected = patch%samples()

        call ut%test(ti)%check(name=label//" degree", group="core_volume", &
            res=patch%degree(), expected=[1, 1, 1])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control count", group="core_volume", &
            res=patch%control_count(), expected=[2, 2, 2])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" sample count", group="core_volume", &
            res=patch%sample_count(), expected=[5, 5, 5])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" knot vector", group="core_volume", &
            res=patch%knots(1), expected=reference_knots, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" last knot", group="core_volume", &
            res=patch%knots(1, 4), expected=1.0_rk, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" end multiplicities", group="core_volume", &
            res=patch%multiplicity(1), expected=[2, 2])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" end continuity", group="core_volume", &
            res=patch%continuity(1), expected=[-1, -1])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" first directional degree", group="core_volume", &
            res=patch%degree(1), expected=1)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control net", group="core_volume", &
            res=patch%control_points(), expected=reference_points, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control point", group="core_volume", &
            res=patch%control_points(2), expected=reference_points(2, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" control coordinate", group="core_volume", &
            res=patch%control_points(2, 1), expected=reference_points(2, 1), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" last sample", group="core_volume", &
            res=patch%samples(125), expected=reference_points(8, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" sample coordinate", group="core_volume", &
            res=patch%samples(125, 1), expected=reference_points(8, 1), tol=reference_tol)
        ti = ti + 1
        if (present(weights)) then
            call ut%test(ti)%check(name=label//" stored weights", group="core_volume", &
                res=patch%stored_weights(), expected=weights, tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" indexed weight", group="core_volume", &
                res=patch%weight(2), expected=weights(2), tol=reference_tol)
            ti = ti + 1
        end if

        call patch%define(degree=[1, 1, 1], counts=[2, 2, 2], points=reference_points, weights=weights)
        call patch%sample(counts=[5, 5, 5])
        call ut%test(ti)%check(name=label//" uniform definition", group="core_volume", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%define(breaks, breaks, breaks, [1, 1, 1], [-1, -1], [-1, -1], [-1, -1], &
            reference_points, weights)
        call patch%sample(counts=[5, 5, 5])
        call ut%test(ti)%check(name=label//" breakpoint definition", group="core_volume", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%define([2, 2, 2], reference_points, weights)
        call patch%sample(counts=[5, 5, 5])
        call ut%test(ti)%check(name=label//" Bezier definition", group="core_volume", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1

        call patch%sample(u=grid, v=grid, w=grid)
        call ut%test(ti)%check(name=label//" explicit grid", group="core_volume", &
            res=patch%samples(), expected=expected, tol=reference_tol)
        ti = ti + 1
        call patch%infer_control_count()
        call ut%test(ti)%check(name=label//" inferred control count", group="core_volume", &
            res=patch%control_count(), expected=[2, 2, 2])
        ti = ti + 1
    end subroutine check_definition

    subroutine check_measure_and_projection(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(volume_t) :: patch
        real(rk), parameter :: query(3) = [0.0_rk, 0.0_rk, -0.5_rk]
        real(rk) :: measure, nearest(3), parameter_value(3)
        integer :: id

        call patch%define(reference_knots, reference_knots, reference_knots, reference_points, weights)
        call patch%sample(counts=[5, 5, 5])
        call patch%volume(measure)
        call ut%test(ti)%check(name=label//" volume", group="core_volume", &
            res=measure, expected=125.0_rk, tol=1.0e-5_rk)
        ti = ti + 1

        call patch%nearest_sample(query, nearest, parameter_value, id)
        call ut%test(ti)%check(name=label//" nearest sample", group="core_volume", &
            res=nearest, expected=reference_points(1, :), tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" nearest sample parameters", group="core_volume", &
            res=parameter_value, expected=[0.0_rk, 0.0_rk, 0.0_rk], tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" nearest sample index", group="core_volume", &
            res=id, expected=1)
        ti = ti + 1

        call patch%closest_point(query, 1.0e-10_rk, 10, parameter_value, nearest)
        call ut%test(ti)%check(name=label//" closest point", group="core_volume", &
            res=nearest, expected=reference_points(1, :), tol=1.0e-5_rk)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" closest point parameters", group="core_volume", &
            res=parameter_value, expected=[0.0_rk, 0.0_rk, 0.0_rk], tol=1.0e-5_rk)
        ti = ti + 1
    end subroutine check_measure_and_projection

    subroutine check_control_edits(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(volume_t) :: patch
        real(rk), allocatable :: before(:, :)

        call patch%define(reference_knots, reference_knots, reference_knots, reference_points, weights)
        call patch%sample(counts=[5, 5, 5])
        before = patch%samples()
        call patch%set_control_points(3.0_rk, 1, 1)
        if (present(weights)) call patch%set_weights(2.0_rk, 1)
        call patch%sample()
        call ut%test(ti)%check(name=label//" control edit moves sampled endpoint", group="core_volume", &
            res=patch%samples(1, 1), expected=3.0_rk, tol=reference_tol)
        ti = ti + 1
        if (present(weights)) then
            call ut%test(ti)%check(name=label//" weight edit", group="core_volume", &
                res=patch%weight(1), expected=2.0_rk, tol=reference_tol)
            ti = ti + 1
            call patch%set_weights(weights(1), 1)
        end if
        call patch%set_control_points(reference_points(1, 1), 1, 1)
        call patch%sample()
        call ut%test(ti)%check(name=label//" restored control net", group="core_volume", &
            res=patch%samples(), expected=before, tol=reference_tol)
        ti = ti + 1
    end subroutine check_control_edits

    subroutine check_basis_partition(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(volume_t) :: patch
        real(rk), parameter :: grid(5) = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        real(rk), allocatable :: basis(:, :), gradient(:, :, :), hessian(:, :, :)
        real(rk), allocatable :: values(:), local(:), first(:, :), second(:, :)

        call patch%define(reference_knots, reference_knots, reference_knots, reference_points, weights)

        call patch%basis(parameters=[0.0_rk, 0.0_rk, 0.0_rk], Tgc=values)
        call ut%test(ti)%check(name=label//" basis at first corner", group="core_volume", &
            res=sum(values), expected=1.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%basis(parameters=[0.0_rk, 0.0_rk, 0.0_rk], Tgc=local, elem=[1, 2, 3])
        call ut%test(ti)%check(name=label//" corner basis subset", group="core_volume", &
            res=local, expected=values(1:3), tol=reference_tol)
        ti = ti + 1

        call patch%basis(parameters=[0.25_rk, 0.5_rk, 0.75_rk], Tgc=values)
        call patch%basis(parameters=[0.25_rk, 0.5_rk, 0.75_rk], Tgc=local, elem=[1, 8])
        call ut%test(ti)%check(name=label//" interior basis subset", group="core_volume", &
            res=local, expected=values([1, 8]), tol=reference_tol)
        ti = ti + 1

        call patch%basis(counts=[5, 5, 5], Tgc=basis)
        call ut%test(ti)%check(name=label//" uniform partition of unity", group="core_volume", &
            res=maxval(abs(sum(basis, dim=2) - 1.0_rk)), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(counts=[5, 5, 5], dTgc=gradient)
        call ut%test(ti)%check(name=label//" uniform derivative sum", group="core_volume", &
            res=maxval(abs(sum(gradient, dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(counts=[5, 5, 5], d2Tgc=hessian)
        call ut%test(ti)%check(name=label//" uniform Hessian sums", group="core_volume", &
            res=maxval(abs(sum(reshape(hessian, [125, 8, 9]), dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1

        call patch%basis(u=grid, v=grid, w=grid, Tgc=basis)
        call ut%test(ti)%check(name=label//" explicit partition of unity", group="core_volume", &
            res=maxval(abs(sum(basis, dim=2) - 1.0_rk)), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(u=grid, v=grid, w=grid, dTgc=gradient)
        call ut%test(ti)%check(name=label//" explicit derivative sum", group="core_volume", &
            res=maxval(abs(sum(gradient, dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(u=grid, v=grid, w=grid, d2Tgc=hessian)
        call ut%test(ti)%check(name=label//" explicit Hessian sums", group="core_volume", &
            res=maxval(abs(sum(reshape(hessian, [125, 8, 9]), dim=2))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1

        call patch%derivative(parameters=[0.0_rk, 0.0_rk, 0.0_rk], dTgc=first)
        call ut%test(ti)%check(name=label//" corner derivatives", group="core_volume", &
            res=maxval(abs(sum(first, dim=1))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative(parameters=[0.0_rk, 0.0_rk, 0.0_rk], dTgc=first, elem=[1, 2, 3])
        call ut%test(ti)%check(name=label//" local derivative selection", group="core_volume", &
            res=maxval(abs(first - gradient(1, 1:3, :))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
        call patch%derivative2(parameters=[0.0_rk, 0.0_rk, 0.0_rk], d2Tgc=second)
        call ut%test(ti)%check(name=label//" corner Hessian", group="core_volume", &
            res=maxval(abs(second - hessian(1, :, :))), expected=0.0_rk, tol=reference_tol)
        ti = ti + 1
    end subroutine check_basis_partition

    subroutine check_rigid_transforms(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(volume_t) :: patch
        character, parameter :: axes(3) = ["X", "Y", "Z"]
        real(rk), parameter :: shift(3) = [2.0_rk, -3.0_rk, 5.0_rk]
        real(rk) :: angles(3), controls(8, 3)
        real(rk), allocatable :: samples(:, :)
        integer :: axis

        ! Offset the fixture so every axis changes its coordinates.
        controls = reference_points + spread(shift, 1, 8)
        call patch%define(reference_knots, reference_knots, reference_knots, controls, weights)
        call patch%sample(counts=[5, 5, 5])
        samples = patch%samples()
        do axis = 1, 3
            angles = 0.0_rk
            angles(axis) = acos(-1.0_rk) / 2.0_rk
            call patch%transform(angles=angles)
            call ut%test(ti)%check(name=label//" rotated controls about "//axes(axis), group="core_volume", &
                res=patch%control_points(), expected=quarter_turn(controls, axis), tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" rotated samples about "//axes(axis), group="core_volume", &
                res=patch%samples(), expected=quarter_turn(samples, axis), tol=reference_tol)
            ti = ti + 1
            call patch%transform(angles=-angles)
            call ut%test(ti)%check(name=label//" restored controls about "//axes(axis), group="core_volume", &
                res=patch%control_points(), expected=controls, tol=reference_tol)
            ti = ti + 1
            call ut%test(ti)%check(name=label//" restored samples about "//axes(axis), group="core_volume", &
                res=patch%samples(), expected=samples, tol=reference_tol)
            ti = ti + 1
        end do

        call patch%transform(offset=-shift)
        call ut%test(ti)%check(name=label//" translated controls", group="core_volume", &
            res=patch%control_points(), expected=reference_points, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" translated samples", group="core_volume", &
            res=patch%samples(), expected=samples - spread(shift, 1, size(samples, 1)), tol=reference_tol)
        ti = ti + 1
        call patch%transform(offset=shift)
        call ut%test(ti)%check(name=label//" restored controls after translation", group="core_volume", &
            res=patch%control_points(), expected=controls, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name=label//" restored samples after translation", group="core_volume", &
            res=patch%samples(), expected=samples, tol=reference_tol)
        ti = ti + 1
    end subroutine check_rigid_transforms

    subroutine check_refinement_sequence(ut, ti, label, weights)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        real(rk), contiguous, optional, intent(in) :: weights(:)
        type(volume_t) :: patch
        real(rk), parameter :: inserted(2) = [0.25_rk, 0.75_rk]
        real(rk), allocatable :: expected(:, :)
        integer :: axis

        call patch%define(reference_knots, reference_knots, reference_knots, reference_points, weights)
        call patch%sample(counts=[5, 5, 5])
        expected = patch%samples()

        do axis = 1, 3
            call patch%insert_knots(axis, inserted, [1, 1])
        end do
        call patch%sample()
        call ut%test(ti)%check(name=label//" control count after insertion", group="core_volume", &
            res=patch%control_count(), expected=[4, 4, 4])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" geometry after insertion", group="core_volume", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1

        do axis = 1, 3
            call patch%elevate_degree(axis, 2)
        end do
        call patch%sample()
        call ut%test(ti)%check(name=label//" degree after elevation", group="core_volume", &
            res=patch%degree(), expected=[3, 3, 3])
        ti = ti + 1
        call ut%test(ti)%check(name=label//" geometry after elevation", group="core_volume", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1

        do axis = 1, 3
            call patch%remove_knots(axis, inserted, [2, 1])
        end do
        call patch%sample()
        call ut%test(ti)%check(name=label//" geometry after removal", group="core_volume", &
            res=patch%samples(), expected=expected, tol=1.0e-5_rk)
        ti = ti + 1
    end subroutine check_refinement_sequence

    subroutine check_volume_primitives(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: patch
        real(rk), parameter :: center(3) = 0.0_rk

        call patch%ring(center, 1.0_rk, 2.0_rk, 2.0_rk)
        call ut%test(ti)%check(name="Ring control counts", group="core_volume", &
            res=patch%control_count(), expected=[7, 2, 2])
        ti = ti + 1
        call patch%half_ring(center, 0.5_rk, 1.0_rk, 2.0_rk)
        call ut%test(ti)%check(name="Half-ring is rational", group="core_volume", &
            res=patch%is_rational(), expected=.true.)
        ti = ti + 1
        call patch%c_shape(center, 1.0_rk, 2.0_rk, 2.0_rk)
        call ut%test(ti)%check(name="C-shaped volume controls", group="core_volume", &
            res=patch%control_count(), expected=[5, 2, 2])
        ti = ti + 1
    end subroutine check_volume_primitives

    subroutine check_box_faces(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: patch
        real(rk), allocatable :: points(:, :)

        call patch%box([2.0_rk, 3.0_rk, 4.0_rk], [2, 2, 2])
        call patch%sample(counts=[2, 2, 2])
        call ut%test(ti)%check(name="Box element face connectivity", group="core_volume", &
            res=patch%element_faces(1, 6), expected=[2, 4, 6, 8])
        ti = ti + 1
        call ut%test(ti)%check(name="Box control face connectivity", group="core_volume", &
            res=patch%control_faces(1, 6), expected=[2, 4, 6, 8])
        ti = ti + 1
        call ut%test(ti)%check(name="Box sample face connectivity", group="core_volume", &
            res=patch%sample_faces(1, 6), expected=[2, 4, 6, 8])
        ti = ti + 1
        call ut%test(ti)%check(name="Box face degree", group="core_volume", &
            res=patch%face_degree(5), expected=[0, 1, 1])
        ti = ti + 1

        points = patch%control_points()
        call patch%to_nurbs(points, reshape([1, 2, 3, 4, 5, 6, 7, 8], [1, 8]))
        call ut%test(ti)%check(name="Trilinear volume sample coordinates", group="core_volume", &
            res=patch%samples(), expected=points, tol=reference_tol)
        ti = ti + 1
        call ut%test(ti)%check(name="Trilinear volume connectivity shape", group="core_volume", &
            res=shape(patch%sample_cells()), expected=[1, 8])
        ti = ti + 1
    end subroutine check_box_faces

    subroutine check_visualization_cells(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: patch
        real(rk), parameter :: points(8, 3) = reshape(real([0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1,  &
            0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 1, 1], rk), [8, 3])
        integer, parameter :: mapped(1, 8) = reshape([8, 7, 6, 5, 4, 3, 2, 1], [1, 8])
        integer :: invalid(1, 8)
        integer, allocatable :: cells(:, :)
        logical :: correct

        call patch%define(counts=[2, 2, 2], points=points)
        call patch%sample(counts=[3, 3, 3])
        cells = patch%control_cells()
        correct = all(shape(cells) == [1, 8])
        if (correct) correct = all(cells(1, :) == [1, 2, 3, 4, 5, 6, 7, 8])
        cells = patch%sample_cells([2, 2, 2])
        correct = correct .and. all(shape(cells) == [1, 27])
        if (correct) correct = cells(1, 1) == 1 .and. cells(1, 27) == 27
        cells = patch%sample_cells()
        correct = correct .and. all(shape(cells) == [8, 8])
        if (correct) correct = all(cells(1, :) == [1, 2, 4, 5, 10, 11, 13, 14])
        call ut%test(ti)%check(name="volume structured cells follow grid order", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        call patch%to_nurbs(points, mapped)
        invalid = mapped
        invalid(1, 1) = 9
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
        if (correct) correct = all(patch%sample_faces(1, 1) == [8, 7, 6, 5])
        call patch%sample(counts=[2, 2, 2])
        cells = patch%sample_cells()
        correct = correct .and. patch%err%ok .and. all(shape(cells) == [1, 8])
        if (correct) correct = all(cells(1, :) == [1, 2, 3, 4, 5, 6, 7, 8])
        call ut%test(ti)%check(name="volume mapped cells follow retained parameters only", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1
    end subroutine check_visualization_cells

    subroutine check_bspline_volume_least_squares(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: bsp
        integer :: n(3), ndata, i
        real(rk), parameter :: pi = acos(-1.0_rk)
        real(rk), allocatable :: Xdata(:,:)
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt3(:), Xt(:,:)
        real(rk), allocatable :: Xg_eval(:,:)
        real(rk) :: err1, err2, err3, rms

        n = [6,6,6]

        allocate(Xt1(n(1)), Xt2(n(2)), Xt3(n(3)))
        do concurrent (i = 1:n(1))
            Xt1(i) = real(i - 1, rk) / real(n(1) - 1, rk)
        end do
        do concurrent (i = 1:n(2))
            Xt2(i) = real(i - 1, rk) / real(n(2) - 1, rk)
        end do
        do concurrent (i = 1:n(3))
            Xt3(i) = real(i - 1, rk) / real(n(3) - 1, rk)
        end do
        call cad_grid%ndgrid(Xt1, Xt2, Xt3, Xt)

        ndata = n(1) * n(2) * n(3)
        allocate(Xdata(ndata, 3))
        do i = 1, ndata
            Xdata(i,1) = Xt(i,1) + 0.1_rk * sin(2.0_rk * pi * Xt(i,2))
            Xdata(i,2) = Xt(i,2) + 0.1_rk * sin(2.0_rk * pi * Xt(i,3))
            Xdata(i,3) = Xt(i,3) + 0.1_rk * sin(2.0_rk * pi * Xt(i,1))
        end do

        call bsp%define(&
            degree      = [2, 2, 2],&
            breaks_u    = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk],&
            breaks_v    = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk],&
            breaks_w    = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk],&
            continuity_u = [ -1   ,   1    ,   1   ,   1    ,  -1   ],&
            continuity_v = [ -1   ,   1    ,   1   ,   1    ,  -1   ],&
            continuity_w = [ -1   ,   1    ,   1   ,   1    ,  -1   ])

        call bsp%fit_bspline(Xt, Xdata, n)
        call bsp%sample(u=Xt1, v=Xt2, w=Xt3)
        Xg_eval = bsp%samples()

        err1 = norm2(Xg_eval(:,1) - Xdata(:,1)) / norm2(Xdata(:,1))
        err2 = norm2(Xg_eval(:,2) - Xdata(:,2)) / norm2(Xdata(:,2))
        err3 = norm2(Xg_eval(:,3) - Xdata(:,3)) / norm2(Xdata(:,3))
        rms  = sqrt((err1**2 + err2**2 + err3**2) / 3.0_rk)

        call ut%test(ti)%check(name="B-spline volume least-squares fit", group="core_volume", &
            res=rms, expected=0.0_rk, tol=1e-6_rk)
        ti = ti + 1
    end subroutine check_bspline_volume_least_squares

    subroutine check_unclamped_domain(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: nonopen
        real(rk), allocatable :: Xc_nonopen(:,:), Xt_nonopen(:), Tgc_nonopen(:), dTgc_nonopen(:,:)
        real(rk) :: knot_nonopen(7), pt(3)
        integer :: ii, jj, kk, idx

        allocate(Xc_nonopen(64, 3), source=0.0_rk)
        do kk = 1, 4
            do jj = 1, 4
                do ii = 1, 4
                    idx = ((kk - 1)*4 + jj - 1)*4 + ii
                    Xc_nonopen(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), real(kk - 1, rk)]
                end do
            end do
        end do
        knot_nonopen = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        call nonopen%define(knot_nonopen, knot_nonopen, knot_nonopen, Xc_nonopen, degree=[2, 2, 2])
        call nonopen%sample(counts=[3, 3, 3])
        Xt_nonopen = nonopen%parameters(1)
        call ut%test(ti)%check(name="unclamped volume degree", group="core_volume", &
            res=nonopen%degree(), expected=[2, 2, 2])
        ti = ti + 1

        call ut%test(ti)%check(name="unclamped volume control-net shape", group="core_volume", &
            res=nonopen%control_count(), expected=[4, 4, 4])
        ti = ti + 1

        call ut%test(ti)%check(name="unclamped volume active domain", group="core_volume", &
            res=[Xt_nonopen(1), Xt_nonopen(size(Xt_nonopen))], expected=[2.0_rk, 4.0_rk], tol=1e-5_rk)
        ti = ti + 1

        pt = [2.5_rk, 3.0_rk, 3.5_rk]
        call nonopen%basis(pt, Tgc_nonopen)
        call ut%test(ti)%check(name="unclamped volume partition of unity", group="core_volume", &
            res=sum(Tgc_nonopen), expected=1.0_rk, tol=1e-5_rk)
        ti = ti + 1

        pt = [2.5_rk, 4.5_rk, 3.0_rk]
        call nonopen%basis(pt, Tgc_nonopen)
        call ut%test(ti)%check(name="inactive unclamped volume span basis", group="core_volume", &
            res=sum(Tgc_nonopen), expected=0.0_rk, tol=1e-5_rk)
        ti = ti + 1

        pt = [2.5_rk, 3.0_rk, 3.5_rk]
        call nonopen%derivative(pt, dTgc_nonopen, Tgc_nonopen, elem=[0, 65])
        call ut%test(ti)%check(name="out-of-domain unclamped volume derivatives", group="core_volume", &
            res=max(maxval(abs(Tgc_nonopen)), maxval(abs(dTgc_nonopen))), expected=0.0_rk, tol=1e-5_rk)
        ti = ti + 1
    end subroutine check_unclamped_domain

    subroutine check_out_of_domain_volume_geometry(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: rational
        real(rk), allocatable :: Xc_out(:,:), Wc_out(:), Xg_out(:), Tgc_out(:)
        real(rk) :: kout(4)
        integer :: ii, jj, kk, idx

        allocate(Xc_out(8, 3), Wc_out(8))
        do kk = 1, 2
            do jj = 1, 2
                do ii = 1, 2
                    idx = ((kk - 1)*2 + jj - 1)*2 + ii
                    Xc_out(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), real(kk - 1, rk)]
                end do
            end do
        end do
        Wc_out = 1.0_rk
        Wc_out(2) = 0.9_rk
        kout = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        call rational%define(kout, kout, kout, Xc_out, Wc_out)
        Xg_out = rational%evaluate([-0.25_rk, 0.0_rk, 0.0_rk])
        call rational%basis([-0.25_rk, 0.0_rk, 0.0_rk], Tgc_out)

        call ut%test(ti)%check(name="out-of-domain volume geometry", group="core_volume", &
            res=all(abs(Xg_out) <= 1e-5_rk), expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="out-of-domain volume basis", group="core_volume", &
            res=all(abs(Tgc_out) <= 1e-5_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_out_of_domain_volume_geometry

    subroutine check_repeated_knots(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: repeated
        real(rk), allocatable :: Xc_repeated(:,:), Xt_repeated(:), Tgc_repeated(:)
        real(rk) :: knot_repeated(9), pt(3)
        integer :: ii, jj, kk, idx

        allocate(Xc_repeated(216, 3), source=0.0_rk)
        do kk = 1, 6
            do jj = 1, 6
                do ii = 1, 6
                    idx = ii + 6*((jj - 1) + 6*(kk - 1))
                    Xc_repeated(idx,:) = [real(ii - 1, rk), real(jj - 1, rk), real(kk - 1, rk)]
                end do
            end do
        end do
        knot_repeated = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 3.0_rk, 3.0_rk, 4.0_rk, 6.0_rk, 9.0_rk]
        call repeated%define(knot_repeated, knot_repeated, knot_repeated, Xc_repeated, degree=[2, 2, 2])
        call repeated%sample(counts=[4, 4, 4])
        Xt_repeated = repeated%parameters(1)
        call ut%test(ti)%check(name="repeated-knot volume active domain", group="core_volume", &
            res=[Xt_repeated(1), Xt_repeated(size(Xt_repeated))], expected=[2.0_rk, 4.0_rk], tol=1.0e-10_rk)
        ti = ti + 1

        pt = [2.5_rk, 3.25_rk, 3.75_rk]
        call repeated%basis(pt, Tgc_repeated)
        call ut%test(ti)%check(name="repeated-knot volume partition of unity", group="core_volume", &
            res=sum(Tgc_repeated), expected=1.0_rk, tol=1.0e-10_rk)
        ti = ti + 1
    end subroutine check_repeated_knots

    subroutine check_uniform_weight_scaling_volume(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: volume_ref, volume_scaled
        real(rk) :: pt(3)
        real(rk) :: W_scale(8)
        real(rk), allocatable :: Xg_ref(:), Xg_scaled(:), T_ref(:), T_scaled(:), dT_ref(:,:), dT_scaled(:,:)

        W_scale = [1.0_rk, 0.7_rk, 1.3_rk, 0.9_rk, 1.1_rk, 0.8_rk, 1.2_rk, 0.6_rk]
        pt = [0.37_rk, 0.61_rk, 0.29_rk]

        call volume_ref%define(reference_knots, reference_knots, reference_knots, unit_points, W_scale)
        call volume_scaled%define(reference_knots, reference_knots, reference_knots, unit_points, 1.0e-20_rk*W_scale)
        Xg_ref = volume_ref%evaluate(pt)
        Xg_scaled = volume_scaled%evaluate(pt)
        call volume_ref%derivative(pt, dT_ref, T_ref)
        call volume_scaled%derivative(pt, dT_scaled, T_scaled)

        call ut%test(ti)%check(name="uniform weight scaling volume invariance", group="core_volume", &
            res=maxval(abs(Xg_ref - Xg_scaled)) <= 1.0e-10_rk .and. maxval(abs(T_ref - T_scaled)) <= 1.0e-10_rk .and. &
                maxval(abs(dT_ref - dT_scaled)) <= 1.0e-10_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_uniform_weight_scaling_volume

    subroutine check_derivative_differences(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: patch
        real(rk), allocatable :: Wc_fd(:), T0(:), Tm(:), Tp(:), dT0(:,:), dTm(:,:), dTp(:,:)
        real(rk), allocatable :: d2T0(:,:), d2Tm(:,:), d2Tp(:,:), cfd(:,:), cfd2(:,:)
        real(rk) :: h, pt(3), pm(3), pp(3)
        integer :: dir, variant
        character(8) :: label

        allocate(Wc_fd(64), source=1.0_rk)
        Wc_fd(10) = 0.5_rk
        h = 1.0e-6_rk
        pt = [0.5_rk, 0.3_rk, 0.7_rk]
        do variant = 1, 2
            if (variant == 1) then
                call patch%box(lengths=[2.0_rk, 4.0_rk, 8.0_rk], counts=[4,4,4], weights=Wc_fd)
                label = "NURBS"
            else
                call patch%clear()
                call patch%box(lengths=[2.0_rk, 4.0_rk, 8.0_rk], counts=[4,4,4])
                label = "B-spline"
            end if
            call patch%derivative2(parameters=pt, d2Tgc=d2T0, dTgc=dT0, Tgc=T0)
            if (variant == 1) then
                allocate(cfd, mold=dT0)
                allocate(cfd2, mold=d2T0)
            end if
            do dir = 1, 3
                pm = pt
                pp = pt
                pm(dir) = pm(dir) - h
                pp(dir) = pp(dir) + h
                call patch%derivative2(parameters=pm, d2Tgc=d2Tm, dTgc=dTm, Tgc=Tm)
                call patch%derivative2(parameters=pp, d2Tgc=d2Tp, dTgc=dTp, Tgc=Tp)
                cfd(:,dir) = (Tp - Tm)/(2.0_rk*h)
                cfd2(:,dir) = reshape((dTp - dTm)/(2.0_rk*h), [size(d2T0,1)])
            end do
            call ut%test(ti)%check(name=trim(label)//" volume first-derivative finite difference", group="core_volume", &
                res=norm2(cfd - dT0), expected=0.0_rk, tol=1.0e-7_rk)
            ti = ti + 1

            call ut%test(ti)%check(name=trim(label)//" volume second-derivative finite difference", group="core_volume", &
                res=norm2(cfd2 - d2T0), expected=0.0_rk, tol=1.0e-6_rk)
            ti = ti + 1
        end do
    end subroutine check_derivative_differences

    subroutine check_unclamped_refinement(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: volume_ref
        real(rk), allocatable :: Xc_ref(:,:), Xg_ref(:,:), Xt1_after(:), Xt2_after(:), Xt3_after(:)
        real(rk) :: knot_ref(7), Xt_ref(3)
        integer :: ii, jj, kk, idx

        allocate(Xc_ref(64, 3), source=0.0_rk)
        do kk = 1, 4
            do jj = 1, 4
                do ii = 1, 4
                    idx = ii + 4*((jj - 1) + 4*(kk - 1))
                    Xc_ref(idx, 1) = real(ii - 1, rk)
                    Xc_ref(idx, 2) = real(jj - 1, rk)
                    Xc_ref(idx, 3) = real(kk - 1, rk) + 0.05_rk*real((ii - 1)*(jj - 1), rk)
                end do
            end do
        end do
        knot_ref = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        Xt_ref = [2.0_rk, 3.0_rk, 4.0_rk]
        call volume_ref%define(knot_ref, knot_ref, knot_ref, Xc_ref, degree=[2, 2, 2])
        call volume_ref%sample(u=Xt_ref, v=Xt_ref, w=Xt_ref)
        Xg_ref = volume_ref%samples()
        call volume_ref%insert_knots(1, [2.5_rk], [1])
        call volume_ref%insert_knots(2, [3.0_rk], [1])
        call volume_ref%insert_knots(3, [3.5_rk], [1])
        call volume_ref%sample(u=Xt_ref, v=Xt_ref, w=Xt_ref)
        call ut%test(ti)%check(name="volume knot insertion geometry preservation", group="core_volume", &
            res=maxval(abs(volume_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call volume_ref%remove_knots(1, [2.5_rk], [1])
        call volume_ref%remove_knots(2, [3.0_rk], [1])
        call volume_ref%remove_knots(3, [3.5_rk], [1])
        call volume_ref%sample(u=Xt_ref, v=Xt_ref, w=Xt_ref)
        call ut%test(ti)%check(name="volume insertion-removal geometry preservation", group="core_volume", &
            res=maxval(abs(volume_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call volume_ref%elevate_degree(1, 1)
        call volume_ref%elevate_degree(2, 1)
        call volume_ref%elevate_degree(3, 1)
        call volume_ref%sample(counts=[3, 3, 3])
        Xt1_after = volume_ref%parameters(1)
        Xt2_after = volume_ref%parameters(2)
        Xt3_after = volume_ref%parameters(3)
        call ut%test(ti)%check(name="elevated volume direction-one domain", group="core_volume", &
            res=[Xt1_after(1), Xt1_after(size(Xt1_after))], expected=[2.0_rk, 4.0_rk], tol=1.0e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="elevated volume direction-two domain", group="core_volume", &
            res=[Xt2_after(1), Xt2_after(size(Xt2_after))], expected=[2.0_rk, 4.0_rk], tol=1.0e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="elevated volume direction-three domain", group="core_volume", &
            res=[Xt3_after(1), Xt3_after(size(Xt3_after))], expected=[2.0_rk, 4.0_rk], tol=1.0e-10_rk)
        ti = ti + 1

        call volume_ref%sample(u=Xt_ref, v=Xt_ref, w=Xt_ref)
        call ut%test(ti)%check(name="volume degree elevation geometry preservation", group="core_volume", &
            res=maxval(abs(volume_ref%samples() - Xg_ref)), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="elevated volume degree", group="core_volume", &
            res=volume_ref%degree(), expected=[3, 3, 3])
        ti = ti + 1
    end subroutine check_unclamped_refinement

    subroutine check_refinement_maps(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: sh0, shr, shfd, shb
        real(rk), allocatable :: Xc_s(:,:), Wc_s(:), Xc0(:,:), Xp(:,:), Xm(:,:)
        real(rk), allocatable :: Xcp_vec(:), Xcm_vec(:), knot1_s(:), knot2_s(:), knot3_s(:)
        real(rk), allocatable :: S1(:,:), S2(:,:), S3(:,:), S4(:,:), S5(:,:), S6(:,:), Bs(:,:), B(:,:), Bdirect(:,:), Bfd(:,:)
        real(rk), allocatable :: u1(:), u2(:), u3(:)
        integer, allocatable :: r1(:), r2(:), r3(:)
        real(rk) :: rel_err
        integer :: ncoord, nc0, ndof_old, ndof_new, idx, ic, dc

        allocate(Xc_s(8,3), Wc_s(8), knot1_s(4), knot2_s(4), knot3_s(4))
        Xc_s(1,:) = [ 2.5_rk, -2.5_rk,  2.5_rk]
        Xc_s(2,:) = [ 2.5_rk, -2.5_rk, -2.5_rk]
        Xc_s(3,:) = [-2.5_rk, -2.5_rk,  2.5_rk]
        Xc_s(4,:) = [-2.5_rk, -2.5_rk, -2.5_rk]
        Xc_s(5,:) = [ 2.5_rk,  2.5_rk,  2.5_rk]
        Xc_s(6,:) = [ 2.5_rk,  2.5_rk, -2.5_rk]
        Xc_s(7,:) = [-2.5_rk,  2.5_rk,  2.5_rk]
        Xc_s(8,:) = [-2.5_rk,  2.5_rk, -2.5_rk]
        Wc_s = 1.0_rk
        Wc_s(2) = 0.5_rk
        knot1_s = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot2_s = knot1_s
        knot3_s = knot1_s
        call shr%define(knot1_s, knot2_s, knot3_s, Xc_s, Wc_s)
        sh0 = shr
        Xc0 = sh0%control_points()
        ncoord = size(Xc0,2)
        nc0 = size(Xc0,1)
        ndof_old = nc0*ncoord
        call shr%elevate_degree(1, 4, scalar_map=S1)
        call shb%define(sh0%knots(1), sh0%knots(2), sh0%knots(3), Xc0, sh0%stored_weights())
        call shb%elevate_degree(1, 4, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="volume direction-one degree-elevation map", group="core_volume", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S1, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call shr%elevate_degree(2, 3, scalar_map=S2)
        call shb%elevate_degree(2, 3, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="volume direction-two degree-elevation map", group="core_volume", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S2, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call shr%elevate_degree(3, 2, scalar_map=S3)
        call shb%elevate_degree(3, 2, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="volume direction-three degree-elevation map", group="core_volume", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S3, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        u1 = cad_grid%linspace(0.0_rk, 1.0_rk, 4)
        u1 = u1(2:3)
        u2 = cad_grid%linspace(0.0_rk, 1.0_rk, 5)
        u2 = u2(2:4)
        u3 = cad_grid%linspace(0.0_rk, 1.0_rk, 6)
        u3 = u3(2:5)
        allocate(r1(size(u1)), source=2)
        allocate(r2(size(u2)), source=1)
        allocate(r3(size(u3)), source=2)
        call shr%insert_knots(1, u1, r1, scalar_map=S4)
        call shb%insert_knots(1, u1, r1, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="volume direction-one knot-insertion map", group="core_volume", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S4, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call shr%insert_knots(2, u2, r2, scalar_map=S5)
        call shb%insert_knots(2, u2, r2, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="volume direction-two knot-insertion map", group="core_volume", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S5, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        call shr%insert_knots(3, u3, r3, scalar_map=S6)
        call shb%insert_knots(3, u3, r3, coordinate_map=Bdirect)
        call ut%test(ti)%check(name="volume direction-three knot-insertion map", group="core_volume", &
            res=maxval(abs(Bdirect - algebra%kron_eye(S6, ncoord))), expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1

        Bs = matmul(S6, matmul(S5, matmul(S4, matmul(S3, matmul(S2, S1)))))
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
            call shfd%define(sh0%knots(1), sh0%knots(2), sh0%knots(3), Xp, sh0%stored_weights())
            call shfd%elevate_degree(1, 4)
            call shfd%elevate_degree(2, 3)
            call shfd%elevate_degree(3, 2)
            call shfd%insert_knots(1, u1, r1)
            call shfd%insert_knots(2, u2, r2)
            call shfd%insert_knots(3, u3, r3)
            Xcp_vec = reshape(transpose(shfd%control_points()), [ndof_new])
            call shfd%define(sh0%knots(1), sh0%knots(2), sh0%knots(3), Xm, sh0%stored_weights())
            call shfd%elevate_degree(1, 4)
            call shfd%elevate_degree(2, 3)
            call shfd%elevate_degree(3, 2)
            call shfd%insert_knots(1, u1, r1)
            call shfd%insert_knots(2, u2, r2)
            call shfd%insert_knots(3, u3, r3)
            Xcm_vec = reshape(transpose(shfd%control_points()), [ndof_new])
            Bfd(:,idx) = (Xcp_vec - Xcm_vec) * 5.0e4_rk
        end do
        rel_err = norm2(Bfd - B)/norm2(Bfd)
        call ut%test(ti)%check(name="volume refinement-map finite difference", group="core_volume", &
            res=rel_err, expected=0.0_rk, tol=1.0e-7_rk)
        ti = ti + 1
    end subroutine check_refinement_maps

    subroutine check_zero_iteration_volume_outputs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: vproj
        real(rk) :: Xproj(8,3), Xt_out(3), Xg_out(3)

        Xproj(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xproj(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xproj(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xproj(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xproj(5,:) = [0.0_rk, 0.0_rk, 1.0_rk]
        Xproj(6,:) = [1.0_rk, 0.0_rk, 1.0_rk]
        Xproj(7,:) = [0.0_rk, 1.0_rk, 1.0_rk]
        Xproj(8,:) = [1.0_rk, 1.0_rk, 1.0_rk]
        call vproj%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xproj)
        call vproj%closest_point([0.2_rk, 0.3_rk, 0.4_rk], 1.0e-12_rk, 0, Xt_out, Xg_out)

        call ut%test(ti)%check(name="zero-iteration volume projection outputs", group="core_volume", &
            res=all(Xt_out >= 0.0_rk .and. Xt_out <= 1.0_rk) .and. all(ieee_is_finite(Xg_out)), expected=.true.)
        ti = ti + 1
    end subroutine check_zero_iteration_volume_outputs

    subroutine check_definition_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: vbad, vmod, viges, vstate, vdegree1, vdegree2, vatomic
        real(rk) :: Xbad(8,3), Xnew(12,3), Wbad(8), Wbad12(12), Wgood(8), Wstate(8)
        real(rk), allocatable :: Xkeep(:,:)
        logical :: rejected
        integer :: preserved

        Xbad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xbad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xbad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xbad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xbad(5,:) = [0.0_rk, 0.0_rk, 1.0_rk]
        Xbad(6,:) = [1.0_rk, 0.0_rk, 1.0_rk]
        Xbad(7,:) = [0.0_rk, 1.0_rk, 1.0_rk]
        Xbad(8,:) = [1.0_rk, 1.0_rk, 1.0_rk]
        Xnew(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xnew(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xnew(3,:) = [2.0_rk, 0.0_rk, 0.0_rk]
        Xnew(4,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xnew(5,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xnew(6,:) = [2.0_rk, 1.0_rk, 0.0_rk]
        Xnew(7,:) = [0.0_rk, 0.0_rk, 1.0_rk]
        Xnew(8,:) = [1.0_rk, 0.0_rk, 1.0_rk]
        Xnew(9,:) = [2.0_rk, 0.0_rk, 1.0_rk]
        Xnew(10,:) = [0.0_rk, 1.0_rk, 1.0_rk]
        Xnew(11,:) = [1.0_rk, 1.0_rk, 1.0_rk]
        Xnew(12,:) = [2.0_rk, 1.0_rk, 1.0_rk]
        Wbad = 1.0_rk
        Wbad(2) = 0.0_rk
        Wbad12 = 1.0_rk
        Wbad12(2) = 0.0_rk
        Wgood = 1.0_rk
        call vbad%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wbad)
        call ut%test(ti)%check(name="volume rejects nonpositive weights", group="core_volume", &
            res=vbad%err%ok, expected=.false.)
        ti = ti + 1

        call ut%test(ti)%check(name="invalid-weight volume rational state", group="core_volume", &
            res=vbad%is_rational(), expected=.false.)
        ti = ti + 1

        call vmod%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wgood)
        call vmod%set_weights(0.5_rk, 1)
        call ut%test(ti)%check(name="modified volume rational state", group="core_volume", &
            res=vmod%is_rational(), expected=.true.)
        ti = ti + 1

        call vmod%set_weights(1.0_rk, 1)
        call ut%test(ti)%check(name="restored uniform volume rational state", group="core_volume", &
            res=vmod%is_rational(), expected=.false.)
        ti = ti + 1

        call vmod%set_weights(-1.0_rk, 1)
        call ut%test(ti)%check(name="volume rejects negative weight modification", group="core_volume", &
            res=vmod%err%ok, expected=.false.)
        ti = ti + 1

        call viges%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad)
        call viges%export_iges(output_dir//"forcad_volume_unsupported.iges")
        call ut%test(ti)%check(name="unsupported volume IGES export rejection", group="core_volume", &
            res=viges%err%ok, expected=.false.)
        ti = ti + 1

        Wstate = 1.0_rk
        Wstate(2) = 0.5_rk
        call vstate%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call vstate%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad)
        call ut%test(ti)%check(name="unweighted volume reset clears rational state", group="core_volume", &
            res=vstate%is_rational(), expected=.false.)
        ti = ti + 1

        call vdegree1%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, degree=[1, 1])
        call ut%test(ti)%check(name="volume rejects incomplete degree vector", group="core_volume", &
            res=vdegree1%err%ok, expected=.false.)
        ti = ti + 1

        call vdegree2%define([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], &
            [1, 1], [-1, -1], [-1, -1], [-1, -1])
        call ut%test(ti)%check(name="volume rejects inconsistent parameter metadata", group="core_volume", &
            res=vdegree2%err%ok, expected=.false.)
        ti = ti + 1

        call vatomic%define([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xbad, Wstate)
        call vatomic%define([0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xnew, Wbad12, degree=[2, 1, 1])
        rejected = .not. vatomic%err%ok
        call vatomic%err%reset()
        preserved = 0
        if (rejected .and. all(vatomic%control_count() == [2, 2, 2]) .and. all(vatomic%degree() == [1, 1, 1])) then
            Xkeep = vatomic%control_points()
            if (size(Xkeep, 1) == size(Xbad, 1) .and. size(Xkeep, 2) == size(Xbad, 2)) then
                if (maxval(abs(Xkeep - Xbad)) <= 1.0e-12_rk .and. vatomic%is_rational()) preserved = 1
            end if
        end if
        call ut%test(ti)%check(name="failed volume reset preserves object state", group="core_volume", &
            res=preserved, expected=1)
        ti = ti + 1
    end subroutine check_definition_validation

    subroutine check_rejected_refinement(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: vinsert, vremove, velev
        real(rk) :: knot_bad(4), Xc_bad(8,3)

        knot_bad = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        Xc_bad = 0.0_rk
        Xc_bad(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        Xc_bad(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        Xc_bad(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        Xc_bad(5,:) = [0.0_rk, 0.0_rk, 1.0_rk]
        Xc_bad(6,:) = [1.0_rk, 0.0_rk, 1.0_rk]
        Xc_bad(7,:) = [0.0_rk, 1.0_rk, 1.0_rk]
        Xc_bad(8,:) = [1.0_rk, 1.0_rk, 1.0_rk]
        call vinsert%define(knot_bad, knot_bad, knot_bad, Xc_bad)
        call vinsert%insert_knots(1, [0.5_rk], [3])
        call ut%test(ti)%check(name="volume rejects excessive knot insertion", group="core_volume", &
            res=vinsert%err%ok, expected=.false.)
        ti = ti + 1

        call vremove%define(knot_bad, knot_bad, knot_bad, Xc_bad)
        call vremove%remove_knots(1, [0.5_rk], [1])
        call ut%test(ti)%check(name="volume rejects absent knot removal", group="core_volume", &
            res=vremove%err%ok, expected=.false.)
        ti = ti + 1

        call velev%define(knot_bad, knot_bad, knot_bad, Xc_bad)
        call velev%elevate_degree(1, -1)
        call ut%test(ti)%check(name="volume rejects negative degree elevation", group="core_volume", &
            res=velev%err%ok, expected=.false.)
        ti = ti + 1
    end subroutine check_rejected_refinement

    subroutine check_unset_queries(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: vempty
        integer, allocatable :: ivals(:)
        real(rk), allocatable :: rvals(:), rmat(:,:)

        ivals = vempty%multiplicity(1)
        call ut%test(ti)%check(name="unset volume multiplicity getter", group="core_volume", &
            res=size(ivals), expected=0)
        ti = ti + 1

        ivals = vempty%continuity(2)
        call ut%test(ti)%check(name="unset volume continuity getter", group="core_volume", &
            res=size(ivals), expected=0)
        ti = ti + 1

        ivals = vempty%multiplicity(4)
        call ut%test(ti)%check(name="volume invalid-direction multiplicity getter", group="core_volume", &
            res=size(ivals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="volume invalid-direction control-count getter", group="core_volume", &
            res=vempty%control_count(4), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="volume invalid-direction degree getter", group="core_volume", &
            res=vempty%degree(4), expected=0)
        ti = ti + 1

        rmat = vempty%control_points()
        call ut%test(ti)%check(name="unset volume control-net getter", group="core_volume", &
            res=size(rmat), expected=0)
        ti = ti + 1

        rvals = vempty%control_points(1)
        call ut%test(ti)%check(name="unset volume control-point getter", group="core_volume", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset volume control-coordinate getter", group="core_volume", &
            res=vempty%control_points(1, 1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        rmat = vempty%samples()
        call ut%test(ti)%check(name="unset volume geometry getter", group="core_volume", &
            res=size(rmat), expected=0)
        ti = ti + 1

        rvals = vempty%samples(1)
        call ut%test(ti)%check(name="unset volume geometry-point getter", group="core_volume", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset volume geometry-coordinate getter", group="core_volume", &
            res=vempty%samples(1, 1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        rvals = vempty%stored_weights()
        call ut%test(ti)%check(name="unset volume weight-vector getter", group="core_volume", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset volume weight getter", group="core_volume", &
            res=vempty%weight(1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        rvals = vempty%parameters(1)
        call ut%test(ti)%check(name="unset volume parameter-vector getter", group="core_volume", &
            res=size(rvals), expected=0)
        ti = ti + 1

        rvals = vempty%parameters(4)
        call ut%test(ti)%check(name="volume invalid-direction parameter getter", group="core_volume", &
            res=size(rvals), expected=0)
        ti = ti + 1

        rvals = vempty%knots(1)
        call ut%test(ti)%check(name="unset volume knot-vector getter", group="core_volume", &
            res=size(rvals), expected=0)
        ti = ti + 1

        rvals = vempty%knots(4)
        call ut%test(ti)%check(name="volume invalid-direction knot-vector getter", group="core_volume", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset volume knot getter", group="core_volume", &
            res=vempty%knots(1, 1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="volume invalid-direction knot getter", group="core_volume", &
            res=vempty%knots(4, 1), expected=0.0_rk, tol=1.0e-12_rk)
        ti = ti + 1

        rvals = vempty%evaluate([0.0_rk, 0.0_rk, 0.0_rk])
        call ut%test(ti)%check(name="unset volume geometry computation", group="core_volume", &
            res=size(rvals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="unset volume geometry-grid shape", group="core_volume", &
            res=vempty%sample_count(), expected=[0, 0, 0])
        ti = ti + 1

        call ut%test(ti)%check(name="unset volume control-net shape", group="core_volume", &
            res=vempty%control_count(), expected=[0, 0, 0])
        ti = ti + 1

        call ut%test(ti)%check(name="unset volume degree vector", group="core_volume", &
            res=vempty%degree(), expected=[0, 0, 0])
        ti = ti + 1

        ivals = vempty%element_faces(1, 7)
        call ut%test(ti)%check(name="volume invalid-face element connectivity", group="core_volume", &
            res=size(ivals), expected=0)
        ti = ti + 1

        ivals = vempty%control_faces(1, 7)
        call ut%test(ti)%check(name="volume invalid-face control connectivity", group="core_volume", &
            res=size(ivals), expected=0)
        ti = ti + 1

        ivals = vempty%sample_faces(1, 7)
        call ut%test(ti)%check(name="volume invalid-face geometry connectivity", group="core_volume", &
            res=size(ivals), expected=0)
        ti = ti + 1

        call ut%test(ti)%check(name="volume invalid-face degree", group="core_volume", &
            res=vempty%face_degree(7), expected=[0, 0, 0])
        ti = ti + 1
    end subroutine check_unset_queries

    subroutine check_derivative_orders(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: volume_derivative_order_000(3) = [0,0,0]
        integer, parameter :: volume_derivative_order_101(3) = [1,0,1]
        integer, parameter :: volume_derivative_order_221(3) = [2,2,1]
        type(volume_t) :: rational_order, bspline_order, active_volume, empty_active
        real(rk) :: Xc_order(8,3), Wc_order(8), expected_order(8), magnitude
        real(rk) :: Xc_active(12,3), Wc_active(12)
        real(rk), allocatable :: Dgc_order(:), Dgc_order_vector(:,:), Dgc_bspline(:)
        real(rk), allocatable :: Dgc_active(:), Dgc_active_vector(:,:), Dgc_dense_active(:), Dgc_reconstructed(:), Dgc_empty(:)
        integer, allocatable :: first_vector(:,:)
        integer :: first_active(3), l1, l2, l3, i1, i2, i3

        Xc_order = 0.0_rk
        Wc_order = [1.0_rk,2.0_rk,3.0_rk,6.0_rk,4.0_rk,8.0_rk,12.0_rk,24.0_rk]
        call rational_order%define(&
            knots_u = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knots_v = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knots_w = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            points    = Xc_order,&
            weights    = Wc_order)
        call bspline_order%define(&
            knots_u = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knots_v = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knots_w = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            points    = Xc_order)
        magnitude = 192.0_rk/((1.25_rk**3)*(1.8_rk**3)*(1.6_rk**2))
        expected_order = [-magnitude,magnitude,magnitude,-magnitude,magnitude,-magnitude,-magnitude,magnitude]
        call rational_order%derivative_order(&
            parameters    = [0.25_rk,0.4_rk,0.2_rk],&
            order = volume_derivative_order_221,&
            Dgc   = Dgc_order)
        call ut%test(ti)%check(name="rational volume mixed derivative", group="core_volume", &
            res=Dgc_order, expected=expected_order, tol=1024.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call rational_order%derivative_order(&
            order = volume_derivative_order_221,&
            Dgc   = Dgc_order_vector,&
            u   = [0.25_rk,0.5_rk],&
            v   = [0.4_rk],&
            w   = [0.2_rk])
        call ut%test(ti)%check(name="rational volume vector derivative", group="core_volume", &
            res=Dgc_order_vector(1,:), expected=expected_order, tol=1024.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call rational_order%derivative_order_active(&
            parameters           = [0.25_rk,0.4_rk,0.2_rk],&
            order        = volume_derivative_order_221,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        call ut%test(ti)%check(name="active rational volume mixed derivative", group="core_volume", &
            res=Dgc_active, expected=expected_order, tol=1024.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call ut%test(ti)%check(name="active volume first basis indices", group="core_volume", &
            res=first_active, expected=[1,1,1])
        ti = ti + 1

        call rational_order%derivative_order_active(&
            u          = [0.25_rk,0.5_rk],&
            v          = [0.4_rk],&
            w          = [0.2_rk],&
            order        = volume_derivative_order_221,&
            first_active = first_vector,&
            Dgc          = Dgc_active_vector)
        call ut%test(ti)%check(name="active volume vector derivative ordering", group="core_volume", &
            res=Dgc_active_vector(:,1), expected=expected_order, tol=1024.0_rk*epsilon(1.0_rk)*magnitude)
        ti = ti + 1

        call bspline_order%derivative_order(&
            parameters    = [0.25_rk,0.4_rk,0.2_rk],&
            order = volume_derivative_order_221,&
            Dgc   = Dgc_bspline)
        call ut%test(ti)%check(name="B-spline volume derivative above degree", group="core_volume", &
            res=Dgc_bspline, expected=[0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], tol=32.0_rk*epsilon(1.0_rk))
        ti = ti + 1

        Xc_active = 0.0_rk
        Wc_active = [1.0_rk,1.1_rk,0.9_rk,1.3_rk,0.8_rk,1.2_rk,0.7_rk,1.4_rk,1.05_rk,0.95_rk,1.25_rk,0.85_rk]
        call active_volume%define(&
            knots_u = [0.0_rk,0.0_rk,0.35_rk,1.0_rk,1.0_rk],&
            knots_v = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            knots_w = [0.0_rk,0.0_rk,1.0_rk,1.0_rk],&
            points    = Xc_active,&
            weights    = Wc_active)
        call active_volume%derivative_order(&
            parameters    = [0.8_rk,0.4_rk,0.2_rk],&
            order = volume_derivative_order_101,&
            Dgc   = Dgc_dense_active)
        call active_volume%derivative_order_active(&
            parameters           = [0.8_rk,0.4_rk,0.2_rk],&
            order        = volume_derivative_order_101,&
            first_active = first_active,&
            Dgc          = Dgc_active)
        allocate(Dgc_reconstructed(size(Dgc_dense_active)), source=0.0_rk)
        do l3 = 0, 1
            do l2 = 0, 1
                do l1 = 0, 1
                    i1 = first_active(1) + l1
                    i2 = first_active(2) + l2
                    i3 = first_active(3) + l3
                    Dgc_reconstructed(i1+3*((i2-1)+2*(i3-1))) = Dgc_active(l1+1+2*(l2+2*l3))
                end do
            end do
        end do
        call ut%test(ti)%check(name="active volume derivative reconstruction", group="core_volume", &
            res=Dgc_reconstructed, &
            expected=Dgc_dense_active, tol=512.0_rk*epsilon(1.0_rk)*max(1.0_rk,maxval(abs(Dgc_dense_active))))
        ti = ti + 1

        call ut%test(ti)%check(name="active volume derivative storage reduction", group="core_volume", &
            res=size(Dgc_active) < size(Dgc_dense_active), expected=.true.)
        ti = ti + 1

        call empty_active%derivative_order_active(&
            parameters           = [0.5_rk,0.5_rk,0.5_rk],&
            order        = volume_derivative_order_000,&
            first_active = first_active,&
            Dgc          = Dgc_empty)
        call ut%test(ti)%check(name="unset volume active derivative", group="core_volume", &
            res=size(Dgc_empty), expected=0)
        ti = ti + 1
    end subroutine check_derivative_orders

    subroutine check_element_invariants(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: HESSIAN_TOL = 4096.0_rk*epsilon(1.0_rk)

        integer, parameter :: volume_quadrature_order_101(3) = [1,0,1]
        integer, parameter :: volume_quadrature_order_111(3) = [1,1,1]
        type(volume_t) :: volume_hessian
        real(rk) :: hessian_knot(6), hessian_Xc(27,3), hessian_Wc(27), dV, u, v, w
        real(rk), allocatable :: T(:), dT_dX(:,:), d2T_dX2(:,:,:)
        integer :: ii, jj, kk, point

        hessian_knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        do kk = 1, 3
            do jj = 1, 3
                do ii = 1, 3
                    point = (kk-1)*9 + (jj-1)*3 + ii
                    hessian_Xc(point,:) = [&
                        real(ii-1,rk),&
                        1.5_rk*real(jj-1,rk),&
                        2.0_rk*real(kk-1,rk)]
                    hessian_Wc(point) = 1.0_rk + 0.01_rk*real(ii-1,rk) + &
                        0.02_rk*real(jj-1,rk) + 0.03_rk*real(kk-1,rk)
                end do
            end do
        end do
        call volume_hessian%define(&
            knots_u  = hessian_knot,&
            knots_v  = hessian_knot,&
            knots_w  = hessian_knot,&
            points     = hessian_Xc,&
            degree = [2,2,2])
        call volume_hessian%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dV          = dV,&
            quadrature_order      = volume_quadrature_order_111)
        call ut%test(ti)%check(name="ansatz Hessian diagnostic", group="core_volume", &
            res=volume_hessian%err%ok, expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian xx scaling", group="core_volume", &
            res=d2T_dX2(1,1,1), expected=1.0_rk/32.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian xy scaling", group="core_volume", &
            res=d2T_dX2(1,1,2), expected=1.0_rk/24.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian xz scaling", group="core_volume", &
            res=d2T_dX2(1,1,3), expected=1.0_rk/32.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian yy scaling", group="core_volume", &
            res=d2T_dX2(1,2,2), expected=1.0_rk/72.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian yz scaling", group="core_volume", &
            res=d2T_dX2(1,2,3), expected=1.0_rk/48.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian zz scaling", group="core_volume", &
            res=d2T_dX2(1,3,3), expected=1.0_rk/128.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian partition", group="core_volume", &
            res=maxval(abs(sum(d2T_dX2,dim=1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz Hessian symmetry", group="core_volume", &
            res=maxval(abs(d2T_dX2(:,1,2)-d2T_dX2(:,2,1))) + maxval(abs(d2T_dX2(:,1,3)-d2T_dX2(:,3,1))) + &
                maxval(abs(d2T_dX2(:,2,3)-d2T_dX2(:,3,2))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="ansatz positive measure", group="core_volume", &
            res=dV > 0.0_rk, expected=.true.)
        ti = ti + 1

        call volume_hessian%clear()
        call volume_hessian%define(&
            knots_u  = hessian_knot,&
            knots_v  = hessian_knot,&
            knots_w  = hessian_knot,&
            points     = hessian_Xc,&
            weights     = hessian_Wc,&
            degree = [2,2,2])
        call volume_hessian%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dV          = dV,&
            quadrature_order      = volume_quadrature_order_111)
        call ut%test(ti)%check(name="rational ansatz partition", group="core_volume", &
            res=sum(T), expected=1.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz gradient partition", group="core_volume", &
            res=maxval(abs(sum(dT_dX,dim=1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz Hessian partition", group="core_volume", &
            res=maxval(abs(sum(d2T_dX2,dim=1))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz Hessian symmetry", group="core_volume", &
            res=maxval(abs(d2T_dX2(:,1,2)-d2T_dX2(:,2,1))) + maxval(abs(d2T_dX2(:,1,3)-d2T_dX2(:,3,1))) + &
                maxval(abs(d2T_dX2(:,2,3)-d2T_dX2(:,3,2))), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="rational ansatz chain rule", group="core_volume", &
            res=maxval(abs([ sum(d2T_dX2(:,1,1)*hessian_Xc(:,1)), sum(d2T_dX2(:,1,2)*hessian_Xc(:,1)),&
                sum(d2T_dX2(:,1,3)*hessian_Xc(:,1)), sum(d2T_dX2(:,2,2)*hessian_Xc(:,1)), sum(d2T_dX2(:,2,3)*hessian_Xc(:,1)),&
                sum(d2T_dX2(:,3,3)*hessian_Xc(:,1)), sum(d2T_dX2(:,1,1)*hessian_Xc(:,2)), sum(d2T_dX2(:,1,2)*hessian_Xc(:,2)),&
                sum(d2T_dX2(:,1,3)*hessian_Xc(:,2)), sum(d2T_dX2(:,2,2)*hessian_Xc(:,2)), sum(d2T_dX2(:,2,3)*hessian_Xc(:,2)),&
                sum(d2T_dX2(:,3,3)*hessian_Xc(:,2)), sum(d2T_dX2(:,1,1)*hessian_Xc(:,3)), sum(d2T_dX2(:,1,2)*hessian_Xc(:,3)),&
                sum(d2T_dX2(:,1,3)*hessian_Xc(:,3)), sum(d2T_dX2(:,2,2)*hessian_Xc(:,3)), sum(d2T_dX2(:,2,3)*hessian_Xc(:,3)),&
                sum(d2T_dX2(:,3,3)*hessian_Xc(:,3))])), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        do kk = 1, 3
            w = 0.5_rk*real(kk-1,rk)
            do jj = 1, 3
                v = 0.5_rk*real(jj-1,rk)
                do ii = 1, 3
                    point = (kk-1)*9 + (jj-1)*3 + ii
                    u = 0.5_rk*real(ii-1,rk)
                    hessian_Xc(point,1) = u
                    if (ii == 3) hessian_Xc(point,1) = hessian_Xc(point,1) + 0.25_rk
                    hessian_Xc(point,2) = v + 0.2_rk*u*v
                    hessian_Xc(point,3) = w + 0.15_rk*v*w
                end do
            end do
        end do
        call volume_hessian%clear()
        call volume_hessian%define(&
            knots_u  = hessian_knot,&
            knots_v  = hessian_knot,&
            knots_w  = hessian_knot,&
            points     = hessian_Xc,&
            degree = [2,2,2])
        call volume_hessian%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dV          = dV,&
            quadrature_order      = volume_quadrature_order_111)
        call ut%test(ti)%check(name="curved ansatz chain rule", group="core_volume", &
            res=maxval(abs([ sum(d2T_dX2(:,1,1)*hessian_Xc(:,1)), sum(d2T_dX2(:,1,2)*hessian_Xc(:,1)),&
                sum(d2T_dX2(:,1,3)*hessian_Xc(:,1)), sum(d2T_dX2(:,2,2)*hessian_Xc(:,1)), sum(d2T_dX2(:,2,3)*hessian_Xc(:,1)),&
                sum(d2T_dX2(:,3,3)*hessian_Xc(:,1)), sum(d2T_dX2(:,1,1)*hessian_Xc(:,2)), sum(d2T_dX2(:,1,2)*hessian_Xc(:,2)),&
                sum(d2T_dX2(:,1,3)*hessian_Xc(:,2)), sum(d2T_dX2(:,2,2)*hessian_Xc(:,2)), sum(d2T_dX2(:,2,3)*hessian_Xc(:,2)),&
                sum(d2T_dX2(:,3,3)*hessian_Xc(:,2)), sum(d2T_dX2(:,1,1)*hessian_Xc(:,3)), sum(d2T_dX2(:,1,2)*hessian_Xc(:,3)),&
                sum(d2T_dX2(:,1,3)*hessian_Xc(:,3)), sum(d2T_dX2(:,2,2)*hessian_Xc(:,3)), sum(d2T_dX2(:,2,3)*hessian_Xc(:,3)),&
                sum(d2T_dX2(:,3,3)*hessian_Xc(:,3))])), expected=0.0_rk, tol=HESSIAN_TOL)
        ti = ti + 1

        call volume_hessian%ansatz(&
            ie          = 1,&
            ig          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT_dX,&
            d2Tgc_dXg2  = d2T_dX2,&
            dV          = dV,&
            quadrature_order      = volume_quadrature_order_101)
        call ut%test(ti)%check(name="ansatz invalid quadrature", group="core_volume", &
            res=.not. volume_hessian%err%ok .and. size(T) == 0 .and. size(dT_dX) == 0 .and. size(d2T_dX2) == 0 .and. &
                abs(dV) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_element_invariants

    subroutine check_mixed_knot_families(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: INVARIANT_TOL = 4096.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: REFINEMENT_TOL = 3.0e-10_rk

        integer, parameter :: volume_quadrature_order_333(3) = [3,3,3]
        real(rk), parameter :: FIT_TOL = 5.0e-6_rk
        type(volume_t) :: family_volume, refined_volume
        real(rk) :: family_knot1(7), family_knot2(7), family_knot3(7), family_Xc(64,3)
        real(rk) :: xi(3), dV, fit_error
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt3(:), Xt_grid(:,:), Xg_reference(:,:), Xg_family(:,:)
        real(rk), allocatable :: active1(:), active2(:), active3(:), T(:), Tgrid(:,:), dT_dX(:,:)
        integer, allocatable :: elem(:,:)
        integer :: ii, jj, kk, point, ndata(3)

        family_knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 0.6_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        family_knot2 = [0.0_rk, 0.4_rk, 1.1_rk, 2.0_rk, 3.2_rk, 4.0_rk, 4.8_rk]
        family_knot3 = [0.0_rk, 0.0_rk, 0.0_rk, 0.6_rk, 1.4_rk, 2.2_rk, 3.0_rk]
        do kk = 1, 4
            do jj = 1, 4
                do ii = 1, 4
                    point = (kk-1)*16 + (jj-1)*4 + ii
                    family_Xc(point,:) = [real(ii-1,rk),real(jj-1,rk),real(kk-1,rk)]
                end do
            end do
        end do
        call family_volume%define(family_knot1, family_knot2, family_knot3, family_Xc, degree=[2,2,2])
        call family_volume%sample(counts=[5, 5, 5])
        Xt1 = family_volume%parameters(1)
        Xt2 = family_volume%parameters(2)
        Xt3 = family_volume%parameters(3)
        call cad_grid%ndgrid(Xt1, Xt2, Xt3, Xt_grid)
        Xg_reference = family_volume%samples()
        call ut%test(ti)%check(name="mixed knot families finite geometry", group="core_volume", &
            res=all(ieee_is_finite(Xg_reference)), expected=.true.)
        ti = ti + 1

        elem = family_volume%sample_cells()
        call ut%test(ti)%check(name="mixed knot families create connectivity", group="core_volume", &
            res=size(elem,1), expected=64)
        ti = ti + 1

        call family_volume%basis(counts=[3, 3, 3], Tgc=Tgrid)
        elem = family_volume%sample_cells()
        call ut%test(ti)%check(name="mixed knot families basis connectivity", group="core_volume", &
            res=size(elem,1), expected=64)
        ti = ti + 1

        active1 = splines%active_knots(family_knot1,4,2)
        active2 = splines%active_knots(family_knot2,4,2)
        active3 = splines%active_knots(family_knot3,4,2)
        xi = [&
            0.5_rk*(active1(1)+active1(2)),&
            0.5_rk*(active2(1)+active2(2)),&
            0.5_rk*(active3(1)+active3(2))]
        call family_volume%basis(xi, T)
        call ut%test(ti)%check(name="mixed knot families partition", group="core_volume", &
            res=sum(T), expected=1.0_rk, tol=INVARIANT_TOL)
        ti = ti + 1

        elem = family_volume%elements()
        call ut%test(ti)%check(&
            name     = "mixed knot families element count",&
            res      = size(elem,1),&
            expected = splines%active_span_count(family_knot1,4,2)*splines%active_span_count(family_knot2,4,2)* &
                splines%active_span_count(family_knot3,4,2),&
            msg      = "Mixed knot families element count is incorrect.",&
            group    = "core_volume")
        ti = ti + 1

        call family_volume%ansatz(&
            ie       = 1,&
            ig       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT_dX,&
            dV       = dV,&
            quadrature_order   = volume_quadrature_order_333)
        call ut%test(ti)%check(name="mixed knot families ansatz", group="core_volume", &
            res=dV > 0.0_rk, expected=.true.)
        ti = ti + 1

        call refined_volume%define(family_knot1, family_knot2, family_knot3, family_Xc, degree=[2,2,2])
        call refined_volume%insert_knots(1, [xi(1)], [1])
        call refined_volume%insert_knots(2, [xi(2)], [1])
        call refined_volume%insert_knots(3, [xi(3)], [1])
        call refined_volume%sample(parameters=Xt_grid)
        Xg_family = refined_volume%samples()
        call ut%test(ti)%check(name="mixed knot families insertion", group="core_volume", &
            res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
        ti = ti + 1

        call refined_volume%remove_knots(1, [xi(1)], [1])
        call refined_volume%remove_knots(2, [xi(2)], [1])
        call refined_volume%remove_knots(3, [xi(3)], [1])
        call refined_volume%sample(parameters=Xt_grid)
        Xg_family = refined_volume%samples()
        call ut%test(ti)%check(name="mixed knot families removal", group="core_volume", &
            res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
        ti = ti + 1

        call refined_volume%define(family_knot1, family_knot2, family_knot3, family_Xc, degree=[2,2,2])
        call refined_volume%elevate_degree(1,1)
        call refined_volume%elevate_degree(2,1)
        call refined_volume%elevate_degree(3,1)
        call refined_volume%sample(parameters=Xt_grid)
        Xg_family = refined_volume%samples()
        call ut%test(ti)%check(name="mixed knot families elevation", group="core_volume", &
            res=Xg_family, expected=Xg_reference, tol=REFINEMENT_TOL)
        ti = ti + 1

        ndata = [size(Xt1),size(Xt2),size(Xt3)]
        call refined_volume%define(family_knot1, family_knot2, family_knot3, family_Xc, degree=[2,2,2])
        call refined_volume%fit_bspline(Xt_grid, Xg_reference, ndata)
        call refined_volume%sample(parameters=Xt_grid)
        Xg_family = refined_volume%samples()
        fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))
        call ut%test(ti)%check(name="mixed knot families B-spline fit", group="core_volume", &
            res=fit_error, expected=0.0_rk, tol=FIT_TOL)
        ti = ti + 1

        call refined_volume%define(family_knot1, family_knot2, family_knot3, family_Xc, degree=[2,2,2])
        call refined_volume%fit_nurbs(&
            parameters    = Xt_grid,&
            points = Xg_reference,&
            counts = ndata,&
            max_iterations = 30,&
            tolerance   = sqrt(epsilon(1.0_rk)))
        call refined_volume%sample(parameters=Xt_grid)
        Xg_family = refined_volume%samples()
        fit_error = norm2(Xg_family-Xg_reference)/max(1.0_rk,norm2(Xg_reference))
        call ut%test(ti)%check(name="mixed knot families NURBS fit", group="core_volume", &
            res=fit_error, expected=0.0_rk, tol=FIT_TOL)
        ti = ti + 1
    end subroutine check_mixed_knot_families

    subroutine check_full_break_elevation_geometry(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: full_break_volume
        real(rk) :: knot1_full(9), knot2_full(4), knot3_full(4), Xc_full(24,3), Wc_full(24), Xt_eval(20,3)
        real(rk) :: xline(6), zline(6), wline(6), u_eval(5), v_eval(2), w_eval(2)
        real(rk), allocatable :: Xg_before(:,:), Xg_after(:,:)
        integer :: ii, jj, kk, point

        knot1_full = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.5_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot2_full = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot3_full = knot2_full
        xline = [0.0_rk, 0.2_rk, 0.5_rk, 0.5_rk, 0.8_rk, 1.0_rk]
        zline = [0.0_rk, 0.8_rk, 0.0_rk, 2.0_rk, 2.8_rk, 2.0_rk]
        wline = [1.0_rk, 0.7_rk, 1.2_rk, 0.9_rk, 1.3_rk, 1.0_rk]
        u_eval = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        v_eval = [0.2_rk, 0.8_rk]
        w_eval = [0.3_rk, 0.7_rk]
        do kk = 1, 2
            do jj = 1, 2
                do ii = 1, 6
                    point = (kk-1)*12 + (jj-1)*6 + ii
                    Xc_full(point,:) = [&
                        xline(ii),&
                        real(jj-1,rk)+0.1_rk*real(kk-1,rk),&
                        zline(ii)+real(kk-1,rk)]
                    Wc_full(point) = wline(ii)*(1.0_rk+0.04_rk*real(jj+kk-2,rk))
                end do
            end do
        end do
        do kk = 1, 2
            do jj = 1, 2
                do ii = 1, 5
                    point = (kk-1)*10 + (jj-1)*5 + ii
                    Xt_eval(point,:) = [u_eval(ii),v_eval(jj),w_eval(kk)]
                end do
            end do
        end do

        call full_break_volume%define(knot1_full, knot2_full, knot3_full, Xc_full, Wc_full, degree=[2,1,1])
        call full_break_volume%sample(parameters=Xt_eval)
        Xg_before = full_break_volume%samples()
        call full_break_volume%elevate_degree(1,1)
        call full_break_volume%sample(parameters=Xt_eval)
        Xg_after = full_break_volume%samples()

        call ut%test(ti)%check(name="full-break elevation geometry", group="core_volume", &
            res=Xg_after, expected=Xg_before, tol=3.0e-11_rk)
        ti = ti + 1

        call ut%test(ti)%check(name="full-break elevation degree", group="core_volume", &
            res=full_break_volume%degree(), expected=[3,1,1])
        ti = ti + 1
    end subroutine check_full_break_elevation_geometry

    subroutine check_tiny_elements(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: NGAUSS(3) = [2,2,2]
        real(rk), parameter :: H = 1.0e-10_rk
        type(volume_t) :: tiny_volume
        real(rk) :: linear_knot(4), Xc_tiny(8,3), volume_measure, dV
        real(rk), allocatable :: T(:), dT_dX(:,:)
        integer :: i1, i2, i3, point

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        do i3 = 1, 2
            do i2 = 1, 2
                do i1 = 1, 2
                    point = (i3-1)*4 + (i2-1)*2 + i1
                    Xc_tiny(point,:) = [&
                        real(i1-1,rk)*H,&
                        real(i2-1,rk)*H,&
                        real(i3-1,rk)*H]
                end do
            end do
        end do
        call tiny_volume%define(linear_knot, linear_knot, linear_knot, Xc_tiny, degree=[1,1,1])
        call tiny_volume%ansatz(1, 1, T, dT_dX, dV, quadrature_order=NGAUSS)
        call ut%test(ti)%check(name="tiny volume ansatz diagnostic", group="core_volume", &
            res=tiny_volume%err%ok, expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="tiny volume ansatz measure", group="core_volume", &
            res=dV > 0.0_rk, expected=.true.)
        ti = ti + 1

        call tiny_volume%volume(volume_measure, quadrature_order=NGAUSS)
        call ut%test(ti)%check(name="tiny volume measure", group="core_volume", &
            res=volume_measure/(H*H*H), expected=1.0_rk, tol=3.0e-12_rk)
        ti = ti + 1
    end subroutine check_tiny_elements

    subroutine make_periodic_volume(patch, rational, wrap)
        type(volume_t), intent(out) :: patch
        logical, intent(in) :: rational
        logical, optional, intent(in) :: wrap(3)
        real(rk), parameter :: knots(9) = [0, 1, 2, 3, 4, 5, 6, 7, 8]
        real(rk), parameter :: linear(4) = [0, 0, 1, 1]
        real(rk), parameter :: ring(6,2) = reshape([1, 0, -1, 0, 1, 0, 0, 1, 0, -1, 0, 1], [6,2])
        real(rk), parameter :: ring_weights(6) = [1.0_rk, 1.4_rk, 0.8_rk, 1.2_rk, 1.0_rk, 1.4_rk]
        real(rk) :: points(24,3), weights(24)
        integer :: layer, radial, first

        do layer = 0, 1
            do radial = 0, 1
                first = 12*layer + 6*radial + 1
                points(first:first+5, 1:2) = (1.0_rk + 0.25_rk*real(radial, rk))*ring
                points(first:first+5, 3) = real(layer, rk)
                weights(first:first+5) = ring_weights
            end do
        end do
        if (rational) then
            call patch%define(knots, linear, linear, points, weights, degree=[2, 1, 1], wrap_parameters=wrap)
        else
            call patch%define(knots, linear, linear, points, degree=[2, 1, 1], wrap_parameters=wrap)
        end if
    end subroutine make_periodic_volume

    subroutine check_periodic_parameters(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: PERIODIC_TOL = 4096.0_rk*epsilon(1.0_rk)
        type(volume_t) :: periodic_volume
        real(rk), allocatable :: T_start(:), T_wrapped(:), dT_start(:,:), dT_wrapped(:,:)

        call make_periodic_volume(periodic_volume, rational=.true., wrap=[.true., .false., .false.])
        call ut%test(ti)%check(name="periodic volume parameter wrapping", group="core_volume", &
            res=periodic_volume%parameter_wrapping(1), expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="bounded volume second direction", group="core_volume", &
            res=periodic_volume%parameter_wrapping(2), expected=.false.)
        ti = ti + 1

        call ut%test(ti)%check(name="bounded volume third direction", group="core_volume", &
            res=periodic_volume%parameter_wrapping(3), expected=.false.)
        ti = ti + 1

        call ut%test(ti)%check(name="wrapped periodic NURBS volume geometry", group="core_volume", &
            res=periodic_volume%evaluate([10.75_rk,0.35_rk,0.65_rk]), &
            expected=periodic_volume%evaluate([2.75_rk,0.35_rk,0.65_rk]), tol=PERIODIC_TOL)
        ti = ti + 1

        call periodic_volume%derivative([2.75_rk,0.35_rk,0.65_rk], dT_start, T_start)
        call periodic_volume%derivative([-1.25_rk,0.35_rk,0.65_rk], dT_wrapped, T_wrapped)
        call ut%test(ti)%check(name="wrapped periodic NURBS volume basis", group="core_volume", &
            res=T_wrapped, expected=T_start, tol=PERIODIC_TOL)
        ti = ti + 1

        call ut%test(ti)%check(name="wrapped periodic NURBS volume derivatives", group="core_volume", &
            res=dT_wrapped, expected=dT_start, tol=PERIODIC_TOL)
        ti = ti + 1

        call periodic_volume%insert_knots(1, [3.5_rk], [1])
        call ut%test(ti)%check(name="parameter wrapping after volume refinement", group="core_volume", &
            res=periodic_volume%parameter_wrapping(1), expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="periodic volume refinement wrapping", group="core_volume", &
            res=periodic_volume%evaluate([10.75_rk,0.35_rk,0.65_rk]), &
            expected=periodic_volume%evaluate([2.75_rk,0.35_rk,0.65_rk]), tol=PERIODIC_TOL)
        ti = ti + 1
    end subroutine check_periodic_parameters

    subroutine check_copied_volume_export(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: vtkfile = "forcad_test_volume_Xth_in_Xg.vtk"
        character(len=*), parameter :: vtk_header = "# vtk DataFile Version 2.0"
        type(volume_t) :: export_volume, copied_volume
        real(rk) :: linear_knot(4), export_Xc(8,3)
        character(len=len(vtk_header)) :: actual_header
        integer :: file_unit, io_status
        logical :: file_exists

        linear_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        export_Xc(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
        export_Xc(2,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        export_Xc(3,:) = [0.0_rk, 1.0_rk, 0.0_rk]
        export_Xc(4,:) = [1.0_rk, 1.0_rk, 0.0_rk]
        export_Xc(5,:) = [0.0_rk, 0.0_rk, 1.0_rk]
        export_Xc(6,:) = [1.0_rk, 0.0_rk, 1.0_rk]
        export_Xc(7,:) = [0.0_rk, 1.0_rk, 1.0_rk]
        export_Xc(8,:) = [1.0_rk, 1.0_rk, 1.0_rk]
        call export_volume%define(linear_knot, linear_knot, linear_knot, export_Xc, degree=[1,1,1])
        copied_volume = export_volume
        call export_volume%set_control_points(5.0_rk, 1, 1)
        call ut%test(ti)%check(name="volume intrinsic assignment deep copy", group="core_volume", &
            res=copied_volume%control_points(1,1), expected=0.0_rk, tol=0.0_rk)
        ti = ti + 1

        open(newunit=file_unit, file=output_dir//vtkfile, status="replace")
        close(file_unit, status="delete")
        call copied_volume%export_mapped_parameters(output_dir//vtkfile, res=3)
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
        call ut%test(ti)%check(name="volume export Xth in Xg", group="core_volume", &
            res=file_exists .and. io_status == 0 .and. actual_header == vtk_header, expected=.true.)
        ti = ti + 1
    end subroutine check_copied_volume_export

    subroutine check_rejects_geometry_changing(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot1(8) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot3(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(20,3) = reshape([&
            0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,&
            1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [20,3])
        type(volume_t) :: volume
        real(rk), allocatable :: knot_after(:), Xc_after(:,:)
        logical :: preserved

        call volume%define(knot1, knot2, knot3, Xc)
        call volume%remove_knots(1, [0.5_rk], [1])

        knot_after = volume%knots(1)
        Xc_after = volume%control_points()
        preserved = volume%err%ok .and. size(knot_after) == size(knot1) .and. &
            size(Xc_after,1) == size(Xc,1) .and. size(Xc_after,2) == size(Xc,2)
        if (preserved) preserved = maxval(abs(knot_after-knot1)) <= epsilon(1.0_rk) .and. &
            maxval(abs(Xc_after-Xc)) <= epsilon(1.0_rk)

        call ut%test(ti)%check(name="volume rejects geometry-changing removal", group="core_volume", &
            res=preserved, expected=.true.)
        ti = ti + 1
    end subroutine check_rejects_geometry_changing

    subroutine check_define_clears_old_volume(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: volume

        call volume%box([1.0_rk,1.0_rk,1.0_rk], [2,2,2])
        call volume%define(&
            breaks_u    = [0.0_rk,0.5_rk,1.0_rk],&
            breaks_v    = [0.0_rk,0.5_rk,1.0_rk],&
            breaks_w    = [0.0_rk,0.5_rk,1.0_rk],&
            degree      = [2,2,2],&
            continuity_u = [-1,1,-1],&
            continuity_v = [-1,1,-1],&
            continuity_w = [-1,1,-1])

        call ut%test(ti)%check(name="define clears old volume controls", group="core_volume", &
            res=size(volume%control_points(),1), expected=0)
        ti = ti + 1
    end subroutine check_define_clears_old_volume

    subroutine check_volume_directional_topology(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: volume

        call make_periodic_volume(volume, rational=.true.)

        call ut%test(ti)%check(name="volume directional topology", group="core_volume", &
            res=volume%parameter_topology(1) == "periodic" .and. &
                volume%parameter_topology(2) == "bounded" .and. &
                volume%parameter_topology(3) == "bounded", expected=.true.)
        ti = ti + 1
    end subroutine check_volume_directional_topology

    subroutine check_volume_periodic_dof_map(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: volume
        integer, parameter :: expected_map(24) = [&
            1,2,3,4,1,2,5,6,7,8,5,6,9,10,11,12,9,10,13,14,15,16,13,14]
        integer, allocatable :: map(:)

        call make_periodic_volume(volume, rational=.false.)
        map = volume%dof_map()

        call ut%test(ti)%check(name="volume periodic DOF map", group="core_volume", &
            res=map, expected=expected_map)
        ti = ti + 1
    end subroutine check_volume_periodic_dof_map

    subroutine check_elevated_periodic_topology(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: volume

        call make_periodic_volume(volume, rational=.true.)
        call volume%elevate_degree(1, 1)

        call ut%test(ti)%check(name="volume elevated periodic topology", group="core_volume", &
            res=volume%parameter_topology(1) == "periodic", expected=.true.)
        ti = ti + 1
    end subroutine check_elevated_periodic_topology

    subroutine check_periodic_elevation_geometry(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 65536.0_rk*epsilon(1.0_rk)
        type(volume_t) :: volume
        real(rk), parameter :: Xt(3,5) = reshape([&
            2.0_rk,0.0_rk,0.0_rk,2.2_rk,0.3_rk,0.2_rk,&
            3.1_rk,0.5_rk,0.5_rk,4.4_rk,0.7_rk,0.8_rk,&
            6.0_rk,1.0_rk,1.0_rk], [3,5])
        real(rk) :: actual(5,3), expected(5,3)
        integer :: i

        call make_periodic_volume(volume, rational=.true.)
        do i = 1, size(Xt,2)
            expected(i,:) = volume%evaluate(Xt(:,i))
        end do
        call volume%elevate_degree(1, 1)
        do i = 1, size(Xt,2)
            actual(i,:) = volume%evaluate(Xt(:,i))
        end do

        call ut%test(ti)%check(name="volume periodic elevation geometry", group="core_volume", &
            res=actual, expected=expected, tol=tol)
        ti = ti + 1
    end subroutine check_periodic_elevation_geometry

    subroutine check_nonremovable_periodic_volume(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(volume_t) :: volume
        real(rk), parameter :: knots_to_remove(1) = [4.0_rk]
        integer, parameter :: removals(1) = [1]
        integer, allocatable :: removed(:)

        call make_periodic_volume(volume, rational=.false.)
        call volume%remove_knots(1, knots_to_remove, removals,removed)

        call ut%test(ti)%check(name="nonremovable periodic volume preserves topology", group="core_volume", &
            res=volume%err%ok .and. all(removed==0) .and. volume%parameter_topology(1)=="periodic", expected=.true.)
        ti = ti + 1
    end subroutine check_nonremovable_periodic_volume

    subroutine check_mapping_policy(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: degree(3) = 1, order(3) = 1
        type(volume_t) :: patch
        real(rk), allocatable :: basis(:), gradient(:, :), second(:, :, :)
        real(rk) :: measure

        ! Swapping the first two axes inverts the unit volume.
        call patch%define(reference_knots, reference_knots, reference_knots, unit_points(:, [2, 1, 3]), degree=degree)
        call patch%ansatz(1, 1, basis, gradient, measure, quadrature_order=order, d2Tgc_dXg2=second, strict=.true.)
        call ut%test(ti)%check(name="strict volume rejects inversion", group="core_volume", &
            res=.not. patch%err%ok .and. abs(measure) <= tiny(1.0_rk) .and. &
                maxval(abs(gradient)) <= tiny(1.0_rk) .and. maxval(abs(second)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1

        call patch%err%reset()
        call patch%ansatz(1, 1, basis, gradient, measure, quadrature_order=order)
        call ut%test(ti)%check(name="volume default measures inversion", group="core_volume", &
            res=patch%err%ok .and. measure > 0.0_rk .and. all(ieee_is_finite(gradient)), expected=.true.)
        ti = ti + 1

        call patch%define(reference_knots, reference_knots, reference_knots, unit_points, degree=degree)
        call patch%ansatz(1, 1, basis, gradient, measure, quadrature_order=order, strict=.true.)
        call ut%test(ti)%check(name="strict volume accepts orientation", group="core_volume", &
            res=patch%err%ok .and. measure > 0.0_rk .and. all(ieee_is_finite(gradient)), expected=.true.)
        ti = ti + 1
    end subroutine check_mapping_policy

    subroutine check_put_nurbs_volume_cache(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 128.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(8,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        real(rk), parameter :: X(4,3) = reshape([&
            0.0_rk,1.0_rk,0.5_rk,0.25_rk,&
            0.0_rk,0.25_rk,1.0_rk,0.5_rk,&
            0.0_rk,0.5_rk,0.25_rk,1.0_rk], [4,3])
        type(volume_t) :: volume
        real(rk), allocatable :: Xt1(:), Xt2(:), Xt3(:), Xg(:,:)
        integer, allocatable :: elem(:,:)
        real(rk) :: nearest_Xg(3), nearest_Xt(3)
        integer :: id

        call volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = Xc,&
            degree = [1,1,1])
        call volume%sample(counts=[3, 3, 3])
        call volume%to_nurbs(X)
        call volume%nearest_sample(&
            point   = [1.0_rk,0.25_rk,0.5_rk],&
            position = nearest_Xg,&
            parameters = nearest_Xt,&
            id         = id)
        Xt1 = volume%parameters(1)
        Xt2 = volume%parameters(2)
        Xt3 = volume%parameters(3)
        Xg = volume%samples()
        elem = volume%sample_cells()

        call ut%test(ti)%check(name="to_nurbs volume cache replacement", group="core_volume", &
            res=volume%err%ok .and. all(volume%sample_count() == [4,1,1]) .and. &
                size(Xt1) == 0 .and. size(Xt2) == 0 .and. size(Xt3) == 0 .and. &
                all(shape(Xg) == [4,3]) .and. all(shape(elem) == [0,8]) .and. &
                id == 2 .and. maxval(abs(nearest_Xt-[1.0_rk,0.25_rk,0.5_rk])) <= tol .and. &
                maxval(abs(nearest_Xg-[1.0_rk,0.25_rk,0.5_rk])) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_put_nurbs_volume_cache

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
        type(volume_t) :: volume
        real(rk) :: Xt(36,3), Xdata(36,3), Xc(16,3)
        real(rk), allocatable :: Wc(:)
        integer :: i, j, k, point
        logical :: fit_failed

        do k = 1, 2
            do j = 1, 2
                do i = 1, 9
                    point = (k-1)*18 + (j-1)*9 + i
                    Xt(point,:) = [u(i),real(j-1,rk),real(k-1,rk)]
                    Xdata(point,:) = [y(i),real(j-1,rk),real(k-1,rk)]
                end do
                do i = 1, 4
                    point = (k-1)*8 + (j-1)*4 + i
                    Xc(point,:) = [real(i-1,rk),real(j-1,rk),real(k-1,rk)]
                end do
            end do
        end do

        call volume%define(&
            knots_u  = knot1,&
            knots_v  = knot2,&
            knots_w  = knot2,&
            points     = Xc,&
            degree = [2,1,1])
        call volume%fit_nurbs(&
            parameters       = Xt,&
            points    = Xdata,&
            counts    = [9,2,2],&
            max_iterations    = 2,&
            tolerance      = 0.0_rk,&
            damping      = 0.0_rk,&
            weight_regularization = 0.0_rk)
        fit_failed = .not. volume%err%ok
        call volume%err%reset()
        Wc = volume%stored_weights()

        call ut%test(ti)%check(name="volume NURBS fit maxit rollback", group="core_volume", &
            res=fit_failed .and. size(Wc) == 16 .and. &
                maxval(abs(Wc-1.0_rk)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_nurbs_fit_maxit_rollback

    subroutine check_projected_boundary_descent(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(8,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        type(volume_t) :: volume
        real(rk) :: nearest_Xt(3), nearest_Xg(3)

        call volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = Xc,&
            degree = [1,1,1])
        call volume%closest_point(&
            point   = [-1.0_rk,0.37_rk,0.63_rk],&
            tolerance        = tol,&
            max_iterations      = 5,&
            parameters = nearest_Xt,&
            position = nearest_Xg)

        call ut%test(ti)%check(name="volume projected boundary descent", group="core_volume", &
            res=volume%err%ok .and. &
                maxval(abs(nearest_Xt-[0.0_rk,0.37_rk,0.63_rk])) <= tol .and. &
                maxval(abs(nearest_Xg-[0.0_rk,0.37_rk,0.63_rk])) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_projected_boundary_descent

    subroutine check_projective_scale_invariance(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 16384.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(8,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        real(rk), parameter :: Wc(8) = [&
            1.0_rk,2.0_rk,3.0_rk,4.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk]
        type(volume_t) :: reference, small_scale, large_scale
        real(rk), allocatable :: Xg_ref(:), Xg_small(:), Xg_large(:)
        real(rk), allocatable :: T_ref(:), T_small(:), T_large(:)
        real(rk), allocatable :: dT_ref(:,:), dT_small(:,:), dT_large(:,:)
        real(rk), allocatable :: d2T_ref(:,:), d2T_small(:,:), d2T_large(:,:)

        call reference%define(knot, knot, knot, Xc, Wc, degree=[1,1,1])
        call small_scale%define(knot, knot, knot, Xc, 1.0e-200_rk*Wc, degree=[1,1,1])
        call large_scale%define(knot, knot, knot, Xc, 1.0e200_rk*Wc, degree=[1,1,1])
        Xg_ref = reference%evaluate([0.23_rk,0.47_rk,0.71_rk])
        Xg_small = small_scale%evaluate([0.23_rk,0.47_rk,0.71_rk])
        Xg_large = large_scale%evaluate([0.23_rk,0.47_rk,0.71_rk])
        call reference%derivative2([0.23_rk,0.47_rk,0.71_rk], d2T_ref, dT_ref, T_ref)
        call small_scale%derivative2([0.23_rk,0.47_rk,0.71_rk], d2T_small, dT_small, T_small)
        call large_scale%derivative2([0.23_rk,0.47_rk,0.71_rk], d2T_large, dT_large, T_large)

        call ut%test(ti)%check(name="volume projective-scale invariance", group="core_volume", &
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

    subroutine check_measure_weight_scale(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 16384.0_rk*epsilon(1.0_rk)
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(8,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        real(rk), parameter :: Wc(8) = [&
            1.0_rk,2.0_rk,3.0_rk,4.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk]
        integer, parameter :: ngauss(3) = [5,5,5]
        type(volume_t) :: reference, small_scale, large_scale
        real(rk) :: volume_ref, volume_small, volume_large

        call reference%define(knot, knot, knot, Xc, Wc, degree=[1,1,1])
        call small_scale%define(knot, knot, knot, Xc, 1.0e-200_rk*Wc, degree=[1,1,1])
        call large_scale%define(knot, knot, knot, Xc, 1.0e200_rk*Wc, degree=[1,1,1])
        call reference%volume(volume_ref, quadrature_order=ngauss)
        call small_scale%volume(volume_small, quadrature_order=ngauss)
        call large_scale%volume(volume_large, quadrature_order=ngauss)

        call ut%test(ti)%check(name="volume measure weight-scale invariance", group="core_volume", &
            res=reference%err%ok .and. small_scale%err%ok .and. &
                large_scale%err%ok .and. ieee_is_finite(volume_ref) .and. &
                ieee_is_finite(volume_small) .and. ieee_is_finite(volume_large) .and. &
                volume_ref > 0.0_rk .and. abs(volume_small-volume_ref) <= tol .and. &
                abs(volume_large-volume_ref) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_measure_weight_scale

    subroutine check_refinement_tiny_weights(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 5.0e-11_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xt(5,3) = reshape([&
            0.0_rk,0.21_rk,0.5_rk,0.78_rk,1.0_rk,&
            0.0_rk,0.67_rk,0.34_rk,0.91_rk,1.0_rk,&
            0.0_rk,0.43_rk,0.82_rk,0.16_rk,1.0_rk], [5,3])
        real(rk), parameter :: Xc(8,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        real(rk), parameter :: Wc(8) = 1.0e-200_rk*[&
            1.0_rk,2.0_rk,3.0_rk,4.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk]
        type(volume_t) :: volume
        real(rk), allocatable :: Xg_ref(:,:), Xg_insert(:,:), Xg_remove(:,:), Xg_elevate(:,:)
        real(rk), allocatable :: Wc_after(:)

        call volume%define(knot, knot, knot, Xc, Wc, degree=[1,1,1])
        call volume%sample(parameters=Xt)
        Xg_ref = volume%samples()
        call volume%insert_knots(1, [0.5_rk], [1])
        call volume%sample(parameters=Xt)
        Xg_insert = volume%samples()
        call volume%remove_knots(1, [0.5_rk], [1])
        call volume%sample(parameters=Xt)
        Xg_remove = volume%samples()
        call volume%elevate_degree(3, 1)
        call volume%sample(parameters=Xt)
        Xg_elevate = volume%samples()
        Wc_after = volume%stored_weights()

        call ut%test(ti)%check(name="volume refinement preserves tiny weights", group="core_volume", &
            res=volume%err%ok .and. all(ieee_is_finite(Xg_elevate)) .and. &
                all(ieee_is_finite(Wc_after)) .and. all(Wc_after > 0.0_rk) .and. &
                maxval(Wc_after) < 1.0e-190_rk .and. &
                maxval(abs(Xg_insert-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_remove-Xg_ref)) <= tol .and. &
                maxval(abs(Xg_elevate-Xg_ref)) <= tol, expected=.true.)
        ti = ti + 1
    end subroutine check_refinement_tiny_weights

    subroutine check_volume_control_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: empty_Xc(:,:), nonfinite_Xc(:,:)
        type(volume_t) :: empty_volume, nonfinite_volume
        logical :: rejected

        allocate(empty_Xc(8,0), nonfinite_Xc(8,3), source=0.0_rk)
        nonfinite_Xc(8,3) = ieee_value(0.0_rk,ieee_quiet_nan)
        call empty_volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = empty_Xc,&
            degree = [1,1,1])
        call nonfinite_volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = nonfinite_Xc,&
            degree = [1,1,1])
        rejected = .not. empty_volume%err%ok .and. .not. nonfinite_volume%err%ok
        call empty_volume%err%reset()
        call nonfinite_volume%err%reset()
        call empty_volume%define(breaks_u=[0.0_rk,1.0_rk],breaks_v=[0.0_rk,1.0_rk],breaks_w=[0.0_rk,1.0_rk], &
            degree=[1,1,1],continuity_u=[-1,-1],continuity_v=[-1,-1],continuity_w=[-1,-1],points=empty_Xc)
        call nonfinite_volume%define(breaks_u=[0.0_rk,1.0_rk],breaks_v=[0.0_rk,1.0_rk],breaks_w=[0.0_rk,1.0_rk], &
            degree=[1,1,1],continuity_u=[-1,-1],continuity_v=[-1,-1],continuity_w=[-1,-1],points=nonfinite_Xc)
        rejected = rejected .and. .not. empty_volume%err%ok .and. .not. nonfinite_volume%err%ok

        call ut%test(ti)%check(name="volume control validation", group="core_volume", &
            res=rejected, expected=.true.)
        ti = ti + 1
    end subroutine check_volume_control_validation

    subroutine check_scaled_volume_nearest_point(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_scale = 1.0e-8_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: Xc(8,3)
        type(volume_t) :: volume
        real(rk) :: nearest_Xt(3), nearest_Xg(3)
        integer :: i, j, k, index

        do k = 0, 1
            do j = 0, 1
                do i = 0, 1
                    index = i + 1 + 2*j + 4*k
                    Xc(index,:) = geometry_scale*[real(i,rk),real(j,rk),real(k,rk)]
                end do
            end do
        end do
        call volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = Xc,&
            degree = [1,1,1])
        call volume%closest_point(&
            point   = geometry_scale*[0.51_rk,0.37_rk,0.63_rk],&
            tolerance        = 1.0e-28_rk,&
            max_iterations      = 8,&
            parameters = nearest_Xt,&
            position = nearest_Xg)

        call ut%test(ti)%check(name="scaled volume nearest point", group="core_volume", &
            res=volume%err%ok .and. &
                maxval(abs(nearest_Xt-[0.51_rk,0.37_rk,0.63_rk])) <= 1.0e-12_rk .and. &
                maxval(abs(nearest_Xg-geometry_scale*[0.51_rk,0.37_rk,0.63_rk])) <= 1.0e-20_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_scaled_volume_nearest_point

    subroutine check_fit_inputs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: rows=8
        type(volume_t) :: patch
        real(rk) :: parameters(rows+1,3), points(rows+1,1)
        integer :: i,j
        logical :: unchanged

        do i=1,rows
            do j=1,3
                parameters(i,j)=real(ibits(i-1,j-1,1),rk)
            end do
            points(i,1)=real(i,rk)
        end do
        parameters(rows+1,:)=ieee_value(0.0_rk,ieee_quiet_nan)
        points(rows+1,1)=parameters(rows+1,1)
        call patch%define(counts=[2,2,2],points=points(1:rows,:))
        call patch%sample(counts=[2,2,2])
        call patch%fit_bspline(parameters,points(1:rows-1,:),[2,2,2])
        unchanged=patch%err%get_code()==1334
        call patch%err%reset()
        call ut%test(ti)%check(name="volume short fit rows preserve samples",group="core_volume", &
            res=unchanged.and.patch%has_samples(),expected=.true.)
        ti=ti+1

        call patch%fit_nurbs(parameters,points(2:,:),[2,2,2])
        unchanged=patch%err%get_code()==1335
        call patch%err%reset()
        call ut%test(ti)%check(name="volume nonfinite rational data leave controls intact",group="core_volume", &
            res=unchanged.and.all(patch%control_points()==points(:rows,:)),expected=.true.)
        ti=ti+1

        call patch%fit_bspline(parameters,points,[2,2,2])
        call ut%test(ti)%check(name="volume successful fit ignores spare rows and invalidates samples",group="core_volume", &
            res=patch%err%ok.and..not.patch%has_samples(),expected=.true.)
        ti=ti+1
    end subroutine check_fit_inputs

    subroutine check_rational_polynomial_fit(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(8,1) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk], [8,1])
        real(rk), parameter :: Wc(8) = [1.0_rk,2.0_rk,1.0_rk,2.0_rk,1.0_rk,2.0_rk,1.0_rk,2.0_rk]
        real(rk), parameter :: Xt(8,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        real(rk), parameter :: Xdata(8,1) = reshape([&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk], [8,1])
        type(volume_t) :: volume
        real(rk), allocatable :: Xc_after(:,:)
        logical :: rejected

        call volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = Xc,&
            weights     = Wc,&
            degree = [1,1,1])
        call volume%fit_bspline(Xt, Xdata, [2,2,2])
        rejected = .not. volume%err%ok
        call volume%err%reset()
        Xc_after = volume%control_points()

        call ut%test(ti)%check(name="volume rational polynomial-fit rejection", group="core_volume", &
            res=rejected .and. maxval(abs(Xc_after-Xc)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_rational_polynomial_fit

    subroutine check_small_domain_volume_grid(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: domain = 1.0e-14_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,domain,domain]
        real(rk), parameter :: Xc(8,1) = reshape([&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [8,1])
        real(rk), parameter :: Xt(8,3) = domain*reshape([&
            0.0_rk,1.0_rk,0.1_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        real(rk), parameter :: Xdata(8,1) = reshape([&
            1.0_rk,3.0_rk,4.7_rk,11.0_rk,5.0_rk,13.0_rk,15.0_rk,36.0_rk], [8,1])
        real(rk), parameter :: expected(8,1) = reshape([&
            1.0_rk,3.0_rk,4.0_rk,11.0_rk,5.0_rk,13.0_rk,15.0_rk,36.0_rk], [8,1])
        type(volume_t) :: volume
        real(rk), allocatable :: Xc_after(:,:)

        call volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = Xc,&
            degree = [1,1,1])
        call volume%fit_bspline(Xt, Xdata, [2,2,2])
        Xc_after = volume%control_points()

        call ut%test(ti)%check(name="small-domain volume grid classification", group="core_volume", &
            res=volume%err%ok .and. maxval(abs(Xc_after-expected)) <= 1.0e-10_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_small_domain_volume_grid

    subroutine check_volume_directional_qr_fallback(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(8,1) = reshape([&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [8,1])
        real(rk), parameter :: Xt(8,3) = reshape([&
            0.0_rk,1.0e-8_rk,0.0_rk,1.0e-8_rk,0.0_rk,1.0e-8_rk,0.0_rk,1.0e-8_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        real(rk), parameter :: Xdata(8,1) = reshape([&
            3.0_rk,3.0_rk+2.0e-8_rk,7.0_rk,7.0_rk+2.0e-8_rk,&
            9.0_rk,9.0_rk+2.0e-8_rk,13.0_rk,13.0_rk+2.0e-8_rk], [8,1])
        real(rk), parameter :: expected(8,1) = reshape([&
            3.0_rk,5.0_rk,7.0_rk,9.0_rk,9.0_rk,11.0_rk,13.0_rk,15.0_rk], [8,1])
        type(volume_t) :: volume
        real(rk), allocatable :: Xc_after(:,:)

        call volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = Xc,&
            degree = [1,1,1])
        call volume%fit_bspline(Xt, Xdata, [2,2,2])
        Xc_after = volume%control_points()

        call ut%test(ti)%check(name="volume directional QR fallback", group="core_volume", &
            res=volume%err%ok .and. maxval(abs(Xc_after-expected)) <= 3.0e-6_rk, expected=.true.)
        ti = ti + 1
    end subroutine check_volume_directional_qr_fallback

    subroutine check_ansatz_element_volume_batch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: quadrature(3) = [2,3,2]
        integer, parameter :: quadrature_small(3) = [1,2,1]
        real(rk), parameter :: tol = 2.0e-9_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(8,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.1_rk,0.0_rk,0.15_rk,1.0_rk,1.05_rk,1.1_rk,1.2_rk], [8,3])
        real(rk), parameter :: Wc(8) = [1.0_rk,0.8_rk,1.2_rk,0.9_rk,1.1_rk,0.7_rk,1.3_rk,1.0_rk]
        type(volume_t) :: volume
        integer, allocatable :: elem(:,:)
        real(rk), allocatable :: T(:,:), dT(:,:,:), dV(:), Xg(:,:), d2T(:,:,:,:), J(:,:,:)
        real(rk), allocatable :: T_point(:), dT_point(:,:), d2T_point(:,:,:), X_point(:), J_point(:,:)
        real(rk) :: dV_point, max_error
        integer :: ig
        logical :: correct

        call volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = Xc,&
            weights     = Wc,&
            degree = [1,1,1])
        elem = volume%elements()
        call volume%ansatz_element(&
            ie          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT,&
            dV          = dV,&
            quadrature_order      = quadrature,&
            Xg          = Xg,&
            d2Tgc_dXg2  = d2T,&
            dXg_dXt     = J)

        max_error = 0.0_rk
        do ig = 1, product(quadrature)
            call volume%ansatz(&
                ie          = 1,&
                ig          = ig,&
                Tgc         = T_point,&
                dTgc_dXg    = dT_point,&
                dV          = dV_point,&
                quadrature_order      = quadrature,&
                d2Tgc_dXg2  = d2T_point,&
                Xg          = X_point,&
                dXg_dXt     = J_point)
            max_error = max(max_error,maxval(abs(T(:,ig)-T_point)))
            max_error = max(max_error,maxval(abs(dT(:,:,ig)-dT_point)))
            max_error = max(max_error,maxval(abs(d2T(:,:,:,ig)-d2T_point)))
            max_error = max(max_error,abs(dV(ig)-dV_point))
            max_error = max(max_error,maxval(abs(Xg(:,ig)-X_point)),maxval(abs(J(:,:,ig)-J_point)))
            max_error = max(&
                max_error,&
                maxval(abs(Xg(:,ig)-matmul(T_point,Xc(elem(1,:),:)))))
        end do
        correct = volume%err%ok .and. max_error <= tol .and. &
            maxval(abs(sum(T,dim=1)-1.0_rk)) <= tol .and. &
            maxval(abs(sum(dT,dim=1))) <= tol .and. &
            maxval(abs(sum(d2T,dim=1))) <= tol

        call volume%ansatz_element(&
            ie       = 1,&
            Tgc      = T,&
            dTgc_dXg = dT,&
            dV       = dV,&
            quadrature_order   = quadrature_small,&
            dXg_dXt  = J)
        correct = correct .and. size(T,1) == 8 .and. size(T,2) == 2 .and. &
            size(dT,1) == 8 .and. size(dT,2) == 3 .and. size(dT,3) == 2 .and. &
            size(dV) == 2 .and. all(shape(J)==[3,3,2]) .and. maxval(abs(sum(T,dim=1)-1.0_rk)) <= tol

        call ut%test(ti)%check(name="ansatz_element volume batch parity", group="core_volume", &
            res=correct, expected=.true.)
        ti = ti + 1
    end subroutine check_ansatz_element_volume_batch

    subroutine check_ansatz_element_volume_strict(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc(8,3) = reshape([&
            1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,3])
        type(volume_t) :: volume
        type(diagnostic) :: err
        real(rk), allocatable :: T(:,:), dT(:,:,:), dV(:), Xg(:,:), d2T(:,:,:,:), J(:,:,:)
        real(rk), allocatable :: Tp(:), Gp(:,:), Hp(:,:,:), Xp(:), Jp(:,:)
        real(rk) :: dVp
        logical :: correct

        call volume%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            knots_w  = knot,&
            points     = Xc,&
            degree = [1,1,1])
        call volume%ansatz_element(&
            ie          = 1,&
            Tgc         = T,&
            dTgc_dXg    = dT,&
            dV          = dV,&
            Xg          = Xg,&
            d2Tgc_dXg2  = d2T,&
            strict      = .true.,&
            dXg_dXt     = J)
        correct = .not. volume%err%ok .and. all(T==0.0_rk) .and. all(dT==0.0_rk) .and. all(dV==0.0_rk) .and. &
            all(Xg==0.0_rk) .and. all(d2T==0.0_rk) .and. all(J==0.0_rk)
        call volume%ansatz(1,1,Tp,Gp,dVp,d2Tgc_dXg2=Hp,strict=.true.,diagnostic=err,Xg=Xp,dXg_dXt=Jp)
        correct = correct .and. .not. err%ok .and. all(Tp==0.0_rk) .and. all(Gp==0.0_rk) .and. dVp==0.0_rk .and. &
            all(Hp==0.0_rk) .and. all(Xp==0.0_rk) .and. all(Jp==0.0_rk)

        call ut%test(ti)%check(name="ansatz_element volume strict orientation", group="core_volume", &
            res=correct, expected=.true.)
        ti = ti + 1
    end subroutine check_ansatz_element_volume_strict

    subroutine check_affine_volume_covariance_cache(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: linear(3,3) = reshape([&
            0.9_rk,0.2_rk,-0.1_rk,-0.3_rk,1.15_rk,0.25_rk,0.2_rk,-0.15_rk,1.1_rk], [3,3])
        real(rk), parameter :: translation(3) = [-0.7_rk,1.2_rk,0.5_rk]
        real(rk), parameter :: center(3) = [0.4_rk,-0.2_rk,0.6_rk]
        type(volume_t) :: volume
        real(rk), allocatable :: Xc_expected(:, :), Xg_expected(:, :)
        real(rk), allocatable :: Wc_before(:), knot1_before(:), knot2_before(:), knot3_before(:)
        real(rk) :: point_before(3), point_after(3), point_expected(3)
        logical :: correct

        call volume%ring(&
            center  = [0.0_rk,0.0_rk,0.0_rk],&
            radius1 = 0.6_rk,&
            radius2 = 1.5_rk,&
            length  = 1.3_rk)
        call volume%sample(counts=[11, 5, 4])
        Xc_expected = affine_points(volume%control_points(), linear, translation, center)
        Xg_expected = affine_points(volume%samples(), linear, translation, center)
        Wc_before = volume%stored_weights()
        knot1_before = volume%knots(1)
        knot2_before = volume%knots(2)
        knot3_before = volume%knots(3)
        point_before = volume%evaluate([0.23_rk,0.47_rk,0.71_rk])
        point_expected = center + matmul(linear,point_before-center) + translation

        call volume%transform(linear=linear, offset=translation, pivot=center)
        point_after = volume%evaluate([0.23_rk,0.47_rk,0.71_rk])

        correct = volume%err%ok .and. &
            maxval(abs(volume%control_points()-Xc_expected)) <= tol .and. &
            maxval(abs(volume%samples()-Xg_expected)) <= tol .and. &
            maxval(abs(point_after-point_expected)) <= tol .and. &
            maxval(abs(volume%stored_weights()-Wc_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(volume%knots(1)-knot1_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(volume%knots(2)-knot2_before)) <= tiny(1.0_rk) .and. &
            maxval(abs(volume%knots(3)-knot3_before)) <= tiny(1.0_rk)

        call ut%test(ti)%check(name="affine volume covariance and cache", group="core_volume", &
            res=correct, expected=.true.)
        ti = ti + 1
    end subroutine check_affine_volume_covariance_cache

    subroutine check_invalid_volume_affine_shape(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: bad_linear(2,2) = reshape([&
            1.0_rk,0.0_rk,0.0_rk,1.0_rk], [2,2])
        type(volume_t) :: volume
        real(rk), allocatable :: Xc_before(:,:), Xg_before(:,:)

        call volume%ring(&
            center  = [0.0_rk,0.0_rk,0.0_rk],&
            radius1 = 0.7_rk,&
            radius2 = 1.4_rk,&
            length  = 1.0_rk)
        call volume%sample(counts=[9, 4, 3])
        Xc_before = volume%control_points()
        Xg_before = volume%samples()

        call volume%transform(linear = bad_linear)
        call volume%err%reset()

        call ut%test(ti)%check(name="invalid volume affine shape is atomic", group="core_volume", &
            res=maxval(abs(volume%control_points()-Xc_before)) <= tiny(1.0_rk) .and. &
                maxval(abs(volume%samples()-Xg_before)) <= tiny(1.0_rk), expected=.true.)
        ti = ti + 1
    end subroutine check_invalid_volume_affine_shape

    ! The sampled parameter grid belongs to the sampled geometry. Independent
    ! tensor queries must not silently replace any part of that sample.
    subroutine check_queries_preserve_sampled(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        real(rk), allocatable :: points(:,:), basis(:,:), cached_basis(:,:), deriv(:,:,:), hess(:,:,:), mixed(:,:)
        real(rk), allocatable :: params1(:), params2(:), params3(:)
        real(rk) :: nearest(3), nearest_param(3)
        real(rk), parameter :: query1(2) = [0.2_rk,0.6_rk], query2(1) = [0.4_rk], query3(2) = [0.3_rk,0.7_rk]
        logical :: correct
        integer :: rational_case

        correct = .true.
        do rational_case = 1, 2
            call volume%box(lengths=[1.0_rk,1.0_rk,1.0_rk], counts=[2,2,2], &
                weights=[1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk])
            if (rational_case == 2) call volume%set_weights(2.0_rk, 2)
            call volume%sample(counts=[3, 4, 5])
            points = volume%samples()
            params1 = volume%parameters(1)
            params2 = volume%parameters(2)
            params3 = volume%parameters(3)
            call volume%basis(Tgc=cached_basis)
            call volume%basis(u=query1,v=query2,w=query3,Tgc=basis)
            call volume%derivative(counts=[2, 2, 2], dTgc=deriv)
            call volume%derivative2(u=query1,v=query2,w=query3,d2Tgc=hess)
            call volume%derivative_order(order=[1,1,0], counts=[2, 3, 2], Dgc=mixed)
            call volume%nearest_sample(point=[1.0_rk,1.0_rk,1.0_rk],position=nearest,parameters=nearest_param)
            correct = correct .and. volume%err%ok .and. all(volume%sample_count() == [3,4,5]) .and. &
                maxval(abs(volume%parameters(1)-params1)) < 1.0e-14_rk .and. &
                maxval(abs(volume%parameters(2)-params2)) < 1.0e-14_rk .and. &
                maxval(abs(volume%parameters(3)-params3)) < 1.0e-14_rk .and. &
                maxval(abs(volume%samples()-points)) < 1.0e-14_rk .and. &
                maxval(abs(nearest_param-[1.0_rk,1.0_rk,1.0_rk])) < 1.0e-14_rk
            call volume%basis(Tgc=basis)
            correct = correct .and. all(shape(basis) == shape(cached_basis))
            if (all(shape(basis) == shape(cached_basis))) then
                correct = correct .and. maxval(abs(basis-cached_basis)) < 1.0e-14_rk
            end if
        end do
        call ut%test(ti)%check(name="volume queries preserve sampled parameter pairing",res=correct, &
            expected=.true.,msg="A basis query changed volume sampling state.",group="core_volume")
        ti = ti + 1
    end subroutine check_queries_preserve_sampled

    subroutine check_element_numbering(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        integer, allocatable :: conn(:,:), stored(:,:)
        logical :: correct

        conn = volume%elements()
        correct = all(shape(conn) == [0,0])
        call volume%box(lengths=[1.0_rk,1.0_rk,1.0_rk],counts=[2,2,2])
        conn = volume%elements()
        correct = correct .and. all(shape(conn) == [1,8])
        if (correct) correct = all(conn(1,:) == [1,2,3,4,5,6,7,8])
        call volume%err%set(code=100,severity=1,category="test",message="test diagnostic", &
            location="volume numbering regression",suggestion="Reset this test diagnostic.")
        stored = volume%elements()
        correct = correct .and. all(shape(stored) == [0,0])
        call ut%test(ti)%check(name="volume elements follow the current space",res=correct, &
            expected=.true.,msg="Incorrect volume element numbering or missing diagnostic guard.",group="core_volume")
        ti = ti + 1
    end subroutine check_element_numbering

    subroutine check_point_evaluator_rejects(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        real(rk), allocatable :: point(:)
        real(rk) :: nan
        logical :: correct

        call volume%box(lengths=[1.0_rk,1.0_rk,1.0_rk],counts=[2,2,2])
        point = volume%evaluate([0.5_rk])
        correct = size(point) == 0
        point = volume%evaluate([0.5_rk,0.5_rk,0.5_rk,0.5_rk])
        correct = correct .and. size(point) == 3
        if (size(point) == 3) correct = correct .and. maxval(abs(point-0.5_rk)) < 1.0e-14_rk
        nan = ieee_value(0.0_rk,ieee_quiet_nan)
        point = volume%evaluate([0.5_rk,nan,0.5_rk])
        correct = correct .and. size(point) == 0
        point = volume%evaluate([0.2_rk,0.4_rk,0.6_rk])
        correct = correct .and. volume%err%ok .and. size(point) == 3
        if (size(point) == 3) correct = correct .and. maxval(abs(point-[0.2_rk,0.4_rk,0.6_rk])) < 1.0e-14_rk
        call ut%test(ti)%check(name="volume point evaluator rejects invalid parameters safely",res=correct, &
            expected=.true.,msg="Invalid volume parameters reached an unchecked evaluator.",group="core_volume")
        ti = ti + 1
    end subroutine check_point_evaluator_rejects

    subroutine check_faces_use_current_tensor(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        integer, allocatable :: face(:)
        integer, parameter :: expected(4,6) = reshape([1,2,3,4, 5,6,7,8, 1,2,5,6, &
            3,4,7,8, 1,3,5,7, 2,4,6,8], [4,6])
        integer :: side
        logical :: correct

        call volume%box(lengths=[1.0_rk,1.0_rk,1.0_rk],counts=[2,2,2])
        correct = .true.
        do side = 1, 6
            face = volume%element_faces(elem=1,face=side)
            correct = correct .and. size(face) == 4
            if (size(face) == 4) correct = correct .and. all(face == expected(:,side))
            face = volume%control_faces(elem=1,face=side)
            correct = correct .and. size(face) == 4
            if (size(face) == 4) correct = correct .and. all(face == expected(:,side))
        end do
        call volume%sample(counts=[2, 2, 2])
        ! Resizing the geometry must update face indices.
        call volume%box(lengths=[1.0_rk,1.0_rk,1.0_rk],counts=[3,2,2])
        face = volume%element_faces(elem=1,face=2)
        correct = correct .and. size(face) == 6
        if (size(face) == 6) correct = correct .and. all(face == [7,8,9,10,11,12])
        face = volume%element_faces(elem=2,face=1)
        correct = correct .and. size(face) == 0
        face = volume%element_faces(elem=1,face=7)
        correct = correct .and. size(face) == 0
        call ut%test(ti)%check(name="volume faces use current tensor connectivity without sampling",res=correct, &
            expected=.true.,msg="Volume face connectivity depends on a stale or missing cache.",group="core_volume")
        ti = ti + 1
    end subroutine check_faces_use_current_tensor

    subroutine check_invalid_volume_tensor_queries(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        real(rk), allocatable :: values(:,:), deriv(:,:,:), hess(:,:,:), before(:,:)
        real(rk) :: nan
        logical :: correct

        call volume%box(lengths=[1.0_rk,1.0_rk,1.0_rk],counts=[2,2,2])
        call volume%sample(counts=[2, 3, 4])
        before = volume%samples()
        call volume%basis(counts=[0, 2, 2], Tgc=values)
        correct = .not. volume%err%ok .and. size(values) == 0
        call volume%err%reset()
        nan = ieee_value(0.0_rk,ieee_quiet_nan)
        call volume%derivative(u=[nan],counts=[1,2,2],dTgc=deriv)
        correct = correct .and. .not. volume%err%ok .and. size(deriv) == 0
        call volume%err%reset()
        call volume%derivative2(u=[real(rk) ::],counts=[1,2,2],d2Tgc=hess)
        correct = correct .and. .not. volume%err%ok .and. size(hess) == 0
        call volume%err%reset()
        correct = correct .and. all(volume%sample_count() == [2,3,4]) .and. &
            maxval(abs(volume%samples()-before)) < 1.0e-14_rk
        call ut%test(ti)%check(name="invalid volume tensor queries preserve samples",res=correct, &
            expected=.true.,msg="Rejected volume query changed sampling state.",group="core_volume")
        ti = ti + 1
    end subroutine check_invalid_volume_tensor_queries

    subroutine check_analysis_uses_caller_owned(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume, unset
        type(diagnostic) :: local_err
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), measure(:), expected(:,:)
        real(rk), allocatable :: expected_gradient(:,:,:), expected_measure(:)
        real(rk), allocatable :: points(:,:), jacobians(:,:,:), expected_points(:,:), expected_jacobians(:,:,:)
        real(rk), allocatable :: point_basis(:), point_gradient(:,:), point(:), jacobian(:,:)
        real(rk) :: point_measure
        logical :: correct, passed(4)
        integer :: i

        call volume%ring(center=[0.0_rk,0.0_rk,0.0_rk],radius1=0.7_rk,radius2=1.4_rk,length=1.3_rk)
        call volume%ansatz_element(1,expected,expected_gradient,expected_measure,quadrature_order=[3,2,2], &
            Xg=expected_points,dXg_dXt=expected_jacobians)
        call volume%err%set(code=777,severity=1,category="test",message="earlier unrelated diagnostic", &
            location="volume analysis regression",suggestion="Reset this test diagnostic.")
        call volume%ansatz_element(1,basis,gradient,measure,quadrature_order=[3,2,2],diagnostic=local_err,Xg=points, &
            dXg_dXt=jacobians)
        correct=local_err%ok .and. .not. volume%err%ok
        if (local_err%ok) correct=correct .and. maxval(abs(basis-expected)) < 1.0e-13_rk .and. &
            maxval(abs(gradient-expected_gradient)) < 1.0e-12_rk .and. &
            maxval(abs(measure-expected_measure)) < 1.0e-13_rk .and. &
            maxval(abs(points-expected_points)) < 1.0e-13_rk .and. &
            maxval(abs(jacobians-expected_jacobians)) < 1.0e-12_rk
        call volume%ansatz(1,1,point_basis,point_gradient,point_measure,quadrature_order=[3,2,2],diagnostic=local_err, &
            Xg=point,dXg_dXt=jacobian)
        correct=correct .and. local_err%ok
        if (local_err%ok) correct=correct .and. maxval(abs(point_basis-expected(:,1))) < 1.0e-13_rk .and. &
            maxval(abs(point_gradient-expected_gradient(:,:,1))) < 1.0e-12_rk .and. &
            abs(point_measure-expected_measure(1)) < 1.0e-13_rk .and. &
            maxval(abs(point-expected_points(:,1))) < 1.0e-13_rk .and. &
            maxval(abs(jacobian-expected_jacobians(:,:,1))) < 1.0e-12_rk
        !$omp parallel do private(basis,gradient,measure,points,jacobians,local_err) shared(volume,passed)
        do i=1,4
            call volume%ansatz_element(merge(0,1,i==2),basis,gradient,measure,quadrature_order=[3,2,2], &
                diagnostic=local_err,Xg=points,dXg_dXt=jacobians)
            if (i==2) then
                passed(i)=.not. local_err%ok .and. size(measure)==0 .and. size(points)==0 .and. size(jacobians)==0
            else
                passed(i)=local_err%ok
                if (local_err%ok) passed(i)=all(measure>0.0_rk) .and. &
                    maxval(abs(sum(basis,dim=1)-1.0_rk)) < 1.0e-12_rk
            end if
        end do
        !$omp end parallel do
        correct=correct .and. all(passed) .and. .not. volume%err%ok
        call unset%ansatz_element(1,basis,gradient,measure,diagnostic=local_err,Xg=points,dXg_dXt=jacobians)
        correct=correct .and. .not. local_err%ok .and. size(measure)==0 .and. &
            size(points)==0 .and. size(jacobians)==0 .and. unset%err%ok
        call unset%ansatz(1,1,point_basis,point_gradient,point_measure,diagnostic=local_err,Xg=point,dXg_dXt=jacobian)
        correct=correct .and. .not. local_err%ok .and. size(point_basis)==0 .and. &
            size(point)==0 .and. size(jacobian)==0 .and. unset%err%ok
        call ut%test(ti)%check(name="volume analysis uses caller-owned diagnostics and buffers",res=correct, &
            expected=.true.,msg="Volume analysis read or changed a shared diagnostic with a private output.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_analysis_uses_caller_owned

    subroutine check_scaled_jacobians_preserve(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(diagnostic) :: err
        real(rk) :: controls(8,3),matrix(3,3),param(3),lo,hi,point_measure
        real(rk), allocatable :: basis(:,:),gradient(:,:,:),measure(:),hessian(:,:,:,:)
        real(rk), allocatable :: point_basis(:),point_gradient(:,:),point_hessian(:,:,:)
        integer :: i,j,k,node,representation
        logical :: correct

        correct=.true.
        do representation=1,2
            matrix=0.0_rk
            if(representation==1) then
                matrix(:,1)=[1.0_rk,1.0_rk,1.0_rk]
                matrix(:,2)=[1.0_rk,1.0_rk+1.0e-8_rk,1.0_rk]
                matrix(:,3)=[1.0_rk,1.0_rk,1.0_rk+1.0e-8_rk]
            else
                matrix(1,1)=1.0e200_rk
                matrix(2,2)=1.0e-200_rk
                matrix(3,3)=1.0_rk
            end if
            do k=0,1
                do j=0,1
                    do i=0,1
                        node=1+i+2*(j+2*k)
                        param=real([i,j,k],rk)
                        controls(node,:)=matmul(matrix,param)
                    end do
                end do
            end do
            call volume%define(counts=[2,2,2],points=controls)
            call volume%ansatz_element(1,basis,gradient,measure,quadrature_order=[1,1,1],d2Tgc_dXg2=hessian,strict=.true., &
                diagnostic=err)
            correct=correct .and. err%ok
            if(err%ok) then
                correct=correct .and. all(ieee_is_finite(gradient)) .and. all(ieee_is_finite(hessian))
                if(representation==1) then
                    correct=correct .and. abs(measure(1)/1.0e-16_rk-1.0_rk)<1.0e-6_rk
                else
                    correct=correct .and. abs(measure(1)-1.0_rk)<1.0e-13_rk
                end if
            end if
            call volume%ansatz(1,1,point_basis,point_gradient,point_measure,quadrature_order=[1,1,1], &
                d2Tgc_dXg2=point_hessian,strict=.true.,diagnostic=err)
            correct=correct .and. err%ok
            if(err%ok) correct=correct .and. all(ieee_is_finite(point_gradient)) .and. &
                all(ieee_is_finite(point_hessian)) .and. abs(point_measure-measure(1))<1.0e-12_rk*measure(1)
        end do
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        controls=volume%control_points()
        lo=1.0e16_rk
        hi=lo+spacing(lo)
        call volume%define(knots_u=[lo,lo,hi,hi],knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], &
            knots_w=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],points=controls,degree=[1,1,1])
        call volume%ansatz_element(1,basis,gradient,measure,quadrature_order=[1,1,1],diagnostic=err)
        correct=correct .and. .not. err%ok .and. volume%err%ok
        call volume%ansatz(1,1,point_basis,point_gradient,point_measure,quadrature_order=[1,1,1],diagnostic=err)
        correct=correct .and. .not. err%ok .and. volume%err%ok
        call ut%test(ti)%check(name="Scaled Jacobians retain orientation and detect rounding", &
            res=correct,expected=.true.,msg="Volume analysis lost finite geometry or accepted unrepresentable quadrature.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_scaled_jacobians_preserve

    subroutine check_retained_grid(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        real(rk), allocatable :: controls(:,:),old_points(:,:),expected(:,:),basis(:,:),axis(:),points(:,:)
        integer, allocatable :: connectivity(:,:),face(:)
        real(rk), parameter :: shift(3)=[0.2_rk,-0.3_rk,0.7_rk]
        real(rk) :: nearest(3),parameter(3)
        integer :: id
        logical :: correct
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call volume%sample(counts=[3, 4, 5])
        controls=volume%control_points()
        old_points=volume%samples()
        axis=volume%parameters(2)
        call volume%basis(Tgc=basis)
        controls=controls+spread(shift,1,size(controls,1))
        call volume%set_control_points(points=controls)
        points=volume%samples()
        connectivity=volume%sample_cells()
        correct=volume%err%ok .and. size(points)==0 .and. size(connectivity)==0 .and. all(volume%sample_count()==0) .and. &
            maxval(abs(volume%parameters(2)-axis))<1.0e-14_rk
        connectivity=volume%sample_cells()
        face=volume%sample_faces(1,1)
        correct=correct .and. size(connectivity)==0 .and. size(face)==0
        call volume%nearest_sample([0.0_rk,0.0_rk,0.0_rk],nearest,parameter,id)
        correct=correct .and. id==0 .and. all(nearest==0.0_rk) .and. all(parameter==0.0_rk)
        call volume%sample()
        expected=old_points+spread(shift,1,size(old_points,1))
        correct=correct .and. volume%err%ok .and. all(volume%sample_count()==[3,4,5]) .and. &
            maxval(abs(volume%samples()-expected))<1.0e-13_rk
        call volume%set_control_points(value=controls(3,2)+0.2_rk,index=3,coordinate=2)
        call volume%sample()
        expected(:,2)=expected(:,2)+0.2_rk*basis(:,3)
        correct=correct .and. volume%err%ok .and. maxval(abs(volume%samples()-expected))<1.0e-13_rk
        call ut%test(ti)%check(name="Bulk and scalar edits reuse the retained parameter grid",res=correct, &
            expected=.true.,msg="A volume edit retained stale samples or lost the grid needed for resampling.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_retained_grid

    subroutine check_rejected_controls(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        real(rk), allocatable :: controls(:,:),bad_controls(:,:),points(:,:),weights(:)
        real(rk) :: nan
        logical :: correct
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call volume%sample(counts=[3, 3, 3])
        controls=volume%control_points()
        points=volume%samples()
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call volume%set_control_points(points=controls(1:7,:))
        correct=.not. volume%err%ok
        call volume%err%reset()
        correct=correct .and. maxval(abs(volume%control_points()-controls))<1.0e-14_rk .and. &
            maxval(abs(volume%samples()-points))<1.0e-14_rk
        bad_controls=controls
        bad_controls(7,3)=nan
        call volume%set_control_points(points=bad_controls)
        correct=correct .and. .not. volume%err%ok
        call volume%err%reset()
        call volume%set_control_points(value=nan,index=1,coordinate=1)
        correct=correct .and. .not. volume%err%ok
        call volume%err%reset()
        call volume%set_weights(weights=[1.0_rk,1.0_rk])
        correct=correct .and. .not. volume%err%ok
        call volume%err%reset()
        weights=spread(1.0_rk,1,8)
        weights(4)=0.0_rk
        call volume%set_weights(weights=weights)
        correct=correct .and. .not. volume%err%ok
        call volume%err%reset()
        call volume%set_weights(value=2.0_rk,index=0)
        correct=correct .and. .not. volume%err%ok
        call volume%err%reset()
        weights=volume%stored_weights()
        correct=correct .and. size(weights)==0 .and. maxval(abs(volume%control_points()-controls))<1.0e-14_rk .and. &
            maxval(abs(volume%samples()-points))<1.0e-14_rk .and. all(volume%sample_count()==[3,3,3])
        call ut%test(ti)%check(name="Rejected control edits preserve geometry and samples",res=correct, &
            expected=.true.,msg="A rejected volume edit partially changed data or materialized implicit weights.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_rejected_controls

    subroutine check_rational_weight_gauge(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        real(rk), allocatable :: controls(:,:),polynomial(:),weights(:),actual(:)
        real(rk), parameter :: xi(3)=[0.23_rk,0.37_rk,0.61_rk]
        real(rk) :: expected(3)
        integer :: i
        logical :: correct
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        controls=volume%control_points()
        call volume%basis(parameters=xi,Tgc=polynomial)
        weights=[(real(i,rk),i=1,8)]
        expected=matmul(polynomial*weights,controls)/sum(polynomial*weights)
        call volume%set_weights(weights=weights)
        actual=volume%evaluate(xi)
        correct=volume%err%ok .and. volume%is_rational() .and. maxval(abs(actual-expected))<1.0e-13_rk
        call volume%set_weights(weights=1.0e150_rk*weights)
        actual=volume%evaluate(xi)
        correct=correct .and. volume%err%ok .and. maxval(abs(actual-expected))<1.0e-13_rk
        call volume%set_weights(weights=spread(3.0_rk,1,8))
        actual=volume%evaluate(xi)
        correct=correct .and. volume%err%ok .and. .not. volume%is_rational() .and. maxval(abs(actual-xi))<1.0e-13_rk
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call volume%set_weights(value=2.0_rk,index=3)
        weights=volume%stored_weights()
        correct=correct .and. volume%err%ok .and. size(weights)==8
        if(size(weights)==8) then
            correct=correct .and. weights(3)==2.0_rk .and. abs(sum(weights)-9.0_rk)<1.0e-14_rk
            expected=matmul(polynomial*weights,controls)/sum(polynomial*weights)
            actual=volume%evaluate(xi)
            correct=correct .and. maxval(abs(actual-expected))<1.0e-13_rk
        end if
        call ut%test(ti)%check(name="volume weight overloads preserve the rational quotient and gauge",res=correct, &
            expected=.true.,msg="Volume bulk/scalar weights violated rational geometry or uniform-weight classification.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_rational_weight_gauge

    subroutine check_atomic_sampling(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        real(rk), allocatable :: points(:,:),axis(:),bad_rows(:,:)
        logical :: correct
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call volume%sample(counts=[3, 4, 5])
        points=volume%samples()
        axis=volume%parameters(1)
        call volume%sample(counts=[7, 2, 0])
        correct=.not. volume%err%ok
        call volume%err%reset()
        correct=correct .and. maxval(abs(volume%samples()-points))<1.0e-14_rk .and. &
            maxval(abs(volume%parameters(1)-axis))<1.0e-14_rk .and. all(volume%sample_count()==[3,4,5])
        bad_rows=reshape([0.2_rk,0.4_rk,0.3_rk,0.5_rk,0.7_rk,0.9_rk],[2,3])
        bad_rows(2,3)=ieee_value(0.0_rk,ieee_quiet_nan)
        call volume%sample(parameters=bad_rows)
        correct=correct .and. .not. volume%err%ok
        call volume%err%reset()
        correct=correct .and. maxval(abs(volume%samples()-points))<1.0e-14_rk .and. &
            maxval(abs(volume%parameters(1)-axis))<1.0e-14_rk .and. all(volume%sample_count()==[3,4,5])
        call ut%test(ti)%check(name="volume sampling rejects later axes and paired values atomically",res=correct, &
            expected=.true.,msg="Failed volume sampling changed the previous points, parameters, or counts.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_atomic_sampling

    subroutine check_paired_sampling(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        real(rk) :: rows(3,4),nan
        real(rk), allocatable :: basis(:,:),gradient(:,:,:),hessian(:,:,:),mixed(:,:)
        real(rk), allocatable :: point_basis(:),point_gradient(:,:),point_hessian(:,:),point_mixed(:),controls(:,:),points(:,:)
        logical :: correct
        integer :: i
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call volume%set_weights(value=2.0_rk,index=3)
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        rows(1,:)=[0.13_rk,0.31_rk,0.77_rk,nan]
        rows(2,:)=[0.61_rk,0.42_rk,0.23_rk,nan]
        rows(3,:)=[0.37_rk,0.83_rk,0.51_rk,nan]
        call volume%sample(counts=[1, 0, 0], parameters=rows, u=[nan])
        correct=volume%err%ok .and. all(volume%sample_count()==[3,1,1]) .and. size(volume%parameters(1))==0
        if(volume%err%ok) then
            call volume%basis(Tgc=basis)
            call volume%derivative(dTgc=gradient)
            call volume%derivative2(d2Tgc=hessian)
            call volume%derivative_order(order=[1,1,0],Dgc=mixed)
            correct=correct .and. size(basis,1)==3 .and. size(gradient,1)==3 .and. size(hessian,1)==3
            do i=1,3
                call volume%basis(parameters=rows(i,1:3),Tgc=point_basis)
                call volume%derivative(parameters=rows(i,1:3),dTgc=point_gradient)
                call volume%derivative2(parameters=rows(i,1:3),d2Tgc=point_hessian)
                call volume%derivative_order(parameters=rows(i,1:3),order=[1,1,0],Dgc=point_mixed)
                correct=correct .and. maxval(abs(basis(i,:)-point_basis))<1.0e-13_rk .and. &
                    maxval(abs(gradient(i,:,:)-point_gradient))<1.0e-12_rk .and. &
                    maxval(abs(hessian(i,:,:)-point_hessian))<1.0e-11_rk .and. &
                    maxval(abs(mixed(i,:)-point_mixed))<1.0e-12_rk
            end do
            points=volume%samples()
            controls=volume%control_points()
            call volume%set_control_points(points=controls+0.5_rk)
            correct=correct .and. all(volume%sample_count()==0)
            call volume%sample()
            correct=correct .and. volume%err%ok .and. all(volume%sample_count()==[3,1,1]) .and. &
                maxval(abs(volume%samples()-points-0.5_rk))<1.0e-13_rk
        end if
        call ut%test(ti)%check(name="Paired rows override grids for cached queries",res=correct, &
            expected=.true.,msg="Volume paired sampling or retained-grid evaluation lost its parameter pairing.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_paired_sampling

    subroutine check_selected_hessians(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume(2), missing
        real(rk), parameter :: knot1(7)=[0.0_rk,0.0_rk,0.0_rk,0.4_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot(6)=[0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: xi(3)=[0.63_rk,0.41_rk,0.32_rk]
        integer, parameter :: ids(7)=[36,1,14,14,0,37,8]
        real(rk) :: controls(36,1), weights(36), expected_h(21,3), expected_g(7,3), expected_b(7), nan
        real(rk), allocatable :: h(:,:), g(:,:), basis(:), selected_h(:,:), selected_g(:,:), selected_b(:), only_h(:,:)
        integer :: model, i, a
        logical :: correct

        controls=0.0_rk
        weights=[(0.5_rk+0.03_rk*i,i=1,36)]
        call volume(1)%define(knot1,knot,knot,controls)
        call volume(2)%define(knot1,knot,knot,controls,weights)
        correct=.true.
        do model=1,2
            call volume(model)%derivative2(xi,h,g,basis)
            expected_h=0.0_rk
            expected_g=0.0_rk
            expected_b=0.0_rk
            do i=1,size(ids)
                if(ids(i)<1 .or. ids(i)>36) cycle
                expected_b(i)=basis(ids(i))
                expected_g(i,:)=g(ids(i),:)
                do a=1,3
                    expected_h((a-1)*size(ids)+i,:)=h((a-1)*36+ids(i),:)
                end do
            end do
            call volume(model)%derivative2(xi,selected_h,selected_g,selected_b,ids)
            correct=correct .and. all(shape(selected_h)==[21,3]) .and. &
                maxval(abs(selected_h-expected_h))<1.0e-12_rk .and. &
                maxval(abs(selected_g-expected_g))<1.0e-12_rk .and. maxval(abs(selected_b-expected_b))<1.0e-13_rk
            call volume(model)%derivative2(xi,only_h,elem=ids)
            correct=correct .and. maxval(abs(only_h-expected_h))<1.0e-12_rk
            call volume(model)%derivative2(xi,only_h,Tgc=selected_b,elem=ids)
            correct=correct .and. maxval(abs(only_h-expected_h))<1.0e-12_rk .and. &
                maxval(abs(selected_b-expected_b))<1.0e-13_rk
            call volume(model)%derivative2(xi,only_h,dTgc=selected_g,elem=ids)
            correct=correct .and. maxval(abs(only_h-expected_h))<1.0e-12_rk .and. &
                maxval(abs(selected_g-expected_g))<1.0e-12_rk
            call volume(model)%derivative2(xi,selected_h,selected_g,selected_b,elem=[integer::])
            correct=correct .and. all(shape(selected_h)==[0,3]) .and. &
                all(shape(selected_g)==[0,3]) .and. size(selected_b)==0 .and. volume(model)%err%ok
        end do
        call missing%derivative2(xi,selected_h,selected_g,selected_b)
        correct=correct .and. .not.missing%err%ok .and. size(selected_h)==0 .and. &
            size(selected_g)==0 .and. size(selected_b)==0
        call volume(1)%derivative2([0.2_rk,0.3_rk],selected_h,selected_g,selected_b)
        correct=correct .and. .not.volume(1)%err%ok .and. size(selected_h)==0 .and. &
            size(selected_g)==0 .and. size(selected_b)==0
        call volume(1)%err%reset()
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call volume(1)%derivative2([xi(1),nan,xi(3)],selected_h)
        correct=correct .and. .not.volume(1)%err%ok .and. size(selected_h)==0
        call volume(1)%err%reset()
        call volume(1)%derivative2(xi,h)
        call volume(1)%derivative2([xi,nan],only_h)
        correct=correct .and. volume(1)%err%ok .and. maxval(abs(only_h-h))<1.0e-12_rk
        call ut%test(ti)%check(name="Selected Hessians preserve normalization and optional outputs", &
            res=correct,expected=.true.,msg="Selected Hessian packing, repeated IDs, optional outputs or input checks failed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_selected_hessians

    subroutine check_analytic_hessians(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume(2)
        real(rk), parameter :: knot(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], xi(3)=[0.23_rk,0.41_rk,0.63_rk]
        real(rk), parameter :: weights(8)=[1.0_rk,2.0_rk,0.8_rk,1.1_rk,0.6_rk,1.5_rk,0.9_rk,1.3_rk]
        real(rk), parameter :: step=1.0e-5_rk, u(3)=[-0.2_rk,xi(1),1.0_rk], w(2)=[xi(3),1.2_rk]
        real(rk) :: controls(8,1), plus_xi(3), minus_xi(3)
        real(rk), allocatable :: h(:,:), g(:,:), basis(:), plus(:,:), minus(:,:), mixed(:), rows(:,:)
        real(rk), allocatable :: grid_h(:,:,:), grid_g(:,:,:), grid_b(:,:), only_h(:,:,:), lower_g(:,:,:), lower_b(:,:)
        integer :: model, a, b, order(3), point
        logical :: correct

        controls=0.0_rk
        call volume(1)%define(knot,knot,knot,controls,wrap_parameters=[.true.,.false.,.false.])
        call volume(2)%define(knot,knot,knot,controls,weights,wrap_parameters=[.true.,.false.,.false.])
        correct=.true.
        do model=1,2
            call volume(model)%derivative2(xi,h)
            do a=1,3
                plus_xi=xi
                minus_xi=xi
                plus_xi(a)=plus_xi(a)+step
                minus_xi(a)=minus_xi(a)-step
                call volume(model)%derivative(plus_xi,plus)
                call volume(model)%derivative(minus_xi,minus)
                do b=1,3
                    order=0
                    order(a)=order(a)+1
                    order(b)=order(b)+1
                    call volume(model)%derivative_order(xi,order,mixed)
                    correct=correct .and. maxval(abs(h((a-1)*8+1:a*8,b)-mixed))<1.0e-12_rk .and. &
                        maxval(abs(h((a-1)*8+1:a*8,b)-(plus(:,b)-minus(:,b))/(2.0_rk*step)))<1.0e-8_rk
                end do
            end do
            if(model==1) correct=correct .and. abs(h(1,2)-(1.0_rk-xi(3)))<1.0e-13_rk .and. &
                abs(h(1,3)-(1.0_rk-xi(2)))<1.0e-13_rk .and. abs(h(9,3)-(1.0_rk-xi(1)))<1.0e-13_rk .and. &
                abs(h(1,1))+abs(h(9,2))+abs(h(17,3))<1.0e-13_rk
            call volume(model)%derivative2(u=u,v=[xi(2)],w=w,d2Tgc=grid_h,dTgc=grid_g,Tgc=grid_b)
            call volume(model)%derivative2(u=u,v=[xi(2)],w=w,d2Tgc=only_h)
            correct=correct .and. maxval(abs(grid_h-only_h))<1.0e-12_rk
            call volume(model)%derivative2(u=u,v=[xi(2)],w=w,d2Tgc=only_h,dTgc=lower_g)
            correct=correct .and. maxval(abs(grid_h-only_h))<1.0e-12_rk .and. &
                maxval(abs(grid_g-lower_g))<1.0e-12_rk
            call volume(model)%derivative2(u=u,v=[xi(2)],w=w,d2Tgc=only_h,Tgc=lower_b)
            correct=correct .and. maxval(abs(grid_h-only_h))<1.0e-12_rk .and. &
                maxval(abs(grid_b-lower_b))<1.0e-13_rk
            call cad_grid%ndgrid(u,[xi(2)],w,rows)
            do point=1,size(rows,1)
                call volume(model)%derivative2(rows(point,:),h,g,basis)
                correct=correct .and. maxval(abs(grid_h(point,:,:)-h))<1.0e-12_rk .and. &
                    maxval(abs(grid_g(point,:,:)-g))<1.0e-12_rk .and. &
                    maxval(abs(grid_b(point,:)-basis))<1.0e-13_rk
            end do
            correct=correct .and. volume(model)%err%ok .and. maxval(abs(grid_h(4:6,:,:)))==0.0_rk
        end do
        call ut%test(ti)%check(name="Hessians agree with analytic and finite-difference derivatives", &
            res=correct,expected=.true.,msg="Mixed Hessian derivatives, vector packing or omitted lower outputs failed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_analytic_hessians

    subroutine check_strided_batches(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume(2), missing
        real(rk), parameter :: knot(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(8,3), weights(8), rows(8,8), u,v,w,nan
        real(rk), parameter :: empty(0,3)=0.0_rk
        real(rk), allocatable :: points(:,:), single(:), basis(:), cached(:,:), params1(:),params2(:),params3(:)
        real(rk), allocatable :: rejected(:,:)
        integer :: i, model
        logical :: correct

        do i=1,8
            u=real(mod(i-1,2),rk)
            v=real(mod((i-1)/2,2),rk)
            w=real((i-1)/4,rk)
            controls(i,:)=[u+0.15_rk*v*w,v+0.2_rk*u*w,w+0.1_rk*u*v]
            weights(i)=0.6_rk+0.15_rk*i
        end do
        call volume(1)%define(knot,knot,knot,controls,wrap_parameters=[.true.,.false.,.false.])
        call volume(2)%define(knot,knot,knot,controls,weights,wrap_parameters=[.true.,.false.,.false.])
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        rows=nan
        rows(1:8:2,1)=[-0.2_rk,0.4_rk,1.0_rk,1.4_rk]
        rows(1:8:2,3)=[0.1_rk,0.6_rk,0.2_rk,0.9_rk]
        rows(1:8:2,5)=[0.3_rk,0.7_rk,1.0_rk,0.2_rk]
        correct=.true.
        do model=1,2
            call volume(model)%sample(counts=[2, 3, 2])
            cached=volume(model)%samples()
            params1=volume(model)%parameters(1)
            params2=volume(model)%parameters(2)
            params3=volume(model)%parameters(3)
            points=volume(model)%evaluate(rows(1:8:2,1:8:2))
            correct=correct .and. all(shape(points)==[4,3])
            do i=1,4
                single=volume(model)%evaluate([rows(2*i-1,1),rows(2*i-1,3),rows(2*i-1,5),nan])
                call volume(model)%basis([rows(2*i-1,1),rows(2*i-1,3),rows(2*i-1,5)],basis)
                correct=correct .and. maxval(abs(points(i,:)-single))<1.0e-13_rk .and. &
                    maxval(abs(points(i,:)-matmul(basis,controls)))<1.0e-13_rk
            end do
            rejected=volume(model)%evaluate(empty)
            correct=correct .and. all(shape(rejected)==[0,3])
            rejected=volume(model)%evaluate(rows(:,1:2))
            correct=correct .and. all(shape(rejected)==[0,0])
            rows(1,3)=nan
            rejected=volume(model)%evaluate(rows(1:8:2,1:8:2))
            correct=correct .and. all(shape(rejected)==[0,0])
            rows(1,3)=0.1_rk
            correct=correct .and. volume(model)%err%ok .and. all(volume(model)%sample_count()==[2,3,2]) .and. &
                maxval(abs(volume(model)%samples()-cached))<1.0e-14_rk .and. &
                all(volume(model)%parameters(1)==params1) .and. all(volume(model)%parameters(2)==params2) .and. &
                all(volume(model)%parameters(3)==params3)
        end do
        rejected=missing%evaluate(empty)
        correct=correct .and. missing%err%ok .and. all(shape(rejected)==[0,0])
        call ut%test(ti)%check(name="Strided paired evaluation preserves the sample cache", &
            res=correct,expected=.true.,msg="Batch geometry evaluation lost pairing, input validation or cached state.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_strided_batches

    subroutine check_basis_normalization(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: knot1(5)=[0.0_rk,0.0_rk,0.4_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], xi(3)=[0.63_rk,0.31_rk,0.57_rk]
        integer, parameter :: nc(3)=[3,2,2], degree(3)=[1,1,1], ids(7)=[12,1,5,5,0,13,8]
        real(rk), parameter :: local_weights(7)=[0.8_rk,2.0_rk,1.3_rk,0.9_rk,1.7_rk,0.6_rk,1.1_rk]
        real(rk), parameter :: step=1.0e-5_rk
        real(rk) :: weights(12), expected(7), plus_xi(3), minus_xi(3), rows(3,3)
        real(rk), allocatable :: dense(:), dense_g(:,:), values(:), gradient(:,:), polynomial(:), scaled(:)
        real(rk), allocatable :: plus(:), minus(:), grid(:,:), grid_g(:,:,:), grid_values(:,:)
        integer :: i,d
        logical :: correct

        weights=[(0.7_rk+0.08_rk*i,i=1,12)]
        call splines%volume_basis(xi, knot1, knot, knot, degree, nc, tgc=dense, wc=weights)
        call splines%volume_basis(xi, knot1, knot, knot, degree, nc, tgc=dense, dtgc=dense_g, wc=weights)
        call splines%volume_basis(xi, knot1, knot, knot, degree, nc, tgc=values, dtgc=gradient, wc=weights, elem=ids)
        expected=0.0_rk
        correct=.true.
        do i=1,size(ids)
            if(ids(i)<1 .or. ids(i)>12) cycle
            expected(i)=dense(ids(i))
            correct=correct .and. maxval(abs(gradient(i,:)-dense_g(ids(i),:)))<1.0e-13_rk
        end do
        correct=correct .and. maxval(abs(values-expected))<1.0e-13_rk .and. abs(sum(values)-1.0_rk)>1.0e-3_rk
        call splines%volume_basis(xi, knot1, knot, knot, degree, nc, tgc=polynomial, elem=ids)
        expected=polynomial*local_weights
        expected=expected/sum(expected)
        call splines%volume_basis(xi, knot1, knot, knot, degree, nc, tgc=values, wc=local_weights, elem=ids)
        correct=correct .and. maxval(abs(values-expected))<1.0e-13_rk
        call splines%volume_basis(xi, knot1, knot, knot, degree, nc, tgc=values, dtgc=gradient, wc=local_weights, &
            elem=ids)
        correct=correct .and. maxval(abs(values-expected))<1.0e-13_rk .and. &
            maxval(abs(sum(gradient,dim=1)))<1.0e-12_rk
        do d=1,3
            plus_xi=xi
            minus_xi=xi
            plus_xi(d)=plus_xi(d)+step
            minus_xi(d)=minus_xi(d)-step
            call splines%volume_basis(plus_xi, knot1, knot, knot, degree, nc, tgc=plus, wc=local_weights, elem=ids)
            call splines%volume_basis(minus_xi, knot1, knot, knot, degree, nc, tgc=minus, wc=local_weights, elem=ids)
            correct=correct .and. maxval(abs(gradient(:,d)-(plus-minus)/(2.0_rk*step)))<1.0e-8_rk
        end do
        call splines%volume_basis(xi, knot1, knot, knot, degree, nc, tgc=scaled, wc=local_weights*1.0e-200_rk, elem=ids)
        correct=correct .and. maxval(abs(scaled-values))<1.0e-13_rk
        call splines%volume_basis(xi, knot1, knot, knot, degree, nc, tgc=scaled, wc=local_weights*1.0e200_rk, elem=ids)
        correct=correct .and. maxval(abs(scaled-values))<1.0e-13_rk
        rows(1,:)=xi
        rows(2,:)=[0.17_rk,0.42_rk,0.78_rk]
        rows(3,:)=[0.91_rk,0.62_rk,0.26_rk]
        call splines%volume_basis(rows, knot1, knot, knot, degree, nc, tgc=grid, wc=weights, ng=[2,1,1])
        call splines%volume_basis(rows, knot1, knot, knot, degree, nc, tgc=grid_values, dtgc=grid_g, wc=weights, &
            ng=[2,1,1])
        correct=correct .and. all(shape(grid)==[2,12]) .and. maxval(abs(grid-grid_values))<1.0e-13_rk
        do i=1,2
            plus_xi=rows(i,:)
            call splines%volume_basis(plus_xi, knot1, knot, knot, degree, nc, tgc=dense, dtgc=dense_g, wc=weights)
            correct=correct .and. maxval(abs(grid(i,:)-dense))<1.0e-13_rk .and. &
                maxval(abs(grid_g(i,:,:)-dense_g))<1.0e-12_rk
        end do
        call splines%volume_basis([1.0e-200_rk,1.0e-200_rk,1.0e-200_rk], knot, knot, knot, degree, [2,2,2], tgc=values, &
            wc=[1.0e-300_rk,1.0e300_rk,1.0e300_rk,1.0e300_rk,1.0e-300_rk], elem=[1,8,8,0,9])
        correct=correct .and. maxval(abs(values-[1.0_rk/3,1.0_rk/3,1.0_rk/3,0.0_rk,0.0_rk]))<1.0e-13_rk
        call splines%volume_basis([0.0_rk,0.0_rk,0.0_rk], knot, knot, knot, degree, [2,2,2], tgc=values, &
            wc=[1.0e300_rk,1.0e-300_rk,1.0e300_rk,1.0e300_rk,1.0e-300_rk], elem=[8,1,8,0,9])
        correct=correct .and. all(values==[0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk])
        call splines%volume_basis(xi, knot, knot, knot, degree, [2,2,2], tgc=values, wc=[1.0_rk,-1.0_rk], elem=[1,8])
        correct=correct .and. all(values==0.0_rk)
        call ut%test(ti)%check(name="volume basis preserves selection and local weight normalization", &
            res=correct,expected=.true.,msg="Volume basis changed list normalization, gauge or row counts.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_basis_normalization

    subroutine check_derivative_contraction(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume(2)
        real(rk), parameter :: knot1(7)=[0.0_rk,0.0_rk,0.0_rk,0.4_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot3(6)=[0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: xi(3)=[0.57_rk,0.27_rk,0.39_rk], step=1.0e-5_rk
        real(rk) :: controls(24,3), weights(24), u,v,w,paired(2,3), nan
        real(rk), allocatable :: basis(:), first_basis(:), second_basis(:), gradient(:,:), first_gradient(:,:), hessian(:,:)
        real(rk), allocatable :: plus(:), minus(:), points(:,:)
        integer :: i,d,model
        logical :: correct

        do i=1,24
            u=real(mod(i-1,4),rk)/3.0_rk
            v=real(mod((i-1)/4,2),rk)
            w=real((i-1)/8,rk)/2.0_rk
            controls(i,:)=[u+0.2_rk*v*w,v+0.1_rk*u*w,w+0.15_rk*u*v]
            weights(i)=0.8_rk+0.01_rk*i+0.1_rk*sin(real(i,rk))
        end do
        call volume(1)%define(knot1,knot2,knot3,controls,degree=[2,1,2])
        call volume(2)%define(knot1,knot2,knot3,controls,weights,degree=[2,1,2])
        correct=.true.
        do model=1,2
            call volume(model)%basis(xi,basis)
            call volume(model)%derivative(xi,gradient)
            call volume(model)%derivative(xi,first_gradient,first_basis)
            call volume(model)%derivative2(xi,hessian,first_gradient,second_basis)
            correct=correct .and. maxval(abs(basis-first_basis))<1.0e-13_rk .and. &
                maxval(abs(basis-second_basis))<1.0e-13_rk .and. maxval(abs(gradient-first_gradient))<1.0e-12_rk .and. &
                abs(sum(basis)-1.0_rk)<1.0e-13_rk .and. maxval(abs(sum(gradient,dim=1)))<1.0e-12_rk
            do d=1,3
                paired(1,:)=xi
                paired(2,:)=xi
                paired(1,d)=paired(1,d)-step
                paired(2,d)=paired(2,d)+step
                points=volume(model)%evaluate(paired)
                correct=correct .and. maxval(abs((points(2,:)-points(1,:))/(2.0_rk*step)- &
                    matmul(transpose(controls),gradient(:,d))))<1.0e-8_rk
                call volume(model)%basis(paired(1,:),minus)
                call volume(model)%basis(paired(2,:),plus)
                correct=correct .and. maxval(abs((plus-minus)/(2.0_rk*step)-gradient(:,d)))<1.0e-8_rk
            end do
        end do
        call volume(1)%basis([0.2_rk,0.3_rk],basis)
        correct=correct .and. .not.volume(1)%err%ok .and. size(basis)==0
        call volume(1)%err%reset()
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call volume(1)%derivative([xi(1),nan,xi(3)],gradient,first_basis)
        correct=correct .and. .not.volume(1)%err%ok .and. size(gradient)==0 .and. size(first_basis)==0
        call ut%test(ti)%check(name="Basis contraction agrees with low-order geometry derivatives", &
            res=correct,expected=.true.,msg="Basis-only, gradient-only or contracted geometry derivatives disagree.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_derivative_contraction

    subroutine check_scaled_integrals(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(diagnostic) :: err
        real(rk) :: controls(8,3),matrix(3,3),value,expected,reference,weights(8),factors(3)
        real(rk), allocatable :: basis(:,:),gradient(:,:,:),measure(:)
        integer :: representation,i,j,k,node
        logical :: correct

        correct=.true.
        do representation=1,2
            matrix=0.0_rk
            if(representation==1) then
                matrix(1,1)=1.0e200_rk
                matrix(2,2)=1.0e-200_rk
                matrix(3,3)=1.0_rk
                expected=1.0_rk
            else
                matrix(:,1)=[1.0_rk,1.0_rk,1.0_rk]
                matrix(:,2)=[1.0_rk,1.0_rk+1.0e-8_rk,1.0_rk]
                matrix(:,3)=[1.0_rk,1.0_rk,1.0_rk+1.0e-8_rk]
                expected=1.0e-16_rk
            end if
            do k=0,1
                do j=0,1
                    do i=0,1
                        node=1+i+2*(j+2*k)
                        controls(node,:)=matmul(matrix,real([i,j,k],rk))
                    end do
                end do
            end do
            call volume%define(counts=[2,2,2],points=controls)
            ! At the exact midpoint, zero cross columns remain representable even at extreme scales.
            call volume%volume(value,quadrature_order=[1,1,1],strict=.true.,diagnostic=err)
            correct=correct .and. err%ok .and. abs(value/expected-1.0_rk)<1.0e-6_rk
            call volume%ansatz_element(1,basis,gradient,measure,quadrature_order=[1,1,1],strict=.true.,diagnostic=err)
            correct=correct .and. err%ok .and. abs(sum(measure)/value-1.0_rk)<1.0e-12_rk
        end do
        weights=[(0.7_rk+0.1_rk*i,i=1,8)]
        factors=[1.0_rk,1.0e-200_rk,1.0e200_rk]
        reference=0.0_rk
        do representation=1,3
            call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2],weights=weights*factors(representation))
            call volume%volume(value,quadrature_order=[4,4,4],diagnostic=err)
            if(representation==1) reference=value
            correct=correct .and. err%ok .and. value>0.0_rk .and. abs(value-reference)<1.0e-12_rk
            call volume%ansatz_element(1,basis,gradient,measure,quadrature_order=[4,4,4],diagnostic=err)
            correct=correct .and. err%ok .and. abs(sum(measure)-value)<1.0e-12_rk
        end do
        call ut%test(ti)%check(name="Integration matches scaled IGA measures across weight gauges", &
            res=correct,expected=.true.,msg="Extreme midpoint affine measures or rational gauge changed during integration.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_scaled_integrals

    subroutine check_unsigned_volume(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(diagnostic) :: local_err
        real(rk), parameter :: knot1(5)=[0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(12,3),value
        real(rk), allocatable :: cached(:,:),axis(:)
        integer :: i,j,k,node
        logical :: correct,passed(4)

        do k=0,1
            do j=0,1
                do i=0,2
                    node=1+i+3*(j+2*k)
                    controls(node,:)=[real(merge(1,0,i==1),rk),real(j,rk),real(k,rk)]
                end do
            end do
        end do
        call volume%define(knot1,knot,knot,controls,degree=[1,1,1])
        call volume%sample(counts=[3, 2, 2])
        cached=volume%samples()
        axis=volume%parameters(1)
        call volume%volume(value,quadrature_order=[1,1,1],diagnostic=local_err)
        correct=local_err%ok .and. abs(value-2.0_rk)<1.0e-13_rk
        call volume%volume(value,quadrature_order=[1,1,1],diagnostic=local_err,warn_reversed=.true.)
        call ut%test(ti)%check(name="An orientation warning retains the complete unsigned volume", &
            res=local_err%has_warning().and.local_err%get_code()==1301.and.volume%err%ok.and.abs(value-2.0_rk)<1.0e-13_rk, &
            expected=.true.,group="core_volume")
        ti = ti + 1
        call volume%volume(value,quadrature_order=[1,1,1],strict=.true.,diagnostic=local_err,warn_reversed=.true.)
        correct=correct .and. local_err%has_error() .and. volume%err%ok .and. abs(value-1.0_rk)<1.0e-13_rk
        call volume%err%set(code=100,severity=1,category="test",message="existing diagnostic", &
            location="integration test",suggestion="Reset after caller-owned diagnostics are checked.")
        call volume%volume(value)
        correct=correct .and. value==0.0_rk .and. .not.volume%err%ok
        passed=.false.
        !$omp parallel do private(value,local_err) shared(volume,passed)
        do i=1,4
            call volume%volume(value,quadrature_order=[1,1,1],strict=i==2,diagnostic=local_err)
            if(i==2) then
                passed(i)=.not.local_err%ok .and. abs(value-1.0_rk)<1.0e-13_rk
            else
                passed(i)=local_err%ok .and. abs(value-2.0_rk)<1.0e-13_rk
            end if
        end do
        !$omp end parallel do
        correct=correct .and. all(passed) .and. .not.volume%err%ok
        call volume%err%reset()
        correct=correct .and. all(volume%sample_count()==[3,2,2]) .and. all(volume%parameters(1)==axis) .and. &
            maxval(abs(volume%samples()-cached))<1.0e-14_rk
        call ut%test(ti)%check(name="Strict integration retains valid cells and private diagnostics", &
            res=correct,expected=.true.,msg="Partial integration, thread-private diagnostics or sample caches changed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_unsigned_volume

    subroutine check_partial_measures(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,missing
        type(diagnostic) :: err
        real(rk), parameter :: knot(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: spans(5)=[0.0_rk,0.0_rk,1.0_rk,2.0_rk,2.0_rk]
        real(rk) :: controls(12,3),lo,unit,value
        integer :: i,j,k,node
        logical :: correct

        call missing%volume(value,diagnostic=err)
        correct=.not.err%ok .and. value==0.0_rk .and. missing%err%ok
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call volume%volume(value,quadrature_order=[1,0,1],diagnostic=err)
        correct=correct .and. .not.err%ok .and. value==0.0_rk .and. volume%err%ok
        call volume%define(counts=[2,2,2],points=reshape([(0.0_rk,i=1,16)],[8,2]))
        call volume%volume(value,diagnostic=err)
        correct=correct .and. .not.err%ok .and. value==0.0_rk .and. volume%err%ok
        do k=0,1
            do j=0,1
                do i=0,2
                    node=1+i+3*(j+2*k)
                    controls(node,:)=real([i,j,k],rk)
                end do
            end do
        end do
        lo=1.0e16_rk
        unit=spacing(lo)
        call volume%define([lo,lo,lo+unit,lo+17*unit,lo+17*unit],knot,knot,controls,degree=[1,1,1])
        call volume%volume(value,quadrature_order=[1,1,1],diagnostic=err)
        correct=correct .and. .not.err%ok .and. volume%err%ok .and. abs(value-1.0_rk)<1.0e-13_rk
        controls(3:12:3,1)=1.0_rk
        call volume%define(spans,knot,knot,controls,degree=[1,1,1])
        call volume%volume(value,quadrature_order=[1,1,1],diagnostic=err)
        correct=correct .and. .not.err%ok .and. volume%err%ok .and. abs(value-1.0_rk)<1.0e-13_rk
        controls(:,1)=0.0_rk
        controls(2:12:3,1)=1.0e308_rk
        call volume%define(spans,knot,knot,controls,degree=[1,1,1])
        call volume%volume(value,quadrature_order=[1,1,1],diagnostic=err)
        correct=correct .and. .not.err%ok .and. volume%err%ok .and. ieee_is_finite(value) .and. value>0.0_rk
        call ut%test(ti)%check(name="Integration retains partial measures and rejects invalid input", &
            res=correct,expected=.true.,msg="Integration accepted invalid or unrepresentable quadrature data.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_partial_measures

    subroutine check_repeated_spans(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(diagnostic) :: err
        real(rk), parameter :: knot1(8)=[-0.5_rk,0.0_rk,0.0_rk,0.4_rk,0.4_rk,1.0_rk,1.0_rk,1.5_rk]
        real(rk), parameter :: knot(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: greville(5)=[0.0_rk,0.2_rk,0.4_rk,0.7_rk,1.0_rk], step=1.0e-6_rk
        real(rk), parameter :: matrix(3,3)=reshape([&
            1.2_rk,0.2_rk,0.1_rk,0.1_rk,0.9_rk,0.15_rk,0.2_rk,0.1_rk,1.1_rk],[3,3])
        real(rk), parameter :: shift(3)=[-0.2_rk,0.3_rk,0.1_rk]
        real(rk) :: controls(20,3), weights(20), xi(3), left(3), right(3), fd(3), point_measure, identity(3,3)
        real(rk), allocatable :: basis(:,:),gradient(:,:,:),measure(:),points(:,:),jacobians(:,:,:),hessian(:,:,:,:)
        real(rk), allocatable :: values(:),grad(:,:),hess(:,:,:),point(:),jacobian(:,:),q(:,:),qw(:),cache(:,:),axis(:)
        integer, allocatable :: connectivity(:,:)
        integer :: i,j,k,node,model,ie,ig,d,c
        logical :: correct

        identity=0.0_rk
        do d=1,3
            identity(d,d)=1.0_rk
        end do
        do k=0,1
            do j=0,1
                do i=1,5
                    node=i+5*(j+2*k)
                    controls(node,:)=shift+matmul(matrix,[greville(i),real(j,rk),real(k,rk)])
                    weights(node)=1.0_rk+0.03_rk*node+0.1_rk*sin(real(node,rk))
                end do
            end do
        end do
        call cad_integration%gauss_legendre([0.0_rk,1.0_rk],[0.0_rk,1.0_rk],[0.0_rk,1.0_rk],[1,1,1],q,qw)
        correct=.true.
        do model=1,2
            if(model==1) then
                call volume%define(knot1,knot,knot,controls,degree=[2,1,1])
            else
                call volume%define(knot1,knot,knot,controls,weights,degree=[2,1,1])
            end if
            call volume%sample(counts=[3, 2, 2])
            cache=volume%samples()
            axis=volume%parameters(1)
            connectivity=volume%elements()
            do ie=1,2
                call volume%ansatz_element(ie,basis,gradient,measure,quadrature_order=[2,2,2],Xg=points, &
                    d2Tgc_dXg2=hessian,diagnostic=err,dXg_dXt=jacobians)
                correct=correct .and. err%ok
                if(.not.err%ok) cycle
                do ig=1,8
                    xi=q(ig,:)
                    if(ie==1) xi(1)=0.4_rk*xi(1)
                    if(ie==2) xi(1)=0.4_rk+0.6_rk*xi(1)
                    call volume%ansatz(ie,ig,values,grad,point_measure,quadrature_order=[2,2,2], &
                        d2Tgc_dXg2=hess,diagnostic=err,Xg=point,dXg_dXt=jacobian)
                    correct=correct .and. err%ok
                    if(.not.err%ok) cycle
                    correct=correct .and. maxval(abs(point-points(:,ig)))<1.0e-13_rk .and. &
                        maxval(abs(jacobian-jacobians(:,:,ig)))<1.0e-12_rk .and. &
                        maxval(abs(point-volume%evaluate(xi)))<1.0e-12_rk .and. &
                        maxval(abs(hess-hessian(:,:,:,ig)))<1.0e-10_rk .and. &
                        maxval(abs(matmul(transpose(controls(connectivity(ie,:),:)),grad)-identity))<1.0e-11_rk
                    do d=1,3
                        left=xi
                        right=xi
                        left(d)=left(d)-step
                        right(d)=right(d)+step
                        fd=(volume%evaluate(right)-volume%evaluate(left))/(2.0_rk*step)
                        correct=correct .and. maxval(abs(fd-jacobian(:,d)))<2.0e-8_rk
                        do c=1,3
                            correct=correct .and. maxval(abs(matmul(controls(connectivity(ie,:),c),hess(:,:,d))))<1.0e-9_rk
                        end do
                    end do
                    if(model==1) correct=correct .and. maxval(abs(jacobian-matrix))<1.0e-12_rk .and. &
                        maxval(abs(point-shift-matmul(matrix,xi)))<1.0e-12_rk
                end do
            end do
            correct=correct .and. volume%err%ok .and. maxval(abs(volume%samples()-cache))<1.0e-14_rk .and. &
                all(volume%parameters(1)==axis)
        end do
        call ut%test(ti)%check(name="Analysis returns geometry and Jacobians at repeated spans", &
            res=correct,expected=.true.,msg="Raw geometry derivatives, physical curvature correction or caches changed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_repeated_spans

    subroutine check_hessian_validation(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(diagnostic) :: err
        real(rk) :: controls(12,3),point_measure
        real(rk), allocatable :: basis(:,:),gradient(:,:,:),measure(:),points(:,:),jacobians(:,:,:),hessian(:,:,:,:)
        real(rk), allocatable :: values(:),grad(:,:),hess(:,:,:),point(:),jacobian(:,:)
        integer :: i,j,k,node
        logical :: correct

        do k=0,1
            do j=0,1
                do i=0,2
                    node=1+i+3*(j+2*k)
                    controls(node,:)=[0.5e-200_rk*i,real(j,rk),1.0e200_rk*k]
                end do
            end do
        end do
        call volume%define(counts=[3,2,2],degree=[2,1,1],points=controls)
        call volume%ansatz_element(1,basis,gradient,measure,quadrature_order=[1,1,1],Xg=points,diagnostic=err,dXg_dXt=jacobians)
        correct=err%ok
        if(err%ok) correct=correct .and. all(ieee_is_finite(gradient)) .and. abs(measure(1)-1.0_rk)<1.0e-13_rk .and. &
            abs(jacobians(1,1,1)/1.0e-200_rk-1.0_rk)<1.0e-13_rk .and. &
            abs(jacobians(3,3,1)/1.0e200_rk-1.0_rk)<1.0e-13_rk
        call volume%ansatz(1,1,values,grad,point_measure,quadrature_order=[1,1,1],diagnostic=err,Xg=point,dXg_dXt=jacobian)
        correct=correct .and. err%ok
        if(err%ok) correct=correct .and. all(point==points(:,1)) .and. all(jacobian==jacobians(:,:,1))
        ! The map and first derivatives are representable; its quadratic basis Hessian is not.
        call volume%ansatz_element(1,basis,gradient,measure,quadrature_order=[1,1,1],Xg=points, &
            d2Tgc_dXg2=hessian,diagnostic=err,dXg_dXt=jacobians)
        correct=correct .and. .not.err%ok .and. volume%err%ok .and. size(basis)>0 .and. &
            all(basis==0.0_rk) .and. all(gradient==0.0_rk) .and. all(measure==0.0_rk) .and. &
            all(points==0.0_rk) .and. all(jacobians==0.0_rk) .and. all(hessian==0.0_rk)
        call volume%ansatz(1,1,values,grad,point_measure,quadrature_order=[1,1,1], &
            d2Tgc_dXg2=hess,diagnostic=err,Xg=point,dXg_dXt=jacobian)
        correct=correct .and. .not.err%ok .and. size(values)>0 .and. &
            all(values==0.0_rk) .and. all(grad==0.0_rk) .and. point_measure==0.0_rk .and. &
            all(point==0.0_rk) .and. all(jacobian==0.0_rk) .and. all(hess==0.0_rk)
        call volume%ansatz_element(0,basis,gradient,measure,Xg=points,d2Tgc_dXg2=hessian,diagnostic=err,dXg_dXt=jacobians)
        correct=correct .and. .not.err%ok .and. size(basis)==0 .and. size(gradient)==0 .and. size(measure)==0 .and. &
            size(points)==0 .and. size(jacobians)==0 .and. size(hessian)==0
        call volume%ansatz(1,0,values,grad,point_measure,d2Tgc_dXg2=hess,diagnostic=err,Xg=point,dXg_dXt=jacobian)
        correct=correct .and. .not.err%ok .and. volume%err%ok .and. size(values)==0 .and. size(grad)==0 .and. &
            point_measure==0.0_rk .and. size(point)==0 .and. size(jacobian)==0 .and. size(hess)==0
        call ut%test(ti)%check(name="Analysis validates outputs and rejects nonfinite Hessians", &
            res=correct,expected=.true.,msg="Optional outputs performed unnecessary Hessian work or retained failed values.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_hessian_validation

    subroutine check_periodic_volume_removes_knots(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: geometry, reference
        real(rk), parameter :: knots(9)=[-2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.8_rk]
        real(rk), parameter :: ring(6)=[1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk]
        real(rk), parameter :: line_weights(6)=[1.0_rk,2.0_rk,0.7_rk,1.3_rk,1.0_rk,2.0_rk]
        real(rk), parameter :: insertion(3)=[0.1_rk,1.1_rk,3.8_rk]
        real(rk) :: controls(216,3),weights(216),xi(3),expected(3)
        integer, allocatable :: removed(:)
        integer :: i,j,k,node,d,model
        logical :: correct

        do k=1,6
            do j=1,6
                do i=1,6
                    node=i+6*(j-1+6*(k-1))
                    controls(node,:)=[ring(i)+0.1_rk*ring(j),ring(j)+0.1_rk*ring(k),ring(k)+0.1_rk*ring(i)]
                    weights(node)=line_weights(i)*line_weights(j)*line_weights(k)
                end do
            end do
        end do
        correct=.true.
        xi=[0.31_rk,0.73_rk,0.47_rk]
        do model=1,2
            call reference%define(knots_u=knots,knots_v=knots,knots_w=knots,points=controls,weights=weights,degree=[2,2,2], &
                wrap_parameters=[.true.,.true.,.true.])
            if(model==2) call reference%set_weights(2.0_rk+0.0_rk*weights)
            expected=reference%evaluate(xi)
            do d=1,3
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
                    .and. maxval(abs(geometry%evaluate(xi+[4.0_rk,-4.0_rk,8.0_rk])-expected))<2.0e-12_rk
            end do
        end do
        call ut%test(ti)%check(name="Periodic knot removal handles every direction", &
            res=correct,expected=.true., &
            msg="Cyclic removal must restore controls, positive weights, active knots and wrapped geometry.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_periodic_volume_removes_knots

    subroutine check_knot_removal_reports_only(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: geometry, missing, space
        integer, allocatable :: removed(:)
        real(rk), allocatable :: controls(:,:),knots(:)
        logical :: correct

        call geometry%define(degree=[1,1,1],counts=[2,2,2], &
            points=reshape([1.0_rk,2.0_rk,1.0_rk,2.0_rk,1.0_rk,2.0_rk,1.0_rk,2.0_rk, &
                1.0_rk,1.0_rk,2.0_rk,2.0_rk,1.0_rk,1.0_rk,2.0_rk,2.0_rk, &
                1.0_rk,1.0_rk,1.0_rk,1.0_rk,2.0_rk,2.0_rk,2.0_rk,2.0_rk],[8,3]))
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
        call space%define(degree=[1,1,1], &
            breaks_u=[0.0_rk,1.0_rk],continuity_u=[-1,-1], &
            breaks_v=[0.0_rk,1.0_rk],continuity_v=[-1,-1], &
            breaks_w=[0.0_rk,1.0_rk],continuity_w=[-1,-1])
        call space%remove_knots(1,[0.5_rk],[1],removed)
        correct=correct .and. .not.space%err%ok .and. all(removed==0)
        call ut%test(ti)%check(name="Knot removal validates geometry and reports committed counts", &
            res=correct,expected=.true., &
            msg="A later invalid request must leave controls and counts unchanged; missing geometry is recoverable.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_knot_removal_reports_only

    subroutine check_spline_clears_derived_caches(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: geometry
        real(rk), parameter :: controls(8,1)=reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk],[8,1])
        real(rk), allocatable :: points(:,:), parameters(:), Bs(:,:), weights(:)
        logical :: correct
        integer :: i

        call geometry%define(counts=[2,2,2],points=controls)
        call geometry%sample(counts=[3, 2, 2])
        points=geometry%samples()
        parameters=geometry%parameters(1)
        call geometry%define(counts=[2,2,2],points=controls,weights=[-1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk])
        correct=.not.geometry%err%ok
        call geometry%err%reset()
        correct=correct .and. all(geometry%samples()==points) .and. size(geometry%elements())>0 .and. &
            size(geometry%control_cells())>0 .and. size(geometry%sample_cells())>0
        call geometry%define(counts=[2,2,2],points=controls+10.0_rk)
        correct=correct .and. all(geometry%sample_count()==0) .and. size(geometry%samples())==0 .and. &
            size(geometry%elements())==8 .and. size(geometry%control_cells())==8 .and. &
            size(geometry%sample_cells())==0 .and. all(geometry%parameters(1)==parameters)
        call geometry%sample()
        correct=correct .and. maxval(abs(geometry%samples()-points-10.0_rk))<1.0e-13_rk
        call geometry%elevate_degree(direction=1,degree_steps=1)
        correct=correct .and. all(geometry%degree()==[2,1,1]) .and. size(geometry%elements())==12 .and. &
            size(geometry%samples())==0
        call geometry%sample()
        call geometry%define(degree=[1,1,1],breaks_u=[0.0_rk,1.0_rk],continuity_u=[-1,-1], &
            breaks_v=[0.0_rk,1.0_rk],continuity_v=[-1,-1],breaks_w=[0.0_rk,1.0_rk],continuity_w=[-1,-1])
        correct=correct .and. geometry%err%ok .and. size(geometry%samples())==0 .and. &
            size(geometry%elements())==8 .and. size(geometry%control_cells())==0 .and. &
            size(geometry%sample_cells())==0 .and. all(geometry%parameters(1)==parameters)
        weights=[(0.1_rk*real(i,rk),i=1,8)]
        call geometry%define(counts=[2,2,2],points=controls+0.1_rk,weights=weights)
        call geometry%sample(counts=[3, 2, 2])
        points=geometry%samples()
        call geometry%insert_knots(1,[0.25_rk],[0],scalar_map=Bs)
        call geometry%elevate_degree(1,0)
        correct=correct .and. geometry%err%ok .and. all(geometry%control_points()==controls+0.1_rk) .and. &
            all(geometry%stored_weights()==weights) .and. all(geometry%samples()==points) .and. size(geometry%elements())>0 &
            .and. all(matmul(Bs,controls)==controls)
        call ut%test(ti)%check(name="Only valid spline replacements clear derived caches", &
            res=correct,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_spline_clears_derived_caches

    subroutine check_rational_slices(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(surface_t) :: surface
        real(rk), parameter :: knot1(8)=[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk]
        real(rk), parameter :: knot2(6)=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk]
        real(rk), parameter :: knot3(6)=[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk]
        real(rk), parameter :: upper(3)=[3.0_rk,3.0_rk,1.0_rk]
        integer, parameter :: degree(3)=[2,1,2], nc(3)=[5,4,3]
        integer, parameter :: orders(2,5)=reshape([1,0,0,1,1,1,2,0,0,2],[2,5])
        real(rk) :: controls(60,3),weights(60),param(3),uv(2),fixed,factor
        real(rk) :: jump_controls(16,3),step_controls(8,3)
        real(rk), allocatable :: basis(:),trace_basis(:),trace_controls(:,:),cached(:,:),axis(:)
        integer :: i,j,k,node,model,dir,where,d,retained(2),order(3)
        logical :: correct

        do k=1,3
            do j=1,4
                do i=1,5
                    node=i+5*((j-1)+4*(k-1))
                    param=[real(i,rk)-1.5_rk,real(j-1,rk),real(k,rk)-1.5_rk]
                    controls(node,:)=[param(1)+0.1_rk*param(2)*param(3), &
                        param(2)+0.03_rk*param(1)**2,param(3)+0.07_rk*param(1)*param(2)]
                    weights(node)=1.0_rk+0.12_rk*sin(real(node,rk))
                end do
            end do
        end do
        correct=.true.
        do model=1,3
            if(model==1) then
                call volume%define(knot1,knot2,knot3,controls,degree=degree)
            else
                factor=1.0_rk
                if(model==3) factor=1.0e200_rk
                call volume%define(knot1,knot2,knot3,controls,weights*factor,degree=degree)
            end if
            call volume%sample(counts=[3, 3, 3])
            cached=volume%samples()
            axis=volume%parameters(1)
            do dir=1,3
                retained=pack([1,2,3],[1,2,3]/=dir)
                do where=1,3
                    fixed=0.37_rk*upper(dir)
                    if(where==1) fixed=0.0_rk
                    if(where==3) fixed=upper(dir)
                    surface=volume%slice(dir,fixed)
                    correct=correct .and. surface%is_valid()
                    if(.not.surface%err%ok) cycle
                    correct=correct .and. all(surface%sample_count()==0) .and. &
                        all(surface%control_count()==nc(retained)) .and. all(surface%degree()==degree(retained)) .and. &
                        all(surface%knots(1)==volume%knots(retained(1))) .and. &
                        all(surface%knots(2)==volume%knots(retained(2))) .and. &
                        (surface%is_rational() .eqv. model/=1)
                    if(model==1) correct=correct .and. size(surface%stored_weights())==0
                    trace_controls=surface%control_points()
                    uv=[0.23_rk,0.71_rk]*upper(retained)
                    param(dir)=fixed
                    param(retained)=uv
                    correct=correct .and. maxval(abs(surface%evaluate(uv)-volume%evaluate(param)))<3.0e-12_rk
                    do d=1,5
                        order=0
                        order(retained)=orders(:,d)
                        call volume%derivative_order(param,order,basis)
                        call surface%derivative_order(uv,orders(:,d),trace_basis)
                        correct=correct .and. maxval(abs(matmul(basis,controls)- &
                            matmul(trace_basis,trace_controls)))<2.0e-10_rk
                    end do
                end do
            end do
            correct=correct .and. volume%err%ok .and. all(volume%samples()==cached) .and. &
                all(volume%parameters(1)==axis)
        end do
        ! A full-multiplicity internal knot selects its right trace, as source evaluation does.
        do k=0,1
            do j=0,1
                do i=1,4
                    node=i+4*(j+2*k)
                    jump_controls(node,:)=[real(i-1,rk),real(j,rk),real(k,rk)]
                end do
                do i=1,2
                    node=i+2*(j+2*k)
                    step_controls(node,:)=[2.0_rk*(i-1),real(j,rk),real(k,rk)]
                end do
            end do
        end do
        uv=[0.23_rk,0.71_rk]
        call volume%define(knots_u=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk], &
            knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],knots_w=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], &
            points=jump_controls,degree=[1,1,1])
        surface=volume%slice(1,0.5_rk)
        correct=correct .and. surface%is_valid()
        if(surface%err%ok) correct=correct .and. &
            maxval(abs(surface%evaluate(uv)-[2.0_rk,uv]))<1.0e-13_rk .and. &
            maxval(abs(surface%evaluate(uv)-volume%evaluate([0.5_rk,uv])))<1.0e-13_rk
        call volume%define(knots_u=[0.0_rk,0.4_rk,1.0_rk],knots_v=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], &
            knots_w=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],points=step_controls,degree=[0,1,1])
        surface=volume%slice(1,0.4_rk)
        correct=correct .and. surface%is_valid()
        if(surface%err%ok) correct=correct .and. &
            maxval(abs(surface%evaluate(uv)-[2.0_rk,uv]))<1.0e-13_rk .and. &
            maxval(abs(surface%evaluate(uv)-volume%evaluate([0.4_rk,uv])))<1.0e-13_rk
        call ut%test(ti)%check(name="Slices retain unclamped rational traces and derivatives", &
            res=correct,expected=.true.,msg="A slice changed retained directions, derivatives, weight gauge or source samples.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_rational_slices

    subroutine check_wrapped_slices(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(surface_t) :: surface,wrapped
        real(rk), parameter :: knot(9)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: ring_weights(6)=[1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]
        real(rk) :: ring(6,2),controls(24,3),weights(24),radius,uv(2),param(3)
        integer :: i,j,k,node,dir
        logical :: correct

        ring(1,:)=[1.0_rk,0.0_rk]
        ring(2,:)=[0.0_rk,1.0_rk]
        ring(3,:)=[-1.0_rk,0.0_rk]
        ring(4,:)=[0.0_rk,-1.0_rk]
        ring(5:6,:)=ring(1:2,:)
        do k=0,1
            do j=0,1
                radius=1.0_rk+real(j,rk)
                do i=1,6
                    node=i+6*(j+2*k)
                    controls(node,:)=[radius*ring(i,:),real(k,rk)]
                    weights(node)=ring_weights(i)*(1.0_rk+0.2_rk*j+0.1_rk*k)
                end do
            end do
        end do
        call volume%define(knot,linear,linear,controls,weights,degree=[2,1,1], &
            wrap_parameters=[.true.,.true.,.false.])
        correct=.true.
        do dir=2,3
            surface=volume%slice(dir,0.4_rk)
            correct=correct .and. surface%err%ok .and. surface%parameter_wrapping(1) .and. &
                surface%parameter_topology(1)=="periodic"
            uv=[10.3_rk,0.6_rk]
            param=[uv(1),uv(2),0.4_rk]
            if(dir==2) param=[uv(1),0.4_rk,uv(2)]
            correct=correct .and. maxval(abs(surface%evaluate(uv)-volume%evaluate(param)))<2.0e-12_rk .and. &
                (surface%parameter_wrapping(2) .eqv. dir==3)
        end do
        surface=volume%slice(1,2.0_rk)
        wrapped=volume%slice(1,10.0_rk)
        correct=correct .and. surface%err%ok .and. wrapped%err%ok .and. &
            maxval(abs(surface%control_points()-wrapped%control_points()))<1.0e-13_rk .and. &
            maxval(abs(surface%stored_weights()-wrapped%stored_weights()))<1.0e-13_rk .and. &
            maxval(abs(wrapped%evaluate([0.3_rk,0.7_rk])-volume%evaluate([10.0_rk,0.3_rk,0.7_rk])))<2.0e-12_rk
        call ut%test(ti)%check(name="Slices retain periodicity and fixed-direction wrapping", &
            res=correct,expected=.true.,msg="Extracted wrapping or repeated periodic layers changed exact evaluation.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_wrapped_slices

    subroutine check_rejected_slice(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,missing,space
        type(surface_t) :: surface
        real(rk), allocatable :: controls(:,:),cached(:,:),axis(:)
        integer, allocatable :: connectivity(:,:)
        real(rk) :: nan
        logical :: correct

        call volume%box([1.0_rk,2.0_rk,3.0_rk],[2,2,2])
        call volume%sample(counts=[3, 4, 2])
        controls=volume%control_points()
        cached=volume%samples()
        axis=volume%parameters(1)
        connectivity=volume%elements()
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        surface=volume%slice(0,0.5_rk)
        correct=.not.surface%err%ok
        surface=volume%slice(4,0.5_rk)
        correct=correct .and. .not.surface%err%ok
        surface=volume%slice(2,nan)
        correct=correct .and. .not.surface%err%ok
        surface=volume%slice(3,-0.2_rk)
        correct=correct .and. .not.surface%err%ok
        surface=missing%slice(1,0.5_rk)
        correct=correct .and. .not.surface%err%ok .and. missing%err%ok
        call space%define(degree=[1,1,1],breaks_u=[0.0_rk,1.0_rk],continuity_u=[-1,-1], &
            breaks_v=[0.0_rk,1.0_rk],continuity_v=[-1,-1],breaks_w=[0.0_rk,1.0_rk],continuity_w=[-1,-1])
        surface=space%slice(1,0.5_rk)
        correct=correct .and. .not.surface%err%ok .and. space%err%ok
        call volume%err%set(code=777,severity=1,category="test",message="earlier diagnostic", &
            location="slice test",suggestion="Reset after checking error inheritance.")
        surface=volume%slice(1,0.5_rk)
        correct=correct .and. .not.surface%err%ok .and. .not.volume%err%ok
        call volume%err%reset()
        correct=correct .and. all(volume%control_points()==controls) .and. all(volume%samples()==cached) .and. &
            all(volume%parameters(1)==axis) .and. all(volume%elements()==connectivity) .and. &
            all(volume%sample_count()==[3,4,2])
        call ut%test(ti)%check(name="Failed slices report diagnostics without changing the source", &
            res=correct,expected=.true.,msg="Invalid extraction mutated source geometry, caches or diagnostic state.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_rejected_slice

    subroutine check_rational_restriction(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,patch,left,right
        real(rk), parameter :: knots(7)=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk]
        integer, parameter :: orders(3,5)=reshape([0,0,0,1,0,0,0,1,1,2,0,0,1,1,1],[3,5])
        real(rk) :: controls(64,3),weights(64),param(3),a,b,factor,f
        real(rk), allocatable :: values(:),original(:),net(:,:),cached(:,:),axis(:),cut_knots(:)
        integer :: i,j,k,node,model,dir,d,q
        logical :: correct

        do k=0,3
            do j=0,3
                do i=0,3
                    node=1+i+4*(j+4*k)
                    param=real([i,j,k],rk)+0.5_rk
                    controls(node,:)=[param(1)+0.1_rk*param(2)*param(3), &
                        param(2)+0.03_rk*param(1)**2,param(3)+0.07_rk*param(1)*param(2)]
                    weights(node)=1.0_rk+0.12_rk*sin(real(node,rk))
                end do
            end do
        end do
        correct=.true.
        a=1.25_rk
        b=2.7_rk
        do model=1,3
            if(model==1) then
                call volume%define(knots,knots,knots,controls,degree=[2,2,2])
            else
                factor=1.0_rk
                if(model==3) factor=1.0e-200_rk
                call volume%define(knots,knots,knots,controls,weights*factor,degree=[2,2,2])
            end if
            call volume%sample(counts=[3, 3, 3])
            cached=volume%samples()
            axis=volume%parameters(1)
            do dir=1,3
                patch=volume%restrict(dir,a,b)
                correct=correct .and. patch%is_valid()
                if(.not.patch%err%ok) cycle
                net=patch%control_points()
                cut_knots=patch%knots(dir)
                correct=correct .and. all(patch%degree()==[2,2,2]) .and. all(patch%sample_count()==0) .and. &
                    all(cut_knots(1:3)==a) .and. all(cut_knots(size(cut_knots)-2:)==b) .and. &
                    (.not.patch%parameter_wrapping(dir)) .and. (patch%is_rational() .eqv. model/=1)
                do d=1,3
                    if(d==dir) cycle
                    correct=correct .and. all(patch%knots(d)==knots) .and. patch%control_count(d)==4
                end do
                do q=0,3
                    f=real(q,rk)/3.0_rk
                    param=[1.7_rk,2.3_rk,1.9_rk]
                    param(dir)=a+(b-a)*f
                    correct=correct .and. maxval(abs(patch%evaluate(param)-volume%evaluate(param)))<3.0e-12_rk
                    do d=1,5
                        call patch%derivative_order(param,orders(:,d),values)
                        call volume%derivative_order(param,orders(:,d),original)
                        correct=correct .and. maxval(abs(matmul(values,net)-matmul(original,controls)))<3.0e-10_rk
                    end do
                end do
                patch=volume%restrict(dir,1.0_rk,3.0_rk)
                correct=correct .and. patch%is_valid()
                param=[1.7_rk,2.3_rk,1.9_rk]
                if(patch%err%ok) correct=correct .and. &
                    maxval(abs(patch%evaluate(param)-volume%evaluate(param)))<3.0e-12_rk
                call volume%split(dir,2.1_rk,left,right)
                correct=correct .and. left%is_valid() .and. right%is_valid() .and. &
                    all(left%sample_count()==0) .and. all(right%sample_count()==0)
                param(dir)=2.1_rk
                if(left%err%ok .and. right%err%ok) correct=correct .and. &
                    maxval(abs(left%evaluate(param)-volume%evaluate(param)))<3.0e-12_rk .and. &
                    maxval(abs(right%evaluate(param)-volume%evaluate(param)))<3.0e-12_rk
            end do
            correct=correct .and. volume%err%ok .and. all(volume%control_points()==controls) .and. &
                all(volume%samples()==cached) .and. all(volume%parameters(1)==axis)
        end do
        call ut%test(ti)%check(name="Restriction preserves rational geometry and mixed derivatives", &
            res=correct,expected=.true.,msg="Restriction changed original parameters, derivative scaling or source caches.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_rational_restriction

    subroutine check_one_sided_split(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,patch,left,right
        real(rk), parameter :: periodic(9)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: controls(:,:),weights(:),knots(:)
        real(rk) :: periodic_controls(216,3),periodic_weights(216),param(3),expected_left
        integer :: i,j,k,node,dir,d,model,nc(3),degree(3),layer(3)
        logical :: correct

        do k=0,5
            do j=0,5
                do i=0,5
                    node=1+i+6*(j+6*k)
                    param=real(modulo([i,j,k],4),rk)
                    periodic_controls(node,:)=[sin(param(1))+cos(param(2)),sin(param(2))+cos(param(3)), &
                        sin(param(3))+cos(param(1))]
                    periodic_weights(node)=1.0_rk+0.03_rk*sum(param)
                end do
            end do
        end do
        call volume%define(periodic,periodic,periodic,periodic_controls,periodic_weights,degree=[2,2,2], &
            wrap_parameters=[.true.,.true.,.true.])
        correct=.true.
        do dir=1,3
            patch=volume%restrict(dir,2.3_rk,5.7_rk)
            correct=correct .and. patch%is_valid()
            if(.not.patch%err%ok) cycle
            do d=1,3
                correct=correct .and. (patch%parameter_wrapping(d) .eqv. d/=dir)
                if(d==dir) cycle
                correct=correct .and. patch%parameter_topology(d)=="periodic"
            end do
            param=[2.73_rk,3.45_rk,5.31_rk]
            correct=correct .and. maxval(abs(patch%evaluate(param)-volume%evaluate(param)))<3.0e-12_rk
            call volume%split(dir,4.2_rk,left,right)
            correct=correct .and. left%is_valid() .and. right%is_valid()
            if(left%err%ok .and. right%err%ok) then
                param(dir)=4.2_rk
                correct=correct .and. maxval(abs(left%evaluate(param)-right%evaluate(param)))<3.0e-12_rk
            end if
        end do
        ! Full-multiplicity and degree-zero cuts keep distinct interior one-sided traces.
        do model=1,2
            do dir=1,3
                degree=1
                nc=2
                if(model==1) then
                    nc(dir)=4
                    knots=[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk]
                    expected_left=1.0_rk
                else
                    degree(dir)=0
                    knots=[0.0_rk,0.5_rk,1.0_rk]
                    expected_left=0.0_rk
                end if
                if(allocated(controls)) deallocate(controls)
                allocate(controls(product(nc),3))
                do node=0,product(nc)-1
                    layer=[mod(node,nc(1)),mod(node/nc(1),nc(2)),node/(nc(1)*nc(2))]
                    controls(node+1,:)=real(layer,rk)
                    if(model==1) then
                        controls(node+1,dir)=real(layer(dir)+2*(layer(dir)/2),rk)
                    else
                        controls(node+1,dir)=4.0_rk*layer(dir)
                    end if
                end do
                select case(dir)
                case(1)
                    call volume%define(knots,linear,linear,controls,degree=degree)
                case(2)
                    call volume%define(linear,knots,linear,controls,degree=degree)
                case default
                    call volume%define(linear,linear,knots,controls,degree=degree)
                end select
                call volume%split(dir,0.5_rk,left,right)
                correct=correct .and. left%is_valid() .and. right%is_valid()
                if(.not.left%err%ok .or. .not.right%err%ok) cycle
                param=[0.31_rk,0.37_rk,0.63_rk]
                param(dir)=0.5_rk
                weights=left%evaluate(param)
                correct=correct .and. abs(weights(dir)-expected_left)<1.0e-13_rk
                weights=right%evaluate(param)
                correct=correct .and. abs(weights(dir)-4.0_rk)<1.0e-13_rk
                patch=volume%restrict(dir,0.17_rk,0.83_rk)
                correct=correct .and. patch%is_valid()
                param(dir)=0.73_rk
                if(patch%err%ok) correct=correct .and. &
                    maxval(abs(patch%evaluate(param)-volume%evaluate(param)))<1.0e-13_rk
            end do
        end do
        call ut%test(ti)%check(name="Splitting preserves periodic policies and one-sided traces", &
            res=correct,expected=.true.,msg="Periodic bounds, degree-zero intervals or distinct cut traces were lost.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_one_sided_split

    subroutine check_atomic_restriction(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,missing,patch,left,right
        real(rk), allocatable :: controls(:,:),cached(:,:),axis(:),right_controls(:,:)
        integer, allocatable :: connectivity(:,:)
        real(rk) :: nan
        logical :: correct

        call volume%box([1.0_rk,2.0_rk,3.0_rk],[2,2,2])
        call volume%sample(counts=[3, 4, 2])
        controls=volume%control_points()
        cached=volume%samples()
        axis=volume%parameters(1)
        connectivity=volume%elements()
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        patch=volume%restrict(0,0.2_rk,0.8_rk)
        correct=.not.patch%err%ok
        patch=volume%restrict(4,0.2_rk,0.8_rk)
        correct=correct .and. .not.patch%err%ok
        patch=volume%restrict(1,0.4_rk,0.4_rk)
        correct=correct .and. .not.patch%err%ok
        patch=volume%restrict(1,0.8_rk,0.2_rk)
        correct=correct .and. .not.patch%err%ok
        patch=volume%restrict(1,-0.1_rk,0.8_rk)
        correct=correct .and. .not.patch%err%ok
        patch=volume%restrict(1,0.2_rk,nan)
        correct=correct .and. .not.patch%err%ok
        patch=missing%restrict(1,0.2_rk,0.8_rk)
        correct=correct .and. .not.patch%err%ok .and. missing%err%ok
        call volume%split(1,0.4_rk,left,right)
        correct=correct .and. left%is_valid() .and. right%is_valid()
        right_controls=right%control_points()
        call left%set_control_points(value=10.0_rk,index=1,coordinate=1)
        correct=correct .and. all(volume%control_points()==controls) .and. all(right%control_points()==right_controls)
        call volume%split(1,0.0_rk,left,right)
        correct=correct .and. .not.left%err%ok .and. .not.right%err%ok
        call left%err%reset()
        call right%err%reset()
        correct=correct .and. .not.left%is_valid() .and. .not.right%is_valid()
        call volume%split(3,nan,left,right)
        correct=correct .and. .not.left%err%ok .and. .not.right%err%ok
        call volume%split(4,0.4_rk,left,right)
        correct=correct .and. .not.left%err%ok .and. .not.right%err%ok
        call missing%split(1,0.4_rk,left,right)
        correct=correct .and. .not.left%err%ok .and. .not.right%err%ok .and. missing%err%ok
        call volume%err%set(code=777,severity=1,category="test",message="earlier diagnostic", &
            location="restriction test",suggestion="Reset after checking error inheritance.")
        patch=volume%restrict(1,0.2_rk,0.8_rk)
        call volume%split(1,0.4_rk,left,right)
        correct=correct .and. .not.patch%err%ok .and. .not.left%err%ok .and. .not.right%err%ok .and. &
            .not.volume%err%ok
        call volume%err%reset()
        correct=correct .and. all(volume%control_points()==controls) .and. all(volume%samples()==cached) .and. &
            all(volume%parameters(1)==axis) .and. all(volume%elements()==connectivity) .and. &
            all(volume%sample_count()==[3,4,2])
        call ut%test(ti)%check(name="Failed restriction and split leave the source unchanged", &
            res=correct,expected=.true.,msg="Invalid bounds, output aliases or diagnostics changed the source volume.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_atomic_restriction

    subroutine check_mapped_derivatives(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,reversed,rescaled,roundtrip
        real(rk), parameter :: knots(8)=[-3.0_rk,0.0_rk,1.0_rk,1.6_rk,1.6_rk,3.0_rk,4.0_rk,7.0_rk]
        real(rk) :: controls(125,3),weights(125),u(3),v(3),expected(3),factor
        real(rk), allocatable :: net(:,:),values(:),original(:),cached(:,:),axis(:)
        integer :: i,j,k,node,model,dir,n,order(3)
        logical :: correct

        do k=1,5
            do j=1,5
                do i=1,5
                    node=i+5*((j-1)+5*(k-1))
                    u=[sum(knots(i+1:i+2)),sum(knots(j+1:j+2)),sum(knots(k+1:k+2))]/2.0_rk
                    controls(node,:)=[u(1)+0.1_rk*u(2)*u(3),u(2)+0.03_rk*u(1)**2,u(3)+0.07_rk*u(1)*u(2)]
                    weights(node)=1.0_rk+0.12_rk*sin(real(node,rk))
                end do
            end do
        end do
        correct=.true.
        do model=1,3
            select case(model)
            case(1)
                call volume%define(knots,knots,knots,controls,degree=[2,2,2])
            case(2)
                call volume%define(knots,knots,knots,controls,weights,degree=[2,2,2])
            case default
                call volume%define(knots,knots,knots,controls,2.0_rk+0.0_rk*weights,degree=[2,2,2])
            end select
            call volume%sample(counts=[3, 3, 3])
            cached=volume%samples()
            axis=volume%parameters(1)
            do dir=1,3
                reversed=volume%reverse(dir)
                rescaled=volume%reparameterize(dir,-2.0_rk,7.0_rk)
                correct=correct .and. reversed%is_valid() .and. rescaled%is_valid()
                if(.not.reversed%err%ok .or. .not.rescaled%err%ok) cycle
                correct=correct .and. all(reversed%sample_count()==0) .and. all(rescaled%sample_count()==0) .and. &
                    all(reversed%control_count()==[5,5,5]) .and. all(rescaled%degree()==[2,2,2]) .and. &
                    maxval(abs(reversed%knots(dir)-(4.0_rk-knots(8:1:-1))))<2.0e-14_rk .and. &
                    maxval(abs(rescaled%knots(dir)-(-2.0_rk+(knots-1.0_rk)*4.5_rk)))<2.0e-14_rk .and. &
                    all(rescaled%control_points()==controls) .and. all(rescaled%stored_weights()==volume%stored_weights())
                if(model==3) correct=correct .and. .not.reversed%is_rational() .and. &
                    size(reversed%stored_weights())==125 .and. all(reversed%stored_weights()==2.0_rk)
                u=[1.35_rk,2.23_rk,2.66_rk]
                do n=0,4
                    order=0
                    if(n<=3) order(dir)=n
                    if(n==4) order=1
                    call volume%derivative_order(u,order,original)
                    expected=matmul(original,controls)
                    v=u
                    v(dir)=4.0_rk-u(dir)
                    call reversed%derivative_order(v,order,values)
                    net=reversed%control_points()
                    factor=real((-1)**order(dir),rk)
                    correct=correct .and. maxval(abs(matmul(values,net)-factor*expected))<3.0e-9_rk
                    v(dir)=-2.0_rk+(u(dir)-1.0_rk)*4.5_rk
                    call rescaled%derivative_order(v,order,values)
                    factor=(2.0_rk/9.0_rk)**order(dir)
                    correct=correct .and. maxval(abs(matmul(values,controls)-factor*expected))<3.0e-10_rk
                end do
                roundtrip=reversed%reverse(dir)
                correct=correct .and. roundtrip%err%ok
                if(roundtrip%err%ok) correct=correct .and. all(roundtrip%control_points()==controls) .and. &
                    all(roundtrip%stored_weights()==volume%stored_weights()) .and. &
                    maxval(abs(roundtrip%knots(dir)-knots))<2.0e-14_rk
            end do
            correct=correct .and. volume%err%ok .and. all(volume%samples()==cached) .and. &
                all(volume%parameters(1)==axis)
        end do
        call ut%test(ti)%check(name="Reversal and scaling preserve rational derivatives and knots", &
            res=correct,expected=.true.,msg="Parameter signs, scales, exterior knots or explicit uniform weights changed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_mapped_derivatives

    subroutine check_signed_volume_axes(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: perms(3,6)=reshape([1,2,3, 2,3,1, 3,1,2, 2,1,3, 1,3,2, 3,2,1],[3,6])
        integer, parameter :: nc(3)=[2,3,4], degree(3)=nc-1, deriv(3)=[2,1,0]
        real(rk), parameter :: low(3)=[-2,1,-3], high(3)=[6,4,-1], u(3)=[0.25_rk,2.125_rk,-1.5_rk]
        type(volume_t) :: source,patch
        type(diagnostic) :: err
        real(rk) :: xc(24,3),wc(24),v(3),expected(3),dV,m
        real(rk), allocatable :: jac(:,:),original(:,:),r(:),g(:,:),value(:)
        real(rk), allocatable :: dc(:,:),dw(:,:,:),dc0(:,:),dw0(:,:,:)
        integer :: i,j,k,n,mask,p,d,axes(3),perm(3),s(3),node(3),indices(24)
        logical :: ok,positive

        do n=1,24
            xc(n,:)=[mod(n-1,2),mod((n-1)/2,3),(n-1)/6]
            wc(n)=1.0_rk+mod(3*n,7)/16.0_rk
        end do
        call source%define(knots_u=[low(1),low(1),high(1),high(1)],knots_v=[spread(low(2),1,3),spread(high(2),1,3)], &
            knots_w=[spread(low(3),1,4),spread(high(3),1,4)],degree=degree,points=xc,weights=wc)
        call source%ansatz(1,1,r,g,m,quadrature_order=[1,1,1],strict=.true.,dXg_dXt=original,djacobian_dXc=dc0,djacobian_dlogWc=dw0)
        expected=source%evaluate(u,order=deriv)
        ok=source%is_valid()
        do p=1,6
            perm=perms(:,p)
            do mask=0,7
                s=merge(-1,1,btest(mask,[0,1,2]))
                axes=s*perm
                patch=source%reparameterize(axes=axes)
                ok=ok .and. patch%is_valid()
                if (.not.patch%err%ok) cycle
                ok=ok .and. all(patch%degree()==degree(perm)) .and. all(patch%control_count()==nc(perm))
                n=0
                do k=1,nc(perm(3))
                    do j=1,nc(perm(2))
                        do i=1,nc(perm(1))
                            node(perm)=merge([i,j,k],nc(perm)+1-[i,j,k],s>0)
                            n=n+1
                            indices(n)=node(1)+2*(node(2)-1)+6*(node(3)-1)
                        end do
                    end do
                end do
                ok=ok .and. all(patch%control_points()==xc(indices,:)) .and. all(patch%stored_weights()==wc(indices))
                v=merge(u(perm),low(perm)+high(perm)-u(perm),s>0)
                value=patch%evaluate(v,order=deriv(perm))
                ok=ok .and. size(value)==3
                if (size(value)==3) ok=ok .and. all(abs(value-product(s**deriv(perm))*expected)<2.0e-12_rk)
                call patch%ansatz(1,1,r,g,dV,quadrature_order=[1,1,1],dXg_dXt=jac,djacobian_dXc=dc,djacobian_dlogWc=dw, &
                    diagnostic=err)
                ok=ok .and. err%ok .and. abs(dV-m)<2.0e-12_rk
                if (err%ok) then
                    do d=1,3
                        ok=ok .and. all(abs(jac(:,d)-s(d)*original(:,perm(d)))<2.0e-12_rk)
                        ok=ok .and. all(abs(dc(:,d)-s(d)*dc0(indices,perm(d)))<2.0e-12_rk) .and. &
                            all(abs(dw(:,d,:)-s(d)*dw0(:,perm(d),indices))<2.0e-12_rk)
                    end do
                end if
                positive=(p<=3) .eqv. (product(s)>0)
                call patch%volume(dV,quadrature_order=[1,1,1],strict=.true.,diagnostic=err)
                ok=ok .and. (err%ok .eqv. positive) .and. abs(dV-merge(m,0.0_rk,positive))<2.0e-12_rk
            end do
        end do
        patch=source%reparameterize(axes=[1,2,0])
        ok=ok .and. .not.patch%err%ok
        patch=source%reparameterize(axes=[1,2,4])
        ok=ok .and. .not.patch%err%ok .and. source%is_valid()
        call ut%test(ti)%check(name="All 48 axis orders preserve derivatives and IGA orientation", &
            res=ok,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_signed_volume_axes

    subroutine check_periodic_maps(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,reversed,rescaled
        real(rk), parameter :: knots(9)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls(216,3),weights(216),step(8,3),jump(16,3),u(3),v(3),expected(3)
        integer :: i,j,k,node,dir,d
        logical :: correct

        do k=0,5
            do j=0,5
                do i=0,5
                    node=1+i+6*(j+6*k)
                    u=real(modulo([i,j,k],4),rk)
                    controls(node,:)=[sin(u(1))+cos(u(2)),sin(u(2))+cos(u(3)),sin(u(3))+cos(u(1))]
                    weights(node)=1.0_rk+0.03_rk*sum(u)
                end do
            end do
        end do
        call volume%define(knots,knots,knots,controls,weights,degree=[2,2,2],wrap_parameters=[.true.,.true.,.true.])
        correct=.true.
        u=[2.73_rk,3.45_rk,5.31_rk]
        expected=volume%evaluate(u)
        do dir=1,3
            reversed=volume%reverse(dir)
            rescaled=volume%reparameterize(dir,-2.0_rk,7.0_rk)
            correct=correct .and. reversed%is_valid() .and. rescaled%is_valid()
            if(.not.reversed%err%ok .or. .not.rescaled%err%ok) cycle
            do d=1,3
                correct=correct .and. reversed%parameter_wrapping(d) .and. &
                    rescaled%parameter_wrapping(d) .and. reversed%parameter_topology(d)=="periodic" .and. &
                    rescaled%parameter_topology(d)=="periodic"
            end do
            correct=correct .and. all(reversed%dof_map()==volume%dof_map()) .and. &
                all(rescaled%dof_map()==volume%dof_map())
            v=u
            v(dir)=8.0_rk-u(dir)+4.0_rk
            correct=correct .and. maxval(abs(reversed%evaluate(v)-expected))<3.0e-12_rk
            v(dir)=-2.0_rk+(u(dir)-2.0_rk)*2.25_rk+9.0_rk
            correct=correct .and. maxval(abs(rescaled%evaluate(v)-expected))<3.0e-12_rk
        end do
        do k=0,1
            do j=0,1
                do i=0,1
                    node=1+i+2*(j+2*k)
                    step(node,:)=[4.0_rk*i,real(j,rk),real(k,rk)]
                end do
                do i=0,3
                    node=1+i+4*(j+2*k)
                    jump(node,:)=[real(i+2*(i/2),rk),real(j,rk),real(k,rk)]
                end do
            end do
        end do
        call volume%define([0.0_rk,0.5_rk,1.0_rk],linear,linear,step,degree=[0,1,1])
        reversed=volume%reverse(1)
        v=reversed%evaluate([0.5_rk,0.3_rk,0.7_rk])
        correct=correct .and. reversed%err%ok .and. abs(v(1))<1.0e-13_rk
        call volume%define([0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk],linear,linear,jump,degree=[1,1,1])
        reversed=volume%reverse(1)
        v=reversed%evaluate([0.5_rk,0.3_rk,0.7_rk])
        correct=correct .and. reversed%err%ok .and. abs(v(1)-1.0_rk)<1.0e-13_rk
        call ut%test(ti)%check(name="Parameter transforms retain periodic DOFs and reverse traces", &
            res=correct,expected=.true.,msg="Periodic closure, repeated control layers or discontinuous traces changed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_periodic_maps

    subroutine check_rejected_maps(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,missing,patch,roundtrip
        real(rk), allocatable :: controls(:,:),cached(:,:),axis(:),mapped(:,:)
        real(rk) :: data(3,3),nan,a
        logical :: correct

        call volume%box([1.0_rk,2.0_rk,3.0_rk],[2,2,2])
        call volume%sample(counts=[3, 4, 2])
        controls=volume%control_points()
        cached=volume%samples()
        axis=volume%parameters(1)
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        patch=volume%reverse(0)
        correct=.not.patch%err%ok
        patch=missing%reverse(1)
        correct=correct .and. .not.patch%err%ok .and. missing%err%ok
        patch=volume%reparameterize(4,0.0_rk,1.0_rk)
        correct=correct .and. .not.patch%err%ok
        patch=volume%reparameterize(1,1.0_rk,0.0_rk)
        correct=correct .and. .not.patch%err%ok
        patch=volume%reparameterize(1,0.0_rk,nan)
        correct=correct .and. .not.patch%err%ok
        call volume%err%set(code=777,severity=1,category="test",message="earlier diagnostic", &
            location="parameter transform test",suggestion="Reset after checking error inheritance.")
        patch=volume%reverse(1)
        correct=correct .and. .not.patch%err%ok .and. .not.volume%err%ok
        call volume%err%reset()
        correct=correct .and. all(volume%control_points()==controls) .and. all(volume%samples()==cached) .and. &
            all(volume%parameters(1)==axis)
        patch=volume%reverse(1)
        call patch%set_control_points(value=10.0_rk,index=1,coordinate=1)
        correct=correct .and. all(volume%control_points()==controls)
        patch=volume%reparameterize(1,-1.0e308_rk,1.0e308_rk)
        correct=correct .and. patch%is_valid()
        if(patch%err%ok) then
            roundtrip=patch%reparameterize(1,0.0_rk,1.0_rk)
            correct=correct .and. roundtrip%is_valid()
            if(roundtrip%err%ok) correct=correct .and. all(roundtrip%control_points()==controls) .and. &
                maxval(abs(roundtrip%evaluate([0.3_rk,0.4_rk,0.7_rk])-volume%evaluate([0.3_rk,0.4_rk,0.7_rk])))<1.0e-13_rk
        end if
        call volume%box([1.0_rk,2.0_rk,3.0_rk],[3,2,2])
        call volume%insert_knots(1,[0.5_rk],[1])
        a=1.0e16_rk
        patch=volume%reparameterize(1,a,a+spacing(a))
        correct=correct .and. .not.patch%err%ok
        call volume%box([1.0_rk,2.0_rk,3.0_rk],[2,2,2])
        data(1,:)=-1.0e308_rk
        data(2,:)=1.0e308_rk
        data(3,:)=0.0_rk
        call volume%to_nurbs(data)
        mapped=volume%samples()
        correct=correct .and. volume%err%ok .and. all(volume%sample_count()==[3,1,1])
        if(volume%err%ok) correct=correct .and. maxval(abs(mapped(1,:)))<1.0e-13_rk .and. &
            maxval(abs(mapped(2,:)-[1.0_rk,2.0_rk,3.0_rk]))<1.0e-13_rk .and. &
            maxval(abs(mapped(3,:)-[0.5_rk,1.0_rk,1.5_rk]))<1.0e-13_rk
        data(2,3)=nan
        call volume%to_nurbs(data)
        correct=correct .and. .not.volume%err%ok
        call volume%err%reset()
        correct=correct .and. all(volume%samples()==mapped)
        call missing%infer_degree()
        correct=correct .and. .not.missing%err%ok
        call missing%err%reset()
        call missing%infer_control_count(4)
        correct=correct .and. .not.missing%err%ok
        call volume%infer_degree()
        call volume%infer_control_count()
        correct=correct .and. volume%err%ok .and. all(volume%degree()==[1,1,1]) .and. &
            all(volume%control_count()==[2,2,2])
        call ut%test(ti)%check(name="Invalid parameter transforms leave caches unchanged", &
            res=correct,expected=.true.,msg="Unrepresentable affine maps, source state or mapping caches changed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_rejected_maps

    subroutine check_narrow_cells(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(diagnostic) :: err
        real(rk), parameter :: cut(4)=[0.0_rk,0.5_rk,0.5_rk+1.0e-12_rk,1.0_rk]
        real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: controls(:,:)
        real(rk) :: query(3),parameter(3),point(3)
        integer :: dir,nc(3),degree(3),node,layer(3)
        logical :: correct

        correct=.true.
        do dir=1,3
            nc=2
            nc(dir)=3
            degree=1
            degree(dir)=0
            if(allocated(controls)) deallocate(controls)
            allocate(controls(product(nc),3))
            do node=0,product(nc)-1
                layer=[mod(node,nc(1)),mod(node/nc(1),nc(2)),node/(nc(1)*nc(2))]
                controls(node+1,:)=real(layer,rk)
                controls(node+1,dir)=10.0_rk*layer(dir)
            end do
            select case(dir)
            case(1)
                call volume%define(cut,linear,linear,controls,degree=degree)
            case(2)
                call volume%define(linear,cut,linear,controls,degree=degree)
            case default
                call volume%define(linear,linear,cut,controls,degree=degree)
            end select
            query=[0.31_rk,0.47_rk,0.63_rk]
            query(dir)=10.0_rk
            call volume%closest_point(query,1.0e-12_rk,100,parameter,point,diagnostic=err)
            correct=correct .and. err%ok .and. volume%err%ok
            if(err%ok) correct=correct .and. parameter(dir)>=cut(2) .and. parameter(dir)<cut(3) .and. &
                maxval(abs(point-query))<1.0e-10_rk .and. &
                maxval(abs(point-volume%evaluate(parameter)))<1.0e-13_rk
        end do
        call ut%test(ti)%check(name="volume nearest search finds narrow degree-zero tensor cells", &
            res=correct,expected=.true.,msg="Span-aware seeds missed a narrow mixed-degree cell or returned the wrong trace.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_narrow_cells

    subroutine check_warm_inversion(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(diagnostic) :: err
        real(rk), parameter :: weights(8)=[1.0_rk,0.8_rk,1.2_rk,0.9_rk,1.1_rk,0.7_rk,1.3_rk,1.0_rk]
        real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: factors(3)=[1.0_rk,1.0e-200_rk,1.0e200_rk]
        real(rk), parameter :: domains(3)=[1.0_rk,1.0e-100_rk,1.0e100_rk]
        real(rk), allocatable :: controls(:,:),cached(:,:),axis(:)
        real(rk) :: parameter(3),point(3),query(3),target(3),initial(3),boundary(3),knots(4)
        integer :: physical,domain
        logical :: correct

        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2],weights=weights)
        controls=volume%control_points()
        call volume%sample(counts=[3, 3, 3])
        cached=volume%samples()
        axis=volume%parameters(1)
        target=[0.37_rk,0.41_rk,0.63_rk]
        query=volume%evaluate(target)
        call volume%closest_point(query,1.0e-12_rk,50,parameter,point,diagnostic=err)
        correct=err%ok
        if(err%ok) correct=correct .and. maxval(abs(parameter-target))<1.0e-9_rk .and. &
            maxval(abs(point-query))<1.0e-11_rk
        target=[0.0_rk,0.37_rk,0.63_rk]
        boundary=volume%evaluate(target)
        query=boundary
        query(1)=-0.2_rk
        call volume%closest_point(query,1.0e-12_rk,50,parameter,point,initial_parameters=[0.2_rk,0.4_rk,0.6_rk],diagnostic=err)
        correct=correct .and. err%ok
        if(err%ok) correct=correct .and. maxval(abs(point-boundary))<1.0e-9_rk .and. &
            maxval(abs(parameter-target))<1.0e-8_rk
        correct=correct .and. all(volume%samples()==cached) .and. all(volume%parameters(1)==axis)
        do physical=1,3
            do domain=1,3
                knots=linear*domains(domain)
                call volume%define(knots,knots,knots,controls*factors(physical),weights,degree=[1,1,1])
                target=[0.37_rk,0.41_rk,0.63_rk]*domains(domain)
                initial=[0.4_rk,0.4_rk,0.6_rk]*domains(domain)
                query=volume%evaluate(target)
                call volume%closest_point(query,1.0e-12_rk*domains(domain),50,parameter,point, &
                    initial_parameters=initial,diagnostic=err)
                correct=correct .and. err%ok .and. volume%err%ok
                if(err%ok) correct=correct .and. &
                    maxval(abs(parameter/domains(domain)-[0.37_rk,0.41_rk,0.63_rk]))<1.0e-8_rk .and. &
                    maxval(abs(point/factors(physical)-query/factors(physical)))<1.0e-9_rk .and. &
                    maxval(abs(point/factors(physical)-volume%evaluate(parameter)/factors(physical)))<1.0e-12_rk
            end do
        end do
        call ut%test(ti)%check(name="Warm inversion and boundary projection work across scales", &
            res=correct,expected=.true.,msg="Rational inversion, boundary descent or extreme physical/domain scaling failed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_warm_inversion

    subroutine check_projection_extremes(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,missing
        type(diagnostic) :: err
        real(rk) :: parameter(3),point(3),wrong_point(2),query(3),nan,controls(8,3),nearest(4),unit
        real(rk), parameter :: periodic_knots(9)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear_knots(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: ring_weights(6)=[1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]
        real(rk) :: ring(6,2),periodic_controls(24,3),periodic_weights(24),target(3),initial(3),radius
        real(rk), allocatable :: cached(:,:),axis(:)
        integer :: i,j,k,node,model,id
        logical :: correct,passed(4)

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call missing%closest_point([0.2_rk,0.3_rk,0.4_rk],1.0e-12_rk,10,parameter,point,diagnostic=err)
        correct=.not.err%ok .and. missing%err%ok .and. all(parameter==0.0_rk) .and. all(point==0.0_rk)
        call volume%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call volume%sample(counts=[3, 4, 2])
        cached=volume%samples()
        axis=volume%parameters(1)
        query=[0.2_rk,0.3_rk,0.4_rk]
        call volume%closest_point(query,1.0e-12_rk,10,parameter,wrong_point,diagnostic=err)
        correct=correct .and. .not.err%ok .and. all(wrong_point==0.0_rk)
        call volume%closest_point(query(:2),1.0e-12_rk,10,parameter,point,diagnostic=err)
        correct=correct .and. .not.err%ok
        call volume%closest_point(query,-1.0_rk,10,parameter,point,diagnostic=err)
        correct=correct .and. .not.err%ok
        call volume%closest_point(query,1.0e-12_rk,-1,parameter,point,diagnostic=err)
        correct=correct .and. .not.err%ok
        call volume%closest_point(query,1.0e-12_rk,10,parameter,point,initial_parameters=query(:2),diagnostic=err)
        correct=correct .and. .not.err%ok
        call volume%closest_point(query,1.0e-12_rk,10,parameter,point,initial_parameters=[0.2_rk,nan,0.4_rk],diagnostic=err)
        correct=correct .and. .not.err%ok
        call volume%closest_point(query,1.0e-12_rk,10,parameter,point,initial_parameters=[-0.1_rk,0.3_rk,0.4_rk],diagnostic=err)
        correct=correct .and. .not.err%ok
        call volume%closest_point(query,1.0e-12_rk,0,parameter,point,diagnostic=err)
        correct=correct .and. .not.err%ok .and. all(parameter>=0.0_rk) .and. all(parameter<=1.0_rk) .and. &
            maxval(abs(point-volume%evaluate(parameter)))<1.0e-13_rk
        call volume%err%set(code=777,severity=1,category="test",message="earlier diagnostic", &
            location="nearest point test",suggestion="Reset after checking caller diagnostics.")
        call volume%closest_point(query,1.0e-12_rk,20,parameter,point)
        correct=correct .and. all(parameter==0.0_rk) .and. all(point==0.0_rk) .and. .not.volume%err%ok
        !$omp parallel do private(parameter,point,err) shared(volume,passed,query)
        do i=1,4
            call volume%closest_point(query,1.0e-12_rk,20,parameter,point,initial_parameters=query,diagnostic=err)
            passed(i)=err%ok .and. maxval(abs(parameter-query))<1.0e-12_rk .and. &
                maxval(abs(point-query))<1.0e-12_rk
        end do
        !$omp end parallel do
        correct=correct .and. all(passed) .and. .not.volume%err%ok
        call volume%err%reset()
        correct=correct .and. all(volume%samples()==cached) .and. all(volume%parameters(1)==axis)
        do model=1,2
            unit=scale(1.0_rk,merge(700,-700,model==1))
            controls=0.0_rk
            controls(:,1)=3.0_rk*unit
            controls(5:8,1)=unit
            call volume%define(counts=[2,2,2],points=controls)
            call volume%sample(parameters=reshape([0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk],[2,3]))
            call volume%nearest_sample([0.0_rk,0.0_rk,0.0_rk,123.0_rk],nearest,parameter,id)
            correct=correct .and. id==2 .and. nearest(1)==unit .and. nearest(4)==0.0_rk .and. parameter(3)==1.0_rk
            call volume%nearest_sample([2.0_rk*unit,0.0_rk,0.0_rk,123.0_rk],nearest,parameter,id)
            correct=correct .and. id==1
            call volume%nearest_sample([0.0_rk,0.0_rk,0.0_rk,nan],nearest,parameter,id)
            correct=correct .and. id==2 .and. nearest(1)==unit .and. nearest(4)==0.0_rk
            call volume%nearest_sample([nan,0.0_rk,0.0_rk,0.0_rk],nearest,parameter,id)
            correct=correct .and. id==0 .and. all(nearest==0.0_rk) .and. all(parameter==0.0_rk)
        end do
        ring(1,:)=[1.0_rk,0.0_rk]
        ring(2,:)=[0.0_rk,1.0_rk]
        ring(3,:)=[-1.0_rk,0.0_rk]
        ring(4,:)=[0.0_rk,-1.0_rk]
        ring(5:6,:)=ring(1:2,:)
        do k=0,1
            do j=0,1
                radius=1.0_rk+0.25_rk*j
                do i=1,6
                    node=i+6*(j+2*k)
                    periodic_controls(node,:)=[radius*ring(i,:),real(k,rk)]
                    periodic_weights(node)=ring_weights(i)
                end do
            end do
        end do
        call volume%define(periodic_knots,linear_knots,linear_knots,periodic_controls,periodic_weights, &
            degree=[2,1,1],wrap_parameters=[.true.,.false.,.false.])
        correct=correct .and. volume%parameter_topology(1)=="periodic"
        do model=1,2
            target=[2.03_rk,0.37_rk,0.63_rk]
            initial=[6.0_rk,0.37_rk,0.63_rk]
            if(model==2) then
                target(1)=5.97_rk
                initial(1)=2.0_rk
            end if
            query=volume%evaluate(target)
            call volume%closest_point(query,1.0e-12_rk,50,parameter,point,initial_parameters=initial,diagnostic=err)
            correct=correct .and. err%ok .and. volume%err%ok
            if(err%ok) correct=correct .and. maxval(abs(parameter-target))<1.0e-9_rk .and. &
                maxval(abs(point-query))<1.0e-11_rk .and. &
                maxval(abs(point-volume%evaluate(parameter)))<1.0e-13_rk
        end do
        call ut%test(ti)%check(name="Nearest searches preserve diagnostics and scale-safe distances", &
            res=correct,expected=.true., &
            msg="Invalid queries, shared diagnostics, candidate consistency or discrete distances failed.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_projection_extremes

    subroutine check_physical_knot_removal_covers(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: source, coarse
        real(rk), parameter :: delta=0.125_rk
        real(rk) :: knots(5,3), controls(12,3), weights(12), xi(3), points(9,3), gauge, bound, observed
        real(rk), allocatable :: cached(:,:)
        integer :: nc(3), index_(3)
        integer, allocatable :: removed(:)
        integer :: d, model, i, j, k, node, sample, other, last
        logical :: correct

        correct=.true.
        do d=1,3
            do model=1,3
                nc=2
                nc(d)=3
                do i=1,3
                    knots(:,i)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
                end do
                knots(:,d)=[0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk]
                gauge=1.0_rk
                if(model==1) gauge=1.0e-200_rk
                if(model==2) gauge=1.0e200_rk
                other=mod(d,3)+1
                last=mod(d+1,3)+1
                do k=1,nc(3)
                    do j=1,nc(2)
                        do i=1,nc(1)
                            node=i+nc(1)*(j-1)+nc(1)*nc(2)*(k-1)
                            index_=[i,j,k]
                            controls(node,:)=[merge(delta,0.0_rk,index_(d)==2), &
                                delta*real(index_(other)-1,rk),delta*real(index_(last)-1,rk)]
                            weights(node)=gauge
                            if(model<3 .and. index_(d)==2) weights(node)=2.0_rk*gauge
                        end do
                    end do
                end do
                call source%define(knots_u=knots(1:nc(1)+2,1),knots_v=knots(1:nc(2)+2,2), &
                    knots_w=knots(1:nc(3)+2,3),points=controls,weights=weights,degree=[1,1,1])
                call source%sample(counts=[3, 2, 2])
                cached=source%samples()
                do sample=1,9
                    xi=[0.37_rk,0.63_rk,0.21_rk]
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
                        xi=[0.37_rk,0.63_rk,0.21_rk]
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
        call ut%test(ti)%check(name="Knot removal bounds error along all axes across weight gauges", &
            res=correct,expected=.true., &
            msg="The Euclidean error of a separable rational kink is delta in every tensor direction.", &
            group="core_volume")
        ti = ti + 1
    end subroutine check_physical_knot_removal_covers

    subroutine check_bezier_extraction_mixed_tenso(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: source, piece
        type(volume_t), allocatable :: pieces(:)
        type(diagnostic) :: err
        real(rk), parameter :: knot1(7)=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot2(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot3(5)=[0.0_rk,0.0_rk,0.3_rk,1.0_rk,1.0_rk]
        integer, parameter :: orders(3,3)=reshape([0,0,0,1,1,1,2,1,1],[3,3])
        real(rk) :: controls(24,3), weights(24), gauge, homogeneous(24,4), xi(3), t(3), h(3)
        real(rk) :: quadratic(3,3), expected_C(12,12), b1(3), b2(2), b3(2), bernstein(12)
        real(rk), allocatable :: C(:,:), bounds(:,:), cached(:,:), parameters1(:), parameters2(:), parameters3(:)
        real(rk), allocatable :: expected(:,:), actual(:,:), values(:), piece_values(:), piece_weights(:), piece_controls(:,:)
        real(rk), allocatable :: independent(:,:)
        integer, allocatable :: ids(:), elements(:,:), display(:,:)
        integer :: i,j,k,node,model,ie,e1,e3,a,b,c_,d,block_,order_index,expected_ids(12)
        logical :: correct

        do k=1,3
            do j=1,2
                do i=1,4
                    node=i+4*(j-1)+8*(k-1)
                    controls(node,:)=[i+0.2_rk*j, j+0.1_rk*i*k, k-0.3_rk*i*j]
                end do
            end do
        end do
        correct=.true.
        do model=1,4
            call source%define(knots_u=knot1,knots_v=knot2,knots_w=knot3,points=controls,degree=[2,1,1])
            gauge=1.0_rk
            weights=1.3_rk
            if (model==3) gauge=1.0e-200_rk
            if (model==4) gauge=1.0e200_rk
            if (model>=3) weights=gauge*[(1.0_rk+0.03_rk*i,i=1,24)]
            if (model>1) call source%set_weights(weights)
            call source%sample(counts=[4, 2, 3])
            cached=source%samples()
            parameters1=source%parameters(1)
            parameters2=source%parameters(2)
            parameters3=source%parameters(3)
            elements=source%elements()
            display=source%sample_cells()
            call source%bezier(pieces,diagnostic=err)
            correct=correct .and. err%ok .and. size(pieces)==4
            if (.not.err%ok .or. size(pieces)/=4) cycle
            do ie=1,size(pieces)
                e1=mod(ie-1,2)+1
                e3=(ie-1)/2+1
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
                do block_=1,4
                    expected_C(3*block_-2:3*block_,3*block_-2:3*block_)=quadratic
                end do
                do k=1,2
                    do j=1,2
                        do i=1,3
                            expected_ids(i+3*(j-1)+6*(k-1))=e1+i-1+4*(j-1)+8*(e3+k-2)
                        end do
                    end do
                end do
                correct=correct .and. all(shape(C)==[12,12]) .and. all(shape(bounds)==[2,3]) &
                    .and. maxval(abs(C-expected_C))<1.0e-13_rk .and. all(ids==expected_ids) &
                    .and. all(ids==elements(ie,:)) .and. all(piece%degree()==[2,1,1]) &
                    .and. all(piece%control_count()==[3,2,2]) .and. all(piece%sample_count()==0) .and. size(piece%samples())==0 &
                    .and. .not.piece%parameter_wrapping(1) .and. .not.piece%parameter_wrapping(2) &
                    .and. .not.piece%parameter_wrapping(3)
                correct=correct .and. all(bounds(:,1)==[0.5_rk*(e1-1),0.5_rk*e1]) &
                    .and. all(bounds(:,2)==[0.0_rk,1.0_rk]) .and. all(bounds(:,3)==knot3(e3+1:e3+2))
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
                        piece_weights=[(1.0_rk,i=1,12)]
                    else
                        piece_weights=piece_weights/maxval(piece_weights)
                    end if
                    actual(:,4)=piece_weights
                    do d=1,3
                        actual(:,d)=piece_controls(:,d)*piece_weights
                    end do
                    correct=correct .and. maxval(abs(actual-expected))<1.0e-11_rk
                end if
                t=[0.37_rk,0.63_rk,0.21_rk]
                h=bounds(2,:)-bounds(1,:)
                xi=bounds(1,:)+t*h
                correct=correct .and. maxval(abs(piece%evaluate(xi)-source%evaluate(xi)))<1.0e-12_rk &
                    .and. maxval(abs(pieces(ie)%evaluate(xi)-source%evaluate(xi)))<1.0e-12_rk
                do order_index=1,3
                    call source%derivative_order(xi,orders(:,order_index),values)
                    call piece%derivative_order(xi,orders(:,order_index),piece_values)
                    correct=correct .and. maxval(abs(matmul(values,controls) &
                        -matmul(piece_values,piece_controls)))<1.0e-8_rk
                    if (model==1) then
                        b1=volume_bezier_test_jet(2,t(1),orders(1,order_index),h(1))
                        b2=volume_bezier_test_jet(1,t(2),orders(2,order_index),h(2))
                        b3=volume_bezier_test_jet(1,t(3),orders(3,order_index),h(3))
                        do c_=1,2
                            do b=1,2
                                do a=1,3
                                    bernstein(a+3*(b-1)+6*(c_-1))=b1(a)*b2(b)*b3(c_)
                                end do
                            end do
                        end do
                        correct=correct .and. maxval(abs(values(ids)-matmul(C,bernstein)))<1.0e-10_rk
                    end if
                end do
            end do
            independent=pieces(2)%control_points()
            call pieces(1)%set_control_points(pieces(1)%control_points()+10.0_rk)
            correct=correct .and. all(pieces(2)%control_points()==independent) .and. source%err%ok &
                .and. all(source%control_points()==controls) .and. all(source%samples()==cached) &
                .and. all(source%parameters(1)==parameters1) .and. all(source%parameters(2)==parameters2) &
                .and. all(source%parameters(3)==parameters3) .and. all(source%elements()==elements) &
                .and. all(source%sample_cells()==display)
            if (model>1) correct=correct .and. all(source%stored_weights()==weights)
        end do
        call ut%test(ti)%check(name="Bezier extraction recovers mixed jets and homogeneous maps", &
            res=correct,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_bezier_extraction_mixed_tenso

    subroutine check_bezier_pieces_preserve_broken(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: source, piece
        type(volume_t), allocatable :: pieces(:)
        real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: knot(:), line(:), controls(:,:), weights(:), bounds(:,:), values(:), piece_values(:)
        integer, allocatable :: ids(:), elements(:,:)
        integer :: model,dir,p,nc(3),degree(3),i,j,k,node,index_(3),normal,other,last,ie
        real(rk) :: xi(3)
        logical :: correct, wrapping(3)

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
            do dir=1,3
                nc=2
                nc(dir)=size(line)
                degree=1
                degree(dir)=p
                wrapping=.false.
                wrapping(dir)=model==4
                other=mod(dir,3)+1
                last=mod(dir+1,3)+1
                if (allocated(controls)) deallocate(controls,weights)
                allocate(controls(product(nc),3),weights(product(nc)))
                do k=1,nc(3)
                    do j=1,nc(2)
                        do i=1,nc(1)
                            node=i+nc(1)*(j-1)+nc(1)*nc(2)*(k-1)
                            index_=[i,j,k]
                            normal=index_(dir)
                            controls(node,:)=[line(normal),real(index_(other)-1,rk), &
                                real(index_(last)-1,rk)+0.1_rk*line(normal)]
                            weights(node)=1.0_rk+0.1_rk*line(normal)+0.03_rk*index_(other)+0.02_rk*index_(last)
                        end do
                    end do
                end do
                select case(dir)
                case(1)
                    call source%define(knots_u=knot,knots_v=linear,knots_w=linear,points=controls,weights=weights, &
                        degree=degree,wrap_parameters=wrapping)
                case(2)
                    call source%define(knots_u=linear,knots_v=knot,knots_w=linear,points=controls,weights=weights, &
                        degree=degree,wrap_parameters=wrapping)
                case default
                    call source%define(knots_u=linear,knots_v=linear,knots_w=knot,points=controls,weights=weights, &
                        degree=degree,wrap_parameters=wrapping)
                end select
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
                        .and. .not.piece%parameter_wrapping(2) .and. .not.piece%parameter_wrapping(3)
                    xi=bounds(1,:)+[0.37_rk,0.63_rk,0.21_rk]*(bounds(2,:)-bounds(1,:))
                    correct=correct .and. maxval(abs(piece%evaluate(xi)-source%evaluate(xi)))<1.0e-12_rk
                    call source%derivative_order(xi,[1,1,1],values)
                    call piece%derivative_order(xi,[1,1,1],piece_values)
                    correct=correct .and. maxval(abs(matmul(values,controls) &
                        -matmul(piece_values,piece%control_points())))<1.0e-9_rk
                end do
                if (model<=2 .and. size(pieces)==2) then
                    xi=[0.25_rk,0.25_rk,0.25_rk]
                    xi(dir)=0.5_rk
                    values=pieces(1)%evaluate(xi)
                    piece_values=pieces(2)%evaluate(xi)
                    correct=correct .and. abs(values(1)-merge(2.0_rk,1.0_rk,p==0))<1.0e-12_rk &
                        .and. abs(piece_values(1)-merge(7.0_rk,10.0_rk,p==0))<1.0e-12_rk
                end if
            end do
        end do
        call ut%test(ti)%check(name="Bezier pieces retain broken, degree-zero and periodic spans", &
            res=correct,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_bezier_pieces_preserve_broken

    subroutine check_bezier_validation_clears_prese(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: source, missing, piece
        type(volume_t), allocatable :: pieces(:)
        type(diagnostic) :: err
        real(rk) :: controls(8,3)
        real(rk), allocatable :: cached(:,:), parameters1(:), parameters2(:), parameters3(:), C(:,:), bounds(:,:)
        integer, allocatable :: ids(:), elements(:,:), display(:,:)
        integer :: i,j,k,node,ie
        logical :: correct

        do k=1,2
            do j=1,2
                do i=1,2
                    node=i+2*(j-1)+4*(k-1)
                    controls(node,:)=[real(i-1,rk),real(j-1,rk),real(k-1,rk)]
                end do
            end do
        end do
        call source%define(counts=[2,2,2],points=controls,weights=[(1.0_rk+0.1_rk*i,i=1,8)])
        call source%sample(counts=[3, 2, 2])
        cached=source%samples()
        parameters1=source%parameters(1)
        parameters2=source%parameters(2)
        parameters3=source%parameters(3)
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
            .and. all(source%stored_weights()==[(1.0_rk+0.1_rk*i,i=1,8)]) &
            .and. all(source%parameters(1)==parameters1) .and. all(source%parameters(2)==parameters2) &
            .and. all(source%parameters(3)==parameters3) .and. all(source%elements()==elements) &
            .and. all(source%sample_cells()==display)
        call source%bezier(1,diagnostic=err)
        call ut%test(ti)%check(name="Failed Bezier extraction clears outputs and preserves source", &
            res=correct.and.err%ok,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_bezier_validation_clears_prese

    pure function volume_bezier_test_jet(p,t,order,h) result(values)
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
    end function volume_bezier_test_jet

    subroutine check_degree_reduction_recovers_rati(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: source,target,coarse
        real(rk) :: controls(18,3),expected(12,3),weights(18),target_weights(12),left(3),right(3)
        real(rk) :: wl,wr,gauge,bound,xi(3)
        real(rk), allocatable :: values(:),target_values(:)
        integer :: dir,other,last,j,k,i,node,index_(3),nc(3),nt(3),reduced,model,order(3),jet
        logical :: correct

        correct=.true.
        do dir=1,3
            other=mod(dir,3)+1
            last=mod(dir+1,3)+1
            nt=2
            nt(other)=3
            nc=nt
            nc(dir)=3
            do model=1,3
                gauge=1.0_rk
                if (model==2) gauge=1.0e-200_rk
                if (model==3) gauge=1.0e200_rk
                do k=1,2
                    do j=1,3
                        left=[0.0_rk,0.2_rk*j,0.1_rk*k+0.03_rk*j*j]
                        right=[1.0_rk,0.5_rk+0.1_rk*k,0.2_rk*j+0.15_rk*k]
                        wl=1.0_rk
                        wr=1.0_rk
                        if (model>1) then
                            wl=1+0.1_rk*j+0.03_rk*k
                            wr=2+0.04_rk*j*k
                        end if
                        index_(other)=j
                        index_(last)=k
                        do i=1,2
                            index_(dir)=i
                            node=index_(1)+nt(1)*(index_(2)-1)+nt(1)*nt(2)*(index_(3)-1)
                            if (i==1) expected(node,:)=left
                            if (i==2) expected(node,:)=right
                            target_weights(node)=gauge*merge(wl,wr,i==1)
                        end do
                        do i=1,3
                            index_(dir)=i
                            node=index_(1)+nc(1)*(index_(2)-1)+nc(1)*nc(2)*(index_(3)-1)
                            if (i==1) controls(node,:)=left
                            if (i==2) controls(node,:)=(wl*left+wr*right)/(wl+wr)
                            if (i==3) controls(node,:)=right
                            weights(node)=gauge*(wl+(i-1)*(wr-wl)/2)
                        end do
                    end do
                end do
                call source%define(counts=nc,points=controls)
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
                correct=correct .and. all(coarse%knots(other)==source%knots(other)) &
                    .and. all(coarse%knots(last)==source%knots(last))
                xi=[0.37_rk,0.63_rk,0.21_rk]
                correct=correct .and. maxval(abs(coarse%evaluate(xi)-target%evaluate(xi)))<1.0e-10_rk
                do jet=1,2
                    order=1
                    order(dir)=jet
                    call coarse%derivative_order(xi,order,values)
                    call target%derivative_order(xi,order,target_values)
                    correct=correct .and. maxval(abs(matmul(values,coarse%control_points()) &
                        -matmul(target_values,expected)))<1.0e-8_rk
                end do
            end do
        end do
        call ut%test(ti)%check(name="Degree reduction recovers rational targets and mixed jets", &
            res=correct,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_degree_reduction_recovers_rati

    subroutine check_degree_reduction_one_whole_net(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: source,coarse,missing
        real(rk), parameter :: delta=0.125_rk
        real(rk) :: controls(27,1),weights(27),bound,observed,xi(3),tol
        real(rk), allocatable :: cached(:,:),parameters(:),knots(:)
        integer, allocatable :: elements(:,:),display(:,:)
        integer :: dir,node,index_(3),i,reduced,t,request_dir
        logical :: correct

        correct=.true.
        do dir=1,3
            controls=0.0_rk
            weights=1.0_rk
            index_=3
            index_(dir)=2
            node=index_(1)+3*(index_(2)-1)+9*(index_(3)-1)
            controls(node,1)=delta
            weights(node)=2.0_rk
            call source%define(counts=[3,3,3],points=controls,weights=weights)
            call source%sample(counts=[3, 2, 2])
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
                    .and. all(coarse%parameters(dir)==parameters)
            end if
            correct=correct .and. all(source%samples()==cached) .and. all(source%knots(dir)==knots)
        end do
        do i=1,6
            coarse=source
            request_dir=1
            t=1
            tol=1.0_rk
            if (i==1) request_dir=0
            if (i==2) request_dir=4
            if (i==3) t=-1
            if (i==4) t=3
            if (i==5) tol=-1.0_rk
            if (i==6) tol=ieee_value(0.0_rk,ieee_quiet_nan)
            call coarse%reduce_degree(request_dir,t,tol,reduced,bound)
            correct=correct .and. .not.coarse%err%ok .and. reduced==0 .and. bound==0.0_rk
            call coarse%err%reset()
            correct=correct .and. all(coarse%control_points()==controls) .and. all(coarse%samples()==cached) &
                .and. all(coarse%elements()==elements)
        end do
        call coarse%reduce_degree(1,0,0.0_rk,reduced,bound)
        correct=correct .and. coarse%err%ok .and. reduced==0 .and. bound==0.0_rk &
            .and. all(coarse%samples()==cached)
        call missing%reduce_degree(1,1,1.0_rk,reduced,bound)
        correct=correct .and. .not.missing%err%ok .and. reduced==0 .and. bound==0.0_rk
        call ut%test(ti)%check(name="Degree reduction enforces a single error budget atomically", &
            res=correct,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_degree_reduction_one_whole_net

    pure real(rk) function volume_geometry_test_power(x,p,k) result(value_)
        real(rk), intent(in) :: x
        integer, intent(in) :: p,k
        integer :: i
        value_=0.0_rk
        if (k>p) return
        value_=x**(p-k)
        do i=0,k-1
            value_=value_*(p-i)
        end do
    end function volume_geometry_test_power

    subroutine check_geometry_derivatives_high(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        integer, parameter :: orders(3,5)=reshape([0,0,0,1,1,1,2,1,2,0,1,2,3,0,0],[3,5])
        integer, parameter :: rational_orders(3,4)=reshape([0,0,0,1,0,0,1,1,1,2,1,3],[3,4])
        real(rk) :: controls(27,3),corner(8,1),weights(8),buffer(8,6),xi(3),expected(4,3)
        real(rk) :: gauge,value_,factorial_,hu,hv,hw,balanced(12,1)
        real(rk), allocatable :: actual(:,:),scalar(:),evaluated(:,:)
        integer :: i,j,k,node,a,b,c,oi,s,model,n,l
        logical :: correct

        buffer=ieee_value(0.0_rk,ieee_quiet_nan)
        buffer(1::2,1)=[0.0_rk,0.25_rk,0.67_rk,1.0_rk]
        buffer(1::2,3)=[0.1_rk,0.73_rk,0.37_rk,0.9_rk]
        buffer(1::2,5)=[0.2_rk,0.31_rk,0.81_rk,0.6_rk]
        do k=0,2
            do j=0,2
                do i=0,2
                    node=1+i+3*j+9*k
                    controls(node,:)=[merge(real(j,rk)/2,0.0_rk,i==2 .and. k==2),real(i*j*k,rk)/8, &
                        merge(1.0_rk,0.0_rk,i==2)+real(j,rk)/2+merge(1.0_rk,0.0_rk,k==2)]
                end do
            end do
        end do
        call volume%define(counts=[3,3,3],points=controls)
        correct=.true.
        do oi=1,size(orders,2)
            a=orders(1,oi)
            b=orders(2,oi)
            c=orders(3,oi)
            do s=1,4
                xi=buffer(2*s-1,1:5:2)
                expected(s,1)=volume_geometry_test_power(xi(1),2,a)*volume_geometry_test_power(xi(2),1,b) &
                    *volume_geometry_test_power(xi(3),2,c)
                expected(s,2)=volume_geometry_test_power(xi(1),1,a)*volume_geometry_test_power(xi(2),1,b) &
                    *volume_geometry_test_power(xi(3),1,c)
                expected(s,3)=volume_geometry_test_power(xi(1),2,a)*volume_geometry_test_power(xi(2),0,b) &
                    *volume_geometry_test_power(xi(3),0,c) &
                    +volume_geometry_test_power(xi(1),0,a)*volume_geometry_test_power(xi(2),1,b) &
                    *volume_geometry_test_power(xi(3),0,c) &
                    +volume_geometry_test_power(xi(1),0,a)*volume_geometry_test_power(xi(2),0,b) &
                    *volume_geometry_test_power(xi(3),2,c)
                scalar=volume%evaluate(xi,order=orders(:,oi))
                correct=correct .and. size(scalar)==3
                if (size(scalar)==3) correct=correct .and. maxval(abs(scalar-expected(s,:)))<1.0e-11_rk
            end do
            actual=volume%evaluate(buffer(1::2,1:5:2),order=orders(:,oi))
            correct=correct .and. all(shape(actual)==[4,3])
            if (all(shape(actual)==[4,3])) correct=correct .and. maxval(abs(actual-expected))<1.0e-11_rk
        end do
        do k=0,1
            do j=0,1
                do i=0,1
                    node=1+i+2*j+4*k
                    weights(node)=1+i+2*j+3*k
                    corner(node,1)=1/weights(node)
                end do
            end do
        end do
        do model=1,2
            gauge=1.0e-200_rk
            if (model==2) gauge=1.0e200_rk
            call volume%define(counts=[2,2,2],points=corner,weights=gauge*weights)
            evaluated=volume%evaluate(buffer(1::2,1:5:2))
            actual=volume%evaluate(buffer(1::2,1:5:2),order=[0,0,0])
            correct=correct .and. all(shape(actual)==shape(evaluated))
            if (all(shape(actual)==shape(evaluated))) correct=correct .and. all(actual==evaluated)
            do oi=1,size(rational_orders,2)
                a=rational_orders(1,oi)
                b=rational_orders(2,oi)
                c=rational_orders(3,oi)
                n=a+b+c
                factorial_=1.0_rk
                do l=1,n
                    factorial_=factorial_*l
                end do
                actual=volume%evaluate(buffer(1::2,1:5:2),order=rational_orders(:,oi))
                correct=correct .and. all(shape(actual)==[4,1])
                do s=1,4
                    xi=buffer(2*s-1,1:5:2)
                    value_=(-1.0_rk)**n*factorial_*2.0_rk**b*3.0_rk**c &
                        /(1+xi(1)+2*xi(2)+3*xi(3))**(n+1)
                    scalar=volume%evaluate(xi,order=rational_orders(:,oi))
                    correct=correct .and. size(scalar)==1
                    if (size(scalar)==1) correct=correct .and. abs(scalar(1)-value_)<1.0e-9_rk*max(1.0_rk,abs(value_))
                    if (all(shape(actual)==[4,1])) correct=correct .and. &
                        abs(actual(s,1)-value_)<1.0e-9_rk*max(1.0_rk,abs(value_))
                end do
            end do
        end do
        do k=0,1
            do j=0,1
                do i=0,1
                    node=1+i+2*j+4*k
                    weights(node)=real((1+i)*(1+2*j)*(1+3*k),rk)
                    corner(node,1)=2.0_rk**50+i*j*k
                end do
            end do
        end do
        call volume%define(counts=[2,2,2],points=corner,weights=weights)
        xi=[0.37_rk,0.63_rk,0.21_rk]
        scalar=volume%evaluate(xi,order=[2,1,3])
        value_=-2592.0_rk/((1+xi(1))**3*(1+2*xi(2))**2*(1+3*xi(3))**4)
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. abs(scalar(1)-value_)<1.0e-9_rk
        ! Individual inverse powers overflow; their combined mixed scale is one.
        hu=1.0e-200_rk
        hv=1.0e200_rk
        hw=1.0e200_rk
        do k=0,1
            do j=0,1
                do i=0,2
                    balanced(1+i+3*j+6*k,1)=merge(real(j*k,rk),0.0_rk,i==2)
                end do
            end do
        end do
        call volume%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,hu,hu,hu], &
            knots_v=[0.0_rk,0.0_rk,hv,hv],knots_w=[0.0_rk,0.0_rk,hw,hw],degree=[2,1,1],points=balanced)
        scalar=volume%evaluate([0.37_rk*hu,0.63_rk*hv,0.21_rk*hw],order=[2,1,1])
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. abs(scalar(1)-2.0_rk)<1.0e-12_rk
        call ut%test(ti)%check(name="Derivatives match polynomial and scaled rational formulas", &
            res=correct,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_geometry_derivatives_high

    subroutine check_geometry_preserve_mixed_knot(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,unwrapped
        real(rk), parameter :: g(6)=[0.0_rk,0.0_rk,1.0_rk,10.0_rk,10.5_rk,13.0_rk]
        real(rk) :: controls(24,3),points(5,3)
        real(rk), allocatable :: actual(:,:),scalar(:),cached(:,:),u(:),v(:),w(:)
        integer, allocatable :: elements(:,:),display(:,:)
        integer :: i,j,k,node
        logical :: correct

        do k=1,6
            do j=0,1
                do i=0,1
                    node=1+i+2*j+4*(k-1)
                    controls(node,:)=[i*j*g(k),i+j+g(k),real(i*j,rk)]
                end do
            end do
        end do
        call volume%define(knots_u=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk],knots_v=[-1.0_rk,0.0_rk,1.0_rk,2.0_rk], &
            knots_w=[0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk], &
            degree=[1,1,2],points=controls,wrap_parameters=[.false.,.false.,.true.])
        call volume%sample(counts=[3, 2, 4])
        cached=volume%samples()
        u=volume%parameters(1)
        v=volume%parameters(2)
        w=volume%parameters(3)
        elements=volume%elements()
        display=volume%sample_cells()
        points(:,1)=[0.37_rk,0.37_rk,0.37_rk,0.37_rk,1.2_rk]
        points(:,2)=0.63_rk
        points(:,3)=[0.25_rk,0.5_rk,0.75_rk,1.0_rk,0.25_rk]
        actual=volume%evaluate(points,order=[1,1,1])
        correct=all(shape(actual)==[5,3])
        if (all(shape(actual)==[5,3])) correct=correct .and. &
            maxval(abs(actual(:,1)-[2.0_rk,2.0_rk,6.0_rk,0.0_rk,0.0_rk]))<1.0e-12_rk &
            .and. maxval(abs(actual(:,2:3)))<1.0e-12_rk
        points(1,3)=nearest(0.5_rk,-1.0_rk)
        actual=volume%evaluate(points(1:2,:),order=[1,1,2])
        correct=correct .and. all(shape(actual)==[2,3])
        if (all(shape(actual)==[2,3])) correct=correct .and. &
            maxval(abs(actual(:,1)-[8.0_rk,16.0_rk]))<1.0e-12_rk .and. maxval(abs(actual(:,2:3)))<1.0e-12_rk
        call unwrapped%define(knots_u=volume%knots(1),knots_v=volume%knots(2),knots_w=volume%knots(3), &
            degree=[1,1,2],points=controls)
        scalar=unwrapped%evaluate([0.37_rk,0.63_rk,1.0_rk],order=[1,1,1])
        correct=correct .and. size(scalar)==3
        if (size(scalar)==3) correct=correct .and. maxval(abs(scalar-[10.0_rk,0.0_rk,0.0_rk]))<1.0e-12_rk
        correct=correct .and. volume%err%ok .and. all(volume%control_points()==controls) &
            .and. all(volume%samples()==cached) .and. all(volume%parameters(1)==u) .and. all(volume%parameters(2)==v) &
            .and. all(volume%parameters(3)==w) .and. all(volume%elements()==elements) &
            .and. all(volume%sample_cells()==display)
        call ut%test(ti)%check(name="Derivatives preserve mixed knot traces, wrapping and caches", &
            res=correct,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_geometry_preserve_mixed_knot

    subroutine check_geometry_validate_order_rank(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume,missing,extreme
        real(rk) :: controls(8,3),huge_controls(8,1),nan
        real(rk), allocatable :: scalar(:),actual(:,:),empty(:,:),cached(:,:)
        integer, allocatable :: badorder(:)
        integer :: i,j,k,node,l,index_
        logical :: correct

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        do k=0,1
            do j=0,1
                do i=0,1
                    node=1+i+2*j+4*k
                    controls(node,:)=real([i,j,k],rk)
                    huge_controls(node,1)=merge(1.0e308_rk,-1.0e308_rk,i==1)
                end do
            end do
        end do
        call volume%define(counts=[2,2,2],points=controls)
        call volume%sample(counts=[3, 2, 3])
        cached=volume%samples()
        correct=.true.
        do l=0,4
            badorder=[(0,index_=1,l)]
            if (l==3) badorder=[0,-1,0]
            scalar=volume%evaluate([0.3_rk,0.7_rk,0.2_rk],order=badorder)
            actual=volume%evaluate(reshape([0.3_rk,0.7_rk,0.2_rk],[1,3]),order=badorder)
            correct=correct .and. size(scalar)==0 .and. all(shape(actual)==0)
        end do
        scalar=volume%evaluate([0.3_rk,0.7_rk],order=[1,0,0])
        correct=correct .and. size(scalar)==0
        actual=volume%evaluate(reshape([0.3_rk,0.7_rk],[1,2]),order=[1,0,0])
        correct=correct .and. all(shape(actual)==0)
        scalar=volume%evaluate([0.3_rk,0.7_rk,nan],order=[1,0,0])
        correct=correct .and. size(scalar)==0
        scalar=volume%evaluate([0.3_rk,0.7_rk,0.2_rk,nan],order=[1,0,0])
        correct=correct .and. size(scalar)==3
        if (size(scalar)==3) correct=correct .and. maxval(abs(scalar-[1.0_rk,0.0_rk,0.0_rk]))<1.0e-12_rk
        scalar=missing%evaluate([0.3_rk,0.7_rk,0.2_rk],order=[1,0,0])
        correct=correct .and. size(scalar)==0 .and. missing%err%ok
        allocate(empty(0,3), source=0.0_rk)
        actual=volume%evaluate(empty,order=[1,0,0])
        correct=correct .and. all(shape(actual)==[0,3])
        actual=volume%evaluate(empty,order=[1,0])
        correct=correct .and. all(shape(actual)==0) .and. volume%err%ok
        call volume%err%set(code=100,severity=1,category="derivative_test",message="Preserve this diagnostic.", &
            location="evaluate",suggestion="Reset before querying.")
        scalar=volume%evaluate([0.3_rk,0.7_rk,0.2_rk],order=[1,0,0])
        correct=correct .and. size(scalar)==0 .and. .not.volume%err%ok
        call volume%err%reset()
        correct=correct .and. all(volume%samples()==cached)
        call extreme%define(counts=[2,2,2],points=huge_controls)
        scalar=extreme%evaluate([0.5_rk,0.5_rk,0.5_rk],order=[1,0,0])
        correct=correct .and. size(scalar)==0
        actual=extreme%evaluate(reshape([0.5_rk,-0.1_rk,0.5_rk,0.5_rk,0.5_rk,0.5_rk],[2,3]),order=[1,0,0])
        correct=correct .and. all(shape(actual)==0)
        scalar=extreme%evaluate([0.5_rk,0.5_rk,0.5_rk],order=[2,0,0])
        correct=correct .and. size(scalar)==1
        if (size(scalar)==1) correct=correct .and. scalar(1)==0.0_rk
        scalar=extreme%evaluate([-0.1_rk,0.5_rk,0.5_rk],order=[1,0,0])
        correct=correct .and. size(scalar)==1 .and. extreme%err%ok
        if (size(scalar)==1) correct=correct .and. scalar(1)==0.0_rk
        call ut%test(ti)%check(name="Derivative failures preserve diagnostics and validate order rank", &
            res=correct,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_geometry_validate_order_rank

    subroutine run_volume_tests(ut, ti, export_directory)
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
        call check_volume_primitives(ut, ti)
        call check_box_faces(ut, ti)
        call check_visualization_cells(ut, ti)
        call check_bspline_volume_least_squares(ut, ti)
        call check_unclamped_domain(ut, ti)
        call check_out_of_domain_volume_geometry(ut, ti)
        call check_repeated_knots(ut, ti)
        call check_uniform_weight_scaling_volume(ut, ti)
        call check_derivative_differences(ut, ti)
        call check_unclamped_refinement(ut, ti)
        call check_refinement_maps(ut, ti)
        call check_zero_iteration_volume_outputs(ut, ti)
        call check_definition_validation(ut, ti)
        call check_rejected_refinement(ut, ti)
        call check_unset_queries(ut, ti)
        call check_derivative_orders(ut, ti)
        call check_element_invariants(ut, ti)
        call check_mixed_knot_families(ut, ti)
        call check_full_break_elevation_geometry(ut, ti)
        call check_tiny_elements(ut, ti)
        call check_periodic_parameters(ut, ti)
        call check_copied_volume_export(ut, ti)
        call check_rejects_geometry_changing(ut, ti)
        call check_define_clears_old_volume(ut, ti)
        call check_volume_directional_topology(ut, ti)
        call check_volume_periodic_dof_map(ut, ti)
        call check_elevated_periodic_topology(ut, ti)
        call check_periodic_elevation_geometry(ut, ti)
        call check_nonremovable_periodic_volume(ut, ti)
        call check_mapping_policy(ut, ti)
        call check_put_nurbs_volume_cache(ut, ti)
        call check_nurbs_fit_maxit_rollback(ut, ti)
        call check_projected_boundary_descent(ut, ti)
        call check_projective_scale_invariance(ut, ti)
        call check_measure_weight_scale(ut, ti)
        call check_refinement_tiny_weights(ut, ti)
        call check_volume_control_validation(ut, ti)
        call check_scaled_volume_nearest_point(ut, ti)
        call check_fit_inputs(ut, ti)
        call check_rational_polynomial_fit(ut, ti)
        call check_small_domain_volume_grid(ut, ti)
        call check_volume_directional_qr_fallback(ut, ti)
        call check_ansatz_element_volume_batch(ut, ti)
        call check_ansatz_element_volume_strict(ut, ti)
        call check_affine_volume_covariance_cache(ut, ti)
        call check_invalid_volume_affine_shape(ut, ti)
        call check_queries_preserve_sampled(ut, ti)
        call check_element_numbering(ut, ti)
        call check_point_evaluator_rejects(ut, ti)
        call check_faces_use_current_tensor(ut, ti)
        call check_invalid_volume_tensor_queries(ut, ti)
        call check_analysis_uses_caller_owned(ut, ti)
        call check_scaled_jacobians_preserve(ut, ti)
        call check_retained_grid(ut, ti)
        call check_rejected_controls(ut, ti)
        call check_rational_weight_gauge(ut, ti)
        call check_atomic_sampling(ut, ti)
        call check_paired_sampling(ut, ti)
        call check_selected_hessians(ut, ti)
        call check_analytic_hessians(ut, ti)
        call check_strided_batches(ut, ti)
        call check_basis_normalization(ut, ti)
        call check_derivative_contraction(ut, ti)
        call check_scaled_integrals(ut, ti)
        call check_unsigned_volume(ut, ti)
        call check_partial_measures(ut, ti)
        call check_repeated_spans(ut, ti)
        call check_hessian_validation(ut, ti)
        call check_periodic_volume_removes_knots(ut, ti)
        call check_knot_removal_reports_only(ut, ti)
        call check_spline_clears_derived_caches(ut, ti)
        call check_rational_slices(ut, ti)
        call check_wrapped_slices(ut, ti)
        call check_rejected_slice(ut, ti)
        call check_rational_restriction(ut, ti)
        call check_one_sided_split(ut, ti)
        call check_atomic_restriction(ut, ti)
        call check_mapped_derivatives(ut, ti)
        call check_signed_volume_axes(ut, ti)
        call check_periodic_maps(ut, ti)
        call check_rejected_maps(ut, ti)
        call check_narrow_cells(ut, ti)
        call check_warm_inversion(ut, ti)
        call check_projection_extremes(ut, ti)
        call check_physical_knot_removal_covers(ut, ti)
        call check_bezier_extraction_mixed_tenso(ut, ti)
        call check_bezier_pieces_preserve_broken(ut, ti)
        call check_bezier_validation_clears_prese(ut, ti)
        call check_degree_reduction_recovers_rati(ut, ti)
        call check_degree_reduction_one_whole_net(ut, ti)
        call check_geometry_derivatives_high(ut, ti)
        call check_geometry_preserve_mixed_knot(ut, ti)
        call check_geometry_validate_order_rank(ut, ti)

        call check_rational_fit(ut, ti)
        call check_lattice_binding(ut,ti)
        call check_framed_lattice(ut,ti)
        call check_spatial_control_update(ut,ti)
        call check_tensor_grid_sampling(ut,ti)
    end subroutine run_volume_tests

    subroutine check_tensor_grid_sampling(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(volume_t) :: volume
        real(rk),parameter :: u(*)=[0.0_rk,0.2_rk,0.5_rk,0.9_rk,1.0_rk]
        real(rk),parameter :: v(*)=[1.0_rk,0.25_rk,0.25_rk,0.0_rk],w(*)=[0.0_rk,0.7_rk,1.0_rk]
        real(rk) :: controls(24,3),weights(24)
        real(rk),allocatable :: parameters(:,:),sampled(:,:),paired(:,:)
        integer :: i,mode
        logical :: valid

        do i=1,size(weights)
            controls(i,:)=real([mod(i,4),i*i,mod(3*i,7)],rk)/24.0_rk
            weights(i)=1.0_rk+real(mod(i,3),rk)
        end do
        call cad_grid%ndgrid(u,v,w,parameters)
        valid=.true.
        do mode=1,2
            if(mode==1)then
                call volume%define(counts=[4,3,2],degree=[2,2,1],points=controls)
            else
                call volume%define(counts=[4,3,2],degree=[2,2,1],points=controls,weights=weights)
            end if
            call volume%sample(u=u,v=v,w=w)
            sampled=volume%samples()
            paired=volume%evaluate(parameters)
            valid=valid.and.volume%err%ok.and.all(shape(sampled)==shape(parameters)).and.all(shape(sampled)==shape(paired))
            if(valid)valid=maxval(abs(sampled-paired))<=64.0_rk*epsilon(1.0_rk)*maxval(abs(paired))
        end do
        call ut%test(ti)%check(name="Tensor grids match paired evaluation in parameter order", &
            res=valid,expected=.true.,group="core_volume")
        ti = ti + 1
    end subroutine check_tensor_grid_sampling

    subroutine check_rational_fit(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: reference, fitted
        integer, parameter :: degree(3)=[2,2,1], nc(3)=[4,3,3], samples(3)=[8,7,6]
        real(rk) :: controls(product(nc),3), weights(product(nc)), parameter(3), error, difference(3)
        real(rk), allocatable :: grid(:,:), positions(:,:)
        integer :: i, j, k, id

        do k=1,nc(3)
            do j=1,nc(2)
                do i=1,nc(1)
                    id=i+nc(1)*(j-1+nc(2)*(k-1))
                    controls(id,:)=[0.3_rk*i+0.01_rk*j*k,0.5_rk*j-0.03_rk*k,0.25_rk*k+0.1_rk*i*j]
                    weights(id)=1+0.12_rk*sin(real(id,rk))
                end do
            end do
        end do
        call reference%define(degree=degree,counts=nc,points=controls,weights=weights)
        fitted=reference
        call cad_grid%ndgrid(cad_grid%linspace(0.0_rk,1.0_rk,samples(1)),cad_grid%linspace(0.0_rk,1.0_rk,samples(2)), &
                    cad_grid%linspace(0.0_rk,1.0_rk,samples(3)),grid)
        positions=reference%evaluate(grid)
        call fitted%fit_nurbs(grid,positions,samples,max_iterations=25,tolerance=1e-12_rk)
        error = huge(1.0_rk)
        if (fitted%err%ok) then
            error = 0.0_rk
            do i = 1, 29
                parameter = (mod(i * [3, 31, 79], 59) + 0.5_rk) / 59
                difference = fitted%evaluate(parameter) - reference%evaluate(parameter)
                if (.not. all(ieee_is_finite(difference))) then
                    error = huge(1.0_rk)
                    exit
                end if
                error = max(error, maxval(abs(difference)))
            end do
        end if
        call ut%test(ti)%check(name="Multispan rational volume fit at held-out points", group="core_volume", &
            res=error, expected=0.0_rk, tol=1.0e-10_rk)
        ti = ti + 1
    end subroutine check_rational_fit

    pure logical function mapped_shape(mapped, extent)
        real(rk), allocatable, intent(in) :: mapped(:, :)
        integer, intent(in) :: extent(2)

        mapped_shape = allocated(mapped)
        if (mapped_shape) mapped_shape = all(shape(mapped) == extent)
    end function mapped_shape

    subroutine check_lattice_binding(ut, ti)
        use forcad_core, only: lattice_t => lattice
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(lattice_t) :: lattice
        type(diagnostic) :: issue
        real(rk) :: bad(4,3)
        real(rk) :: xyz(4,3),delta(3)
        real(rk), allocatable :: mapped(:, :), net(:, :)
        real(rk) :: before(4, 3)
        character(:),allocatable :: error
        integer :: i
        logical :: correct
        xyz=0.0_rk
        xyz(:,1)=[10.0_rk,11.0_rk,13.0_rk,17.0_rk]
        xyz(:,2)=2.0_rk
        call lattice%fit(xyz,error,nc=[5,3,2],movable=[.true.,.true.,.true.,.false.])
        if (len(error) == 0) call lattice%evaluate(mapped, error)
        correct = len(error) == 0 .and. mapped_shape(mapped, shape(xyz))
        if (correct) correct = all(mapped == xyz)
        call ut%test(ti)%check(name="Fitting preserves straight source coordinates", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1
        net=lattice%volume%control_points()
        delta=[1.0_rk,-0.5_rk,2.0_rk]
        do i=1,size(net,1)
            net(i,:)=net(i,:)+delta
        end do
        call lattice%volume%set_control_points(net)
        call lattice%evaluate(mapped,error,pinned=[.true.,.false.,.false.,.false.])
        correct = len(error) == 0 .and. mapped_shape(mapped, shape(xyz))
        before = xyz
        if (correct) then
            before = mapped
            correct = all(mapped(1, :) == xyz(1, :)) .and. all(mapped(4, :) == xyz(4, :))
            correct = correct .and. maxval(abs(mapped(2:3, :) - xyz(2:3, :) - spread(delta, 1, 2))) < 1.0e-12_rk
        end if
        call ut%test(ti)%check(name="Translation preserves pins and moves selected controls", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1
        call lattice%volume%set_weights(3.0_rk,7)
        call lattice%evaluate(mapped,error,pinned=[.true.,.false.,.false.,.false.])
        correct = len(error) == 0 .and. mapped_shape(mapped, shape(before))
        if (correct) then
            correct = any(abs(mapped(2, :) - before(2, :)) > 1.0e-8_rk)
            before = mapped
        end if
        call lattice%evaluate(mapped,error,pinned=[.true.,.false.,.false.,.false.])
        correct = correct .and. len(error) == 0 .and. mapped_shape(mapped, shape(before))
        if (correct) correct = all(mapped == before)
        call ut%test(ti)%check(name="Weight edits influence geometry without accumulating", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1
        call lattice%fit(xyz,error,nc=[1,3,3])
        correct=len(error)>0
        call lattice%evaluate(mapped,error,pinned=[.true.,.false.,.false.,.false.])
        correct = correct .and. len(error) == 0 .and. mapped_shape(mapped, shape(before))
        if (correct) correct = all(mapped == before)
        call ut%test(ti)%check(name="Rejected binding preserves the lattice", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1
        call lattice%fit(xyz,error,nc=[huge(1),2,2],diagnostic=issue)
        correct=issue%get_code()==1011.and.issue%get_location()=='define'
        call lattice%fit(xyz,error,movable=[.true.],diagnostic=issue)
        correct=correct.and.issue%get_code()==1041.and.issue%get_category()=='geometry'
        call lattice%evaluate(mapped,error,pinned=[.false.],diagnostic=issue)
        correct=correct.and.issue%get_code()==1053.and.issue%has_error().and..not.allocated(mapped)
        call ut%test(ti)%check(name="Invalid extents and masks fail before indexing", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        call lattice%rebase(xyz(1:3,:),error,issue)
        correct=issue%get_code()==1052.and.issue%get_location()=='rebase_lattice'
        bad=xyz
        bad(2,2)=ieee_value(0.0_rk,ieee_quiet_nan)
        call lattice%rebase(bad,error,issue)
        correct=correct.and.issue%get_code()==1007.and.issue%get_location()=='rebase_lattice'
        call lattice%evaluate(mapped,error,pinned=[.true.,.false.,.false.,.false.],diagnostic=issue)
        correct = correct .and. len(error) == 0 .and. issue%ok .and. mapped_shape(mapped, shape(before))
        if (correct) correct = all(mapped == before)
        call ut%test(ti)%check(name="Invalid rebase preserves source and binding", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        call lattice%edit_handle(2,error,row=1,offset=delta,weight=0.0_rk,diagnostic=issue)
        correct=issue%get_code()==1003.and.issue%get_location()=='edit_handle'.and. &
            issue%get_message()==error.and.len_trim(issue%get_suggestion())>0
        call lattice%evaluate(mapped,error,pinned=[.true.,.false.,.false.,.false.],diagnostic=issue)
        correct = correct .and. len(error) == 0 .and. issue%ok .and. mapped_shape(mapped, shape(before))
        if (correct) correct = all(mapped == before)
        if (correct) call lattice%rebase(mapped, error, issue)
        call lattice%evaluate(mapped,error,pinned=[.true.,.true.,.true.,.true.],diagnostic=issue)
        correct = correct .and. len(error) == 0 .and. issue%ok .and. mapped_shape(mapped, shape(before))
        if (correct) correct = all(mapped == before)
        call ut%test(ti)%check(name="Rejected row edits preserve the net and pins", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        call lattice%volume%sample(counts=[3, 3, 3])
        net=lattice%volume%samples()
        call lattice%edit_handle(7,error,offset=[0.0_rk,0.0_rk,0.0_rk],weight=3.0_rk,diagnostic=issue)
        correct=issue%ok.and.size(net,1)==27.and.all(shape(lattice%volume%samples())==shape(net))
        if(correct)correct=all(lattice%volume%samples()==net)
        call lattice%volume%set_weights(-1.0_rk,7)
        call lattice%evaluate(mapped,error,diagnostic=issue)
        correct=correct.and.issue%get_code()==1003.and.issue%get_location()==lattice%volume%err%get_location()
        call ut%test(ti)%check(name="Unchanged handles keep samples and forward volume errors", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        correct=.true.
        do i=1,2
            call lattice%fit(xyz(:,:i),error)
            if (len(error) == 0) call lattice%evaluate(mapped, error)
            correct = correct .and. len(error) == 0 .and. mapped_shape(mapped, [4, i])
            if (correct) correct = all(mapped == xyz(:, :i))
        end do
        call ut%test(ti)%check(name="Lattices retain source dimension for 1D and 2D curves", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1
    end subroutine check_lattice_binding

    subroutine check_framed_lattice(ut,ti)
        use forcad_core, only: frame_t => frame, lattice_t => lattice
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(lattice_t) :: lattice
        type(frame_t) :: frame,captured,bad
        real(rk),parameter :: z5(3)=[0.0_rk,0.0_rk,5.0_rk], tol=64*epsilon(1.0_rk)
        real(rk) :: xyz(3,3),target(3),expected(3),tiny_net(2,3)
        real(rk),allocatable :: handles(:,:),weights(:),mapped(:,:),before(:,:)
        integer :: i,dim
        logical :: correct
        character(:),allocatable :: error

        ! Local X, Y, Z point along world Y, Z, X respectively.
        frame%origin=[7.0_rk,11.0_rk,-13.0_rk]
        frame%axes=reshape([0,1,0,0,0,1,1,0,0],[3,3])
        xyz(1,:)=frame%point_to_world([2.0_rk,4.0_rk,6.0_rk])
        xyz(3,:)=frame%point_to_world([4.0_rk,8.0_rk,12.0_rk])
        xyz(2,:)=(xyz(1,:)+xyz(3,:))/2
        call lattice%fit(xyz,error,frame=frame)
        captured = lattice%frame()
        correct = len(error) == 0 .and. all(captured%origin == frame%origin) .and. all(captured%axes == frame%axes)
        correct=correct.and.all(lattice%handle_position(1,captured)==[2,4,6])
        correct=correct.and.all(lattice%handle_position(27,captured)==[4,8,12])
        correct=correct.and.all(lattice%handle_position(1)==xyz(1,:))
        call ut%test(ti)%check(name="Fit frames return world and local corners", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        handles=lattice%volume%control_points()
        call lattice%edit_handle(14,error,row=1,offset=z5,frame=captured)
        correct = len(error) == 0
        do i=1,size(handles,1)
            expected=handles(i,:)
            if(i>=13.and.i<=15)expected=expected+[5,0,0]
            correct=correct.and.all(lattice%handle_position(i)==expected)
        end do
        call lattice%evaluate(mapped,error,pinned=[.true.,.false.,.true.])
        correct = correct .and. len(error) == 0 .and. mapped_shape(mapped, shape(xyz))
        if (correct) correct = all(mapped(1, :) == xyz(1, :)) .and. all(mapped(3, :) == xyz(3, :))
        if (correct) correct = maxval(abs(mapped(2, :) - xyz(2, :) - [1.25_rk, 0.0_rk, 0.0_rk])) < tol
        call ut%test(ti)%check(name="Local Z shifts the middle U row along world X", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        handles=lattice%volume%control_points()
        target=lattice%handle_position(14,captured)+[2,0,0]
        call lattice%edit_handle(14,error,row=2,position=target,frame=captured,weight=2.0_rk)
        weights = lattice%volume%stored_weights()
        correct = len(error) == 0 .and. size(weights) == size(handles, 1)
        do i=1,size(handles,1)
            expected=handles(i,:)
            if(any(i==[11,14,17]))expected=expected+[0,2,0]
            correct=correct.and.all(lattice%handle_position(i)==expected)
            if (correct) correct = weights(i) == merge(2, 1, any(i == [11, 14, 17]))
        end do
        target=[1.0_rk,2.0_rk,3.0_rk]
        call lattice%edit_handle(5,error,position=target)
        correct = correct .and. len(error) == 0
        if (correct) correct = all(lattice%handle_position(5) == target)
        call ut%test(ti)%check(name="V row position and weight edits affect only its handles", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        handles=lattice%volume%control_points()
        bad=frame
        bad%axes(:,2)=bad%axes(:,1)
        call lattice%edit_handle(14,error,row=3,position=target,offset=z5)
        correct=len(error)>0
        call lattice%edit_handle(14,error,offset=z5,weight=0.0_rk)
        correct=correct.and.len(error)>0
        call lattice%edit_handle(14,error,row=4,offset=z5)
        correct=correct.and.len(error)>0
        call lattice%edit_handle(28,error,weight=2.0_rk)
        correct=correct.and.len(error)>0
        call lattice%edit_handle(14,error,offset=z5,frame=bad)
        correct=correct.and.len(error)>0
        target(2)=ieee_value(0.0_rk,ieee_quiet_nan)
        call lattice%edit_handle(14,error,position=target,weight=1.0_rk)
        correct=correct.and.len(error)>0
        call lattice%fit(xyz,error,frame=bad)
        captured=lattice%frame()
        correct=correct.and.len(error)>0.and.all(captured%origin==frame%origin).and.all(captured%axes==frame%axes)
        correct=correct.and.size(lattice%handle_position(0))==0.and.size(lattice%handle_position(14,bad))==0
        correct=correct.and.all(lattice%volume%control_points()==handles).and.all(lattice%volume%stored_weights()==weights)
        call ut%test(ti)%check(name="Invalid handle edits and frames preserve the lattice", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        call lattice%volume%insert_knots(1,[0.5_rk],[1])
        call lattice%volume%elevate_degree(2,1)
        lattice%volume=lattice%volume%reparameterize(3,-1.0_rk,1.0_rk)
        captured = lattice%frame()
        correct = lattice%volume%err%ok
        correct = correct .and. all(captured%origin == frame%origin) .and. all(captured%axes == frame%axes)
        handles=lattice%volume%control_points()
        weights=lattice%volume%stored_weights()
        call lattice%edit_handle(18,error,row=3,weight=4.0_rk)
        correct = correct .and. len(error) == 0 .and. size(weights) >= 34
        if (correct) then
            weights(2:34:16) = 4.0_rk
            correct = all(lattice%volume%control_points() == handles) .and. all(lattice%volume%stored_weights() == weights)
        end if
        call ut%test(ti)%check(name="Refinement retains the frame and updates the W row stride", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        ! The tiny box is resolvable around the source but collapses at the remote frame origin.
        tiny_net(1,:)=[1.0_rk,2.0_rk,3.0_rk]*epsilon(1.0_rk)
        tiny_net(2,:)=2*tiny_net(1,:)
        captured=frame
        captured%origin=1.0_rk/epsilon(1.0_rk)
        call lattice%fit(tiny_net,error,frame=captured)
        correct = len(error) == 0
        if (correct) correct = all(lattice%handle_position(1) == tiny_net(1, :)) .and. &
            all(lattice%handle_position(27) == tiny_net(2, :))
        target=lattice%handle_position(14,captured)
        before=lattice%volume%control_points()
        call lattice%edit_handle(14,error,position=target,frame=captured)
        correct=correct.and.len(error)==0.and.all(lattice%volume%control_points()==before)
        call lattice%evaluate(mapped,error)
        correct = correct .and. len(error) == 0 .and. mapped_shape(mapped, shape(tiny_net))
        if (correct) correct = all(mapped == tiny_net)
        call ut%test(ti)%check(name="Remote frame origins preserve tiny extents and unchanged edits", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1

        xyz=0.0_rk
        xyz(:,1)=[0.0_rk,0.5_rk,1.0_rk]
        frame%axes=reshape([1,0,0,0,0,1,0,-1,0],[3,3])
        correct=.true.
        do dim=1,2
            xyz(:,2)=merge(2.0_rk,0.0_rk,dim==2)
            call lattice%fit(xyz(:,:dim),error,frame=frame,spatial=.true.)
            if (len(error) == 0) call lattice%evaluate(mapped, error)
            correct = correct .and. len(error) == 0 .and. mapped_shape(mapped, [3, 3])
            if (correct) correct = all(mapped == xyz)
            if (.not. correct) exit

            call lattice%edit_handle(14, error, row=1, offset=[0.0_rk, 4.0_rk, 0.0_rk], frame=frame)
            if (len(error) == 0) call lattice%evaluate(mapped, error, pinned=[.true., .false., .true.])
            correct = len(error) == 0 .and. mapped_shape(mapped, [3, 3])
            if (correct) correct = all(mapped(:, 1:2) == xyz(:, 1:2)) .and. all(mapped(:, 3) == [0, 1, 0])
        end do
        call ut%test(ti)%check(name="Spatial fitting bends embedded 1D and 2D controls into Z", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1
    end subroutine check_framed_lattice

    subroutine check_spatial_control_update(ut,ti)
        use forcad_core, only: curve_t => curve
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(curve_t) :: curve
        type(surface_t) :: surface
        type(volume_t) :: volume
        real(rk) :: xyz(8,3),w(8)
        integer :: i
        logical :: correct

        xyz=0.0_rk
        xyz(:,1)=[(real(i,rk),i=1,8)]
        w=xyz(:,1)
        call curve%define(counts=3,degree=2,points=xyz(:3,:1),weights=w(:3))
        call curve%set_control_points(xyz(:3,:3))
        correct=.not.curve%err%ok
        call curve%err%reset()
        call curve%set_control_points(xyz(:3,:),spatial=.true.)
        correct=correct.and.curve%is_valid().and.size(curve%control_points(),2)==3.and.all(curve%stored_weights()==w(:3))
        call surface%define(counts=[2,2],degree=[1,1],points=xyz(:4,:2),weights=w(:4))
        call surface%set_control_points(xyz(:4,:),spatial=.true.)
        correct=correct.and.surface%is_valid().and.size(surface%control_points(),2)==3.and.all(surface%stored_weights()==w(:4))
        call volume%define(counts=[2,2,2],degree=[1,1,1],points=xyz(:,:1),weights=w)
        call volume%set_control_points(xyz,spatial=.true.)
        correct=correct.and.volume%is_valid().and.size(volume%control_points(),2)==3.and.all(volume%stored_weights()==w)
        call volume%set_control_points(xyz(:,:2),spatial=.true.)
        correct=correct.and..not.volume%err%ok
        call volume%err%reset()
        correct=correct.and.all(volume%control_points()==xyz)
        call ut%test(ti)%check(name="Spatial edits promote every patch rank to XYZ at fixed topology", &
            res=correct, expected=.true., group="core_volume")
        ti = ti + 1
    end subroutine check_spatial_control_update

end module test_core_volume
