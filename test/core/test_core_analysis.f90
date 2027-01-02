!> Reference fields on existing mesh and NURBS owners. No solver required.
module test_core_analysis
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: analysis_data, curve, diagnostic, mesh, multipatch_surface, rk, surface, volume
    use forunittest, only: unit_tests

    implicit none(type, external)
    private

    public :: run_analysis_tests
    integer, parameter, public :: analysis_checks = 46
    real(rk), parameter :: tolerance = 64.0_rk * epsilon(1.0_rk)

    logical :: received

contains

    subroutine inspect_ids(ids, sides)
        integer, intent(in) :: ids(:)
        integer, optional, intent(in) :: sides(:)

        if (present(sides)) then
            received = all(ids == 1) .and. all(sides == [1, 2])
        else
            received = all(ids == [2, 1])
        end if
    end subroutine inspect_ids

    subroutine inspect_components(values)
        real(rk), intent(in) :: values(:, :)

        received = all(shape(values) == [2, 2]) .and. all(values(:, 2) == [4.0_rk, -2.0_rk])
    end subroutine inspect_components

    subroutine run_analysis_tests(ut, ti, export_directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: export_directory
        type(curve) :: line
        type(mesh) :: grid
        type(multipatch_surface) :: pair
        type(volume) :: block
        logical :: generated

        call line%define(points = reshape([0.0_rk, 2.0_rk], [2, 1]), weights = [1.0_rk, 3.0_rk])
        call grid%generate(line, [2], generated)
        call check_sets(grid, generated)
        call check_mesh_fields(grid)
        call check_curve_fields(line)
        call check_joined_fields(pair)
        call check_volume_fields(block)
        call check_iga_series(pair, block)
        call check_time_series()
        call check_rolling_series()
        call check_indexed_series(export_directory // "series.bin")

    contains

        subroutine check_sets(owner, ready)
            logical, intent(in) :: ready
            type(mesh), intent(in) :: owner
            type(mesh) :: empty
            type(analysis_data) :: data
            type(diagnostic) :: status
            integer, allocatable :: ids(:), sides(:)
            logical :: valid

            call empty%analysis(data)
            valid = .not. data%err%ok
            call data%initialize(1, nodes = -1)
            valid = valid .and. .not. data%err%ok
            call owner%analysis(data)
            call check("Initialization requires an existing owner and derives the native rank", &
                valid .and. ready .and. data%err%ok .and. data%rank() == 1 .and. data%entity_count("node") == 2)

            call data%add_set("supports", "node", [2, 1])
            call data%add_set("ends", "side", [1, 1], [1, 2])
            call data%get_set("ends", ids, sides)
            valid = data%err%ok
            if (valid) valid = all(ids == 1) .and. all(sides == [1, 2])
            call check("Two sides of the same cell are distinct members", valid .and. data%set_count() == 2 .and. &
                data%set_member(1, 1) == 2 .and. data%set_side(2, 2) == 2 .and. data%set_location(2) == "side")

            received = .false.
            call data%visit_set("supports", inspect_ids, status)
            valid = received .and. status%ok
            received = .false.
            call data%visit_set("ends", inspect_ids, status)
            call check("Read original set order and optional side IDs", valid .and. received .and. status%ok)

            call data%update_set("ends", [1, 1], [1, 1])
            valid = .not. data%err%ok
            call data%update_set("ends", [1], [3])
            valid = valid .and. .not. data%err%ok
            call data%update_set("supports", [1, 3])
            valid = valid .and. .not. data%err%ok
            call data%add_set("ends", "cell", [1])
            call check("Invalid IDs, duplicate names and repeated pairs preserve all previous sets", &
                valid .and. .not. data%err%ok .and. data%set_size(2) == 2 .and. data%set_member(1, 1) == 2)

            call data%rename_set("ends", "edges")
            call data%remove_set("supports")
            call data%update_set("edges", [1], [1])
            call check("Set rename, removal and update keep membership aligned", data%err%ok .and. &
                data%set_count() == 1 .and. data%set_name(1) == "edges" .and. data%set_size(1) == 1 .and. &
                data%in_set(1, 1, 1) .and. .not. data%in_set(1, 1, 2))
        end subroutine check_sets

        subroutine check_mesh_fields(owner)
            type(mesh), intent(in) :: owner
            type(analysis_data) :: data, history
            type(diagnostic) :: status
            real(rk), allocatable :: values(:, :)
            real(rk) :: result(2), low, high
            logical :: success, valid

            call owner%analysis(data)
            call data%add_set("edges", "side", [1], [1])
            call data%add_field("U", "node", reshape([3, 0, 4, -2] * 1.0_rk, [2, 2]), "mm")
            received = .false.
            call data%visit_field("missing", inspect_components, status)
            valid = .not. received .and. status%has_error()
            call data%visit_field("U", inspect_components, status)
            call check("A field visitor sees successful lookups in entity-component order", valid .and. received .and. status%ok)
            call data%range(1, 0, low, high)
            call owner%evaluate_field(data, data%field_id("U"), 1, [0.5_rk], result, success)
            call check("Nodal vectors interpolate before computing the magnitude", &
                success .and. all(result == [1.5_rk, 1.0_rk]) .and. data%field_unit(1) == "mm" .and. &
                data%value(1, 1, 0) == 5.0_rk .and. low == 2.0_rk .and. high == 5.0_rk)

            call data%add_field("U", "node", [1.0_rk, 2.0_rk])
            valid = .not. data%err%ok
            call data%update_field("U", [0.0_rk, 1.0_rk])
            valid = valid .and. .not. data%err%ok
            call data%add_field("bad", "node", [0.0_rk, ieee_value(0.0_rk, ieee_quiet_nan)])
            call check("Invalid field shape, duplicate name and nonfinite values are rejected atomically", &
                valid .and. .not. data%err%ok .and. data%field_count() == 1 .and. data%value(1, 1, 2) == 4.0_rk)

            call owner%analysis(history)
            call data%move_set("edges", history)
            call data%move_field("U", history)
            valid = data%set_count() == 0 .and. data%field_count() == 0
            call history%move_to(data)
            call data%rename_field("U", "deflection")
            call data%get_field("deflection", values)
            valid = valid .and. data%err%ok .and. allocated(values) .and. data%field_unit(1) == "mm"
            if (valid) valid = all(shape(values) == [2, 2])
            if (valid) valid = all(values(:, 2) == [4.0_rk, -2.0_rk])
            call data%remove_field("deflection")
            call check("Transfer preserves names, sides, units and arbitrary field components", valid .and. &
                data%err%ok .and. data%field_count() == 0 .and. history%rank() == 0 .and. data%set_side(1, 1) == 1)

            call data%add_field("stress", "cell", [3.0_rk])
            call data%update_field("stress", [7.0_rk])
            call owner%evaluate_field(data, 1, 1, [0.9_rk], result(:1), success)
            valid = success .and. result(1) == 7.0_rk
            call owner%evaluate_field(data, 1, 1, [1.1_rk], result(:1), success)
            call check("Cell data are constant only inside the reference element", valid .and. .not. success)
        end subroutine check_mesh_fields

        subroutine check_curve_fields(owner)
            type(curve), intent(in) :: owner
            type(curve) :: split
            type(analysis_data) :: data
            real(rk) :: result(1), sampled(3, 1)
            logical :: valid, success

            call owner%analysis(data)
            call data%add_field("T", "coefficient", [0.0_rk, 2.0_rk])
            call owner%evaluate_field(data, 1, 0.5_rk, result(:1), success)
            call check("Rational weights distinguish IGA coefficients from nodal values", success .and. &
                abs(result(1) - 1.5_rk) <= tolerance .and. data%entity_count("element") == 1)
            call owner%sample_field(data, 1, [3], sampled, success)
            call check("Sampling a result leaves the original geometry grid unchanged", success .and. &
                owner%sample_count() == 2 .and. maxval(abs(sampled(:, 1) - [0.0_rk, 1.5_rk, 2.0_rk])) <= tolerance)

            call split%define(knots_u = [2.0_rk, 2.0_rk, 2.5_rk, 2.5_rk, 3.0_rk, 3.0_rk], degree = 1, &
                points = reshape([0.0_rk, 1.0_rk, 1.0_rk, 2.0_rk], [4, 1]))
            call split%analysis(data)
            call data%add_field("jump", "element", [3.0_rk, -7.0_rk])
            call split%sample_field(data, 1, [3], sampled(:2, :), success, centers = .true.)
            call check("Cell centers use the active knot interval and ignore repeated spans", &
                success .and. all(sampled(:2, 1) == [3.0_rk, -7.0_rk]))
            call split%sample_field(data, 1, [3], sampled, success, centers = .true.)
            valid = .not. success
            call split%evaluate_field(data, 1, 1.5_rk, result(:1), success)
            call check("Invalid field grid size and points outside the active interval fail", valid .and. .not. success)
        end subroutine check_curve_fields

        subroutine check_joined_fields(joined)
            type(multipatch_surface), intent(out) :: joined
            type(surface) :: face
            type(mesh) :: joined_grid
            type(analysis_data) :: data
            integer, allocatable :: map(:), nodes(:), cells(:)
            real(rk) :: result(1)
            logical :: valid, success

            call face%rectangle([1.0_rk, 1.0_rk], [2, 2])
            call joined%add_patch(face)
            call face%transform(offset = [1.0_rk, 0.0_rk, 0.0_rk])
            call joined%add_patch(face)
            call joined%connect(1, "u_max", 2, "u_min", 0)
            call joined%analysis(data)
            valid = data%entity_count("coefficient") == 8 .and. data%global_id("coefficient", 2, 1) == 5
            call joined%analysis(data, shared = .true.)
            call check("Shared and local IGA numbering agree with the existing DOF map", valid .and. data%err%ok .and. &
                data%entity_count("coefficient") == 6 .and. data%global_id("coefficient", 2, 1) == 2)

            call data%add_set("seam", "coefficient", [2, 4])
            call data%add_field("x", "coefficient", [0, 1, 0, 1, 2, 2] * 1.0_rk)
            call joined%evaluate_field(data, 1, [0.25_rk, 0.5_rk], result(:1), success, patch = 2)
            call check("Multipatch IGA interpolation uses global coefficients without patch copies", &
                success .and. abs(result(1) - 1.25_rk) <= tolerance .and. data%set_id("seam") == 1)

            call data%add_field("jump", "element", [2.0_rk, -1.0_rk])
            call joined%evaluate_field(data, 2, [0.0_rk, 0.5_rk], result(:1), success, patch = 2)
            call check("Element results retain the side of a discontinuous field", success .and. &
                result(1) == -1.0_rk .and. data%global_id("element", 2, 1) == 2)

            call joined%sample(counts = [3, 3])
            call joined_grid%from_samples(joined, success, node_map = map, node_offsets = nodes, cell_offsets = cells)
            valid = success
            if (valid) valid = lbound(nodes, 1) == 1 .and. lbound(cells, 1) == 1
            if (valid) valid = all(nodes == [0, 9, 18]) .and. all(cells == [0, 4, 8]) .and. map(3) == map(10)
            call joined_grid%analysis(data)
            call check("Joined mesh exposes the numbering already used in its connectivity", &
                valid .and. data%entity_count("node") == 15 .and. data%entity_count("cell") == 8)

            call data%add_field("x", "node", joined_grid%points(:, 1))
            call joined_grid%evaluate_field(data, 1, 5, [0.5_rk, 0.5_rk], result(:1), success)
            call check("A linear field is exact on joined quads", success .and. abs(result(1) - 1.25_rk) <= tolerance)
        end subroutine check_joined_fields

        subroutine check_volume_fields(solid)
            type(volume), intent(out) :: solid
            type(analysis_data) :: data
            type(mesh) :: hex
            real(rk) :: result(1)
            logical :: valid, success

            call solid%box([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
            call solid%analysis(data)
            call data%add_field("z", "coefficient", [0, 0, 0, 0, 1, 1, 1, 1] * 1.0_rk)
            call solid%evaluate_field(data, 1, [0.1_rk, 0.2_rk, 0.3_rk], result(:1), success)
            valid = success .and. abs(result(1) - 0.3_rk) <= tolerance
            call hex%generate(solid, [2, 2, 2], success)
            call hex%analysis(data)
            call data%add_field("z", "node", hex%points(:, 3))
            call hex%evaluate_field(data, 1, 1, [0.1_rk, 0.2_rk, 0.3_rk], result(:1), success)
            call check("Hex and trilinear IGA fields reproduce the same coordinate", valid .and. success .and. &
                abs(result(1) - 0.3_rk) <= tolerance)
        end subroutine check_volume_fields

        subroutine check_time_series()
            type(analysis_data) :: source, dest
            real(rk) :: nan
            logical :: passed

            nan = ieee_value(0.0_rk, ieee_quiet_nan)
            call source%initialize(1, nodes = 2, cells = 1)
            call source%add_field("U", "node", reshape([3, -1, 4, 2] * 1.0_rk, [2, 2]), "mm")
            call source%add_field("k", "cell", [11.0_rk])
            call source%add_field("T", "cell", [7.0_rk])
            call source%append_step(nan)
            passed = .not. source%err%ok
            call source%append_step(1.0_rk, ["U", "U"])
            passed = passed .and. .not. source%err%ok
            call source%append_step(1.0_rk, ["U", "x"])
            call check("Invalid time and selection leave the series uninitialized", &
                passed .and. .not. source%err%ok .and. source%step_count() == 0 .and. .not. source%is_transient(1))

            call source%append_step(-2.0_rk, ["T", "U"], capacity = 3)
            call source%append_step(-0.5_rk)
            call source%update_field("U", reshape([-3, 5, -4, 8] * 1.0_rk, [2, 2]))
            call source%update_field("T", [13.0_rk])
            call source%update_field("k", [19.0_rk])
            call source%append_step(1.5_rk)
            call check("Irregular time lookup holds the previous step without extrapolation", &
                source%err%ok .and. source%step_count() == 3 .and. source%step_index(-2.0_rk) == 1 .and. &
                source%step_index(0.5_rk) == 2 .and. source%step_index(1.5_rk) == 3 .and. source%step_index(nan) == 0 &
                .and. source%step_index(2.0_rk) == 0 .and. source%step_index(-3.0_rk) == 0)

            call source%add_set("fixed", "node", [2])
            call check_frame_catalog(source)
            call check_playback(source, dest)
            call check_history(source)
            call check_live_transfer(source, dest)
        end subroutine check_time_series

        subroutine check_frame_catalog(source)
            type(analysis_data), intent(inout) :: source
            type(analysis_data) :: dest
            logical :: passed

            call source%snapshot(dest, fields = ["T", "U"])
            call check("Selective frames retain catalog order and omit unrelated arrays", dest%err%ok .and. &
                dest%field_count() == 2 .and. dest%field_id("U") == 1 .and. dest%field_id("T") == 2 .and. &
                dest%set_count() == 0 .and. dest%step_count() == 0 .and. dest%compatible(source))
            call dest%update_field("T", [36.0_rk])
            call dest%exchange_fields(source)
            passed = dest%err%has_error() .and. source%value(3, 1, 1) == 13.0_rk
            call dest%exchange_fields(source, subset = .true.)
            call check("Only the solver output columns move into a larger display catalog", passed .and. dest%err%ok .and. &
                source%value(3, 1, 1) == 36.0_rk .and. source%value(2, 1, 1) == 19.0_rk .and. dest%value(2, 1, 1) == 13.0_rk)
            call dest%exchange_fields(source, subset = .true.)
            call source%snapshot(dest, fields = [character(1) ::], include_sets = .true.)
            call check("An empty selection can take sets without results", dest%err%ok .and. dest%field_count() == 0 &
                .and. dest%set_member(1, 1) == 2 .and. dest%compatible(source))
            call source%snapshot(dest, fields = ["U", "U"])
            passed = dest%err%has_error() .and. dest%field_count() == 0
            call source%snapshot(dest, fields = ["?"])
            call check("Repeated and missing snapshot names fail before any copy", passed .and. dest%err%has_error() &
                .and. dest%rank() == 0 .and. source%step_count() == 3)
        end subroutine check_frame_catalog

        subroutine check_playback(source, dest)
            type(analysis_data), intent(inout) :: source
            type(analysis_data), intent(out) :: dest
            logical :: passed

            call source%read_step(dest, step = 1)
            call check("First seek populates a reusable frame without copying sets or history", &
                dest%err%ok .and. dest%set_count() == 0 .and. dest%step_count() == 0 .and. &
                dest%value(1, 1, 1) == 3.0_rk .and. dest%value(2, 1, 1) == 19.0_rk)
            call source%snapshot(dest)
            call check("A full current frame keeps named sets", dest%set_count() == 1 .and. dest%field_count() == 3)
            call source%read_step(dest, time = 0.5_rk, interpolate = .true.)
            call check("Interpolation precedes vector magnitude and preserves static fields", &
                dest%err%ok .and. dest%step_count() == 0 .and. dest%value(1, 1, 0) == 0.0_rk .and. &
                dest%value(1, 2, 2) == 5.0_rk .and. dest%value(2, 1, 1) == 19.0_rk .and. &
                dest%value(3, 1, 1) == 10.0_rk .and. source%value(3, 1, 1) == 13.0_rk)
            call source%exchange_fields(dest)
            call check("Swapping frame values preserves the original catalog and history", source%err%ok .and. &
                source%step_count() == 3 .and. dest%step_count() == 0 .and. source%value(3, 1, 1) == 10.0_rk .and. &
                dest%value(3, 1, 1) == 13.0_rk)
            call source%exchange_fields(dest)
            call source%read_step(dest, step = 2, time = 1.5_rk)
            passed = .not. dest%err%ok .and. dest%value(3, 1, 1) == 10.0_rk
            call source%read_step(dest, step = 4)
            passed = passed .and. .not. dest%err%ok .and. dest%value(3, 1, 1) == 10.0_rk
            call source%set_time(0.5_rk)
            call check("Rejected seeks are atomic and hold is the default", passed .and. source%err%ok .and. &
                source%value(1, 1, 1) == 3.0_rk .and. source%value(3, 1, 1) == 7.0_rk)
        end subroutine check_playback

        subroutine check_history(source)
            type(analysis_data), intent(inout) :: source
            type(diagnostic) :: issue
            real(rk), allocatable :: t(:), v(:), field(:, :)
            real(rk) :: a, b
            logical :: passed

            call source%append_step(1.5_rk)
            passed = .not. source%err%ok
            call source%append_step(2.0_rk, ["U"])
            passed = passed .and. .not. source%err%ok
            call source%append_step(2.0_rk, capacity = 4)
            passed = passed .and. .not. source%err%ok
            call source%remove_field("U")
            call check("Invalid changes cannot evict or partially replace recorded results", &
                passed .and. .not. source%err%ok .and. source%field_count() == 3 .and. source%step_time(1) == -2.0_rk)

            call source%remove_field("k")
            call source%rename_field("T", "temperature")
            call source%append_step(4.0_rk)
            call source%history("temperature", 1, t, v, err = issue)
            passed = issue%ok .and. size(t) == 3
            if (passed) passed = all(t == [-0.5_rk, 1.5_rk, 4.0_rk]) .and. all(v == [7.0_rk, 13.0_rk, 7.0_rk])
            call source%series_range(1, 0, a, b)
            call check("Rolling history follows catalog moves and bounds only retained values", &
                passed .and. abs(a - sqrt(5.0_rk)) <= tolerance .and. abs(b - sqrt(89.0_rk)) <= tolerance)
            call source%history("U", 1, t, v, component = 2, first = 2, last = 3)
            passed = size(v) == 2
            if (passed) passed = all(v == [-4.0_rk, 4.0_rk])
            call source%get_field("U", field, time = 0.5_rk, interpolate = .true., row = 2)
            if (source%err%ok) passed = passed .and. size(field, 1) == 1 .and. all(field(1, :) == [2.0_rk, 5.0_rk])
            call check("A paged history and a single-entity probe preserve component ordering", passed .and. source%err%ok)
        end subroutine check_history

        subroutine check_live_transfer(source, dest)
            type(analysis_data), intent(inout) :: source, dest
            logical :: passed

            call source%exchange_fields(dest)
            call check("An incompatible exchange leaves both frames intact", source%err%has_error() .and. &
                source%value(1, 2, 1) == -1.0_rk .and. dest%value(3, 1, 1) == 10.0_rk)
            call source%copy_fields(dest)
            passed = .not. source%err%ok .and. source%value(1, 2, 1) == -1.0_rk
            call source%snapshot(dest)
            call dest%update_field("temperature", [41.0_rk])
            call source%copy_fields(dest)
            passed = passed .and. source%err%ok .and. source%value(2, 1, 1) == 41.0_rk
            call source%select_step(2)
            call check("Live transfer validates the full layout and retains existing samples", &
                passed .and. source%err%ok .and. source%value(2, 1, 1) == 13.0_rk)
            call source%clear_steps()
            call source%append_step(-huge(1.0_rk))
            call source%update_field("temperature", [11.0_rk])
            call source%append_step(huge(1.0_rk))
            call source%set_time(0.0_rk, interpolate = .true.)
            call check("A restarted series permits large signed times without interval overflow", &
                source%err%ok .and. source%value(2, 1, 1) == 12.0_rk)
        end subroutine check_live_transfer

        subroutine check_rolling_series()
            integer, parameter :: rows = 4096, capacity = 5, frames = 65
            type(analysis_data) :: source, frame
            real(rk), allocatable :: values(:)
            integer :: i
            logical :: passed

            call source%initialize(1, nodes = rows)
            allocate(values(rows))
            values = [(real(i, rk), i = 1, rows)]
            call source%add_field("T", "node", values)
            call source%append_step(0.0_rk, capacity = capacity)
            passed = source%err%ok
            do i = 1, frames
                values = values + 1
                call source%update_field("T", values)
                passed = passed .and. source%err%ok
                call source%append_step(real(i, rk))
                passed = passed .and. source%err%ok .and. source%step_count() == min(i + 1, capacity)
            end do
            call check("Repeated ring wrap keeps only the configured recording window", passed .and. &
                source%step_time(1) == frames - capacity + 1 .and. source%step_time(capacity) == frames)
            call source%read_step(frame, step = 1)
            passed = frame%err%ok .and. frame%value(1, rows, 1) == rows + frames - capacity + 1
            call source%read_step(frame, time = frames - 0.5_rk, interpolate = .true.)
            call check("A reusable frame can seek from the oldest sample across the ring boundary", &
                passed .and. frame%err%ok .and. frame%value(1, rows, 1) == rows + frames - 0.5_rk .and. &
                source%value(1, rows, 1) == rows + frames)
        end subroutine check_rolling_series

        subroutine check_indexed_series(path)
            character(*), intent(in) :: path
            type(analysis_data) :: source, linked, frame
            type(diagnostic) :: issue
            integer :: unit
            integer(int64) :: pos, current_pos, guard
            integer(int64), parameter :: token = 123456_int64
            real(rk), allocatable :: times(:), v(:), field(:, :)
            real(rk) :: a, b
            logical :: passed

            call source%initialize(1, nodes = 2)
            call source%add_field("U", "node", reshape([1, 3, 0, 4] * 1.0_rk, [2, 2]))
            call source%append_step(1.0_rk, capacity = 2)
            call source%append_step(2.0_rk)
            call source%update_field("U", reshape([1, 0, 0, -6] * 1.0_rk, [2, 2]))
            call source%append_step(4.0_rk)
            open(newunit = unit, file = path, status = "replace", access = "stream", form = "unformatted")
            write(unit) token
            inquire(unit = unit, pos = pos)
            call source%write_steps(unit, issue)
            close(unit)
            call source%snapshot(linked)
            call linked%index_series(path, [2.0_rk, 4.0_rk], [1], pos, token)
            passed = issue%ok .and. linked%err%ok .and. linked%is_indexed()
            call linked%history("U", 2, times, v, err = issue)
            passed = passed .and. issue%ok .and. size(v) == 2
            if (passed) passed = all(v == [5.0_rk, 6.0_rk])
            call linked%series_range(1, 2, a, b, issue)
            call check("Indexed history and ranges read retained samples in chronological order", &
                passed .and. issue%ok .and. a == -6.0_rk .and. b == 4.0_rk)
            call linked%read_step(frame, time = 3.0_rk, interpolate = .true.)
            call linked%get_field("U", field, time = 3.0_rk, interpolate = .true., row = 2)
            passed = linked%err%ok .and. frame%err%ok .and. frame%value(1, 2, 2) == -1.0_rk
            if (passed) passed = all(field(1, :) == [1.5_rk, -1.0_rk])
            call linked%append_step(5.0_rk)
            passed = passed .and. .not. linked%err%ok
            call linked%relink(path, pos, token + 1)
            call linked%read_step(frame, step = 2)
            call check("Indexed probes agree with playback and stale streams cannot mutate the target", &
                passed .and. .not. frame%err%ok .and. frame%value(1, 2, 2) == -1.0_rk)
            open(newunit = unit, file = path, status = "old", access = "stream", form = "unformatted", action = "read")
            read(unit) guard
            call linked%relink(path, pos, guard)
            inquire(unit = unit, pos = current_pos)
            call check("Relinking preserves the open project stream position", linked%err%ok .and. current_pos == pos)
            close(unit)
            ! Keep a valid guard and first step, but interrupt the second payload.
            open(newunit = unit, file = path, status = "replace", access = "stream", form = "unformatted")
            write(unit) token, [1, 3, 0, 4, 1] * 1.0_rk
            close(unit)
            call linked%read_step(frame, time = 3.5_rk, interpolate = .true.)
            passed = frame%err%has_error() .and. frame%value(1, 2, 2) == -1.0_rk
            call linked%materialize(issue)
            passed = passed .and. issue%has_error() .and. linked%is_indexed()
            open(newunit = unit, file = path, status = "replace", access = "stream", form = "unformatted")
            write(unit) token
            call source%write_steps(unit, issue)
            close(unit)
            call linked%read_step(frame, step = 2)
            call check("An interrupted recording preserves the display and permits a retry after repair", &
                passed .and. issue%ok .and. frame%err%ok .and. frame%value(1, 2, 2) == -6.0_rk)
            call linked%materialize(issue)
            open(newunit = unit, file = path, status = "old", access = "stream", form = "unformatted")
            close(unit, status = "delete")
            call linked%select_step(1)
            call linked%append_step(5.0_rk)
            call check("Detached samples survive source removal and allow further recording", &
                issue%ok .and. linked%err%ok .and. .not. linked%is_indexed() .and. linked%step_count() == 3 .and. &
                linked%value(1, 2, 2) == 4.0_rk)
        end subroutine check_indexed_series

        subroutine check_iga_series(joined, solid)
            type(multipatch_surface), intent(in) :: joined
            type(volume), intent(in) :: solid
            type(analysis_data) :: source, frame
            real(rk) :: x(6, 1), z(12, 1)
            logical :: passed

            call joined%analysis(source, shared = .true.)
            call source%add_field("x", "coefficient", [0, 1, 0, 1, 2, 2] * 1.0_rk)
            call source%append_step(1.0_rk)
            call source%update_field("x", [0, 3, 0, 3, 6, 6] * 1.0_rk)
            call source%append_step(2.0_rk)
            call source%read_step(frame, time = 1.5_rk, interpolate = .true.)
            call joined%sample_field(frame, 1, [3, 2], x, passed, patch = 2)
            call check("Time interpolation and local basis tables reuse the shared multipatch DOFs", &
                passed .and. frame%err%ok .and. all(x(:, 1) == [2, 3, 4, 2, 3, 4] * 1.0_rk))
            call solid%analysis(source)
            call source%add_field("z", "coefficient", [0, 0, 0, 0, 1, 1, 1, 1] * 1.0_rk)
            call solid%sample_field(source, 1, [2, 2, 3], z, passed)
            call check("Axis-table sampling respects U-fastest order on volumes", passed .and. &
                all(z(:4, 1) == 0.0_rk) .and. all(z(5:8, 1) == 0.5_rk) .and. all(z(9:, 1) == 1.0_rk))
        end subroutine check_iga_series

        subroutine check(name, passed)
            character(*), intent(in) :: name
            logical, intent(in) :: passed

            call ut%test(ti)%check(name = name, group = "core_analysis", res = passed, expected = .true.)
            ti = ti + 1
        end subroutine check
    end subroutine run_analysis_tests
end module test_core_analysis
