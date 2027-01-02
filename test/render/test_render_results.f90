!> Scalar results on projected native mesh entities.
module test_render_results
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32
    use forcad_render, only: default_raster, raster_t => raster
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result

    implicit none(type, external)
    private
    public :: run_results_tests

    integer, parameter, public :: results_checks = 9
    character(*), parameter :: group = 'render_results'
    real(dp), parameter :: limits(2) = [0, 1]
    integer, parameter :: colors(3, 3) = reshape([0, 0, 255, 0, 255, 0, 255, 0, 0], [3, 3])
    integer(int32), parameter :: green = int(z'FF00FF00', int32), blue = int(z'FF0000FF', int32), red = int(z'FFFF0000', int32)

contains

    subroutine run_results_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        integer(int32) :: pixels(7)
        integer :: palette(3, 256)
        real(dp) :: points(3, 5), sample(2), depth, weights(5)
        logical :: ok, hit

        call default_raster%field_palette('viridis', palette, ok)
        ok = ok .and. all(palette >= 0 .and. palette <= 255) .and. any(palette(:, 1) /= palette(:, 256))
        call check_result(ut, ti, group, 'Named result palette uses valid distinct display colors', ok)
        call default_raster%field_palette('unknown', palette, ok)
        call check_result(ut, ti, group, 'Unknown result palette is rejected without substitution', .not. ok)

        call check_result_ranges(ut, ti)

        ! The middle stop is green. Blending endpoint colors would yield purple.
        sample = [3.5_dp, 3.5_dp]
        points(1, :) = [0, 7, 7, 0, 0]
        points(2, :) = [0, 0, 7, 7, 4]
        points(3, :) = [0, 1, 3, 0, 0]
        call buffer%initialize(7, 7, sample_count = 1)
        call buffer%field(points(:, :4), [-1, 2, 2, -1]*1.0_dp, limits, colors)
        call buffer%resolve_row(4, pixels)
        call default_raster%projected_face_hit(points(:, :4), sample, weights(:4), depth, hit)
        call check_result(ut, ti, group, 'Nodal values map after interpolation at the picked quad depth', &
            hit .and. abs(buffer%depth_at(sample(1), sample(2))-depth) < 1.0e-12_dp .and. &
            pixels(4) == green .and. pixels(2) == blue)
        points(3, :) = 4
        call buffer%field(points(:, :4), [-1.0_dp], limits, colors)
        call buffer%resolve_row(4, pixels)
        call check_result(ut, ti, group, 'Cell field is constant across the full native face', all(pixels == blue))

        points(1, 5) = 1
        points(3, :) = 5
        call buffer%field(points, points(1, :)/7, limits, colors)
        call buffer%resolve_row(4, pixels)
        call check_result(ut, ti, group, 'Section field interpolates on a nonquad polygon with depth', &
            pixels(4) == green .and. abs(buffer%depth_at(sample(1), sample(2))-5) < 1.0e-12_dp)

        points(2, :) = 3.5_dp
        points(3, :) = 6
        call buffer%field(points(:, :2), limits, limits, colors, width = 2.0_dp)
        call buffer%resolve_row(4, pixels)
        call check_result(ut, ti, group, 'Line field uses the same range and color scale as faces', &
            pixels(1) == blue .and. pixels(4) == green .and. pixels(7) == red)
    end subroutine run_results_tests

    subroutine check_result_ranges(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        real(dp) :: points(3, 4)
        real(dp), parameter :: largest = huge(1.0_dp)
        integer(int32) :: pixels(7), previous(7)

        points(1, :) = [0, 7, 7, 0]
        points(2, :) = [0, 0, 7, 7]
        points(3, :) = 1
        call buffer%initialize(7, 7, sample_count = 1)
        call buffer%field(points, [0.0_dp], [-largest, largest], colors)
        call buffer%resolve_row(4, pixels)
        call check_result(ut, ti, group, 'A signed range spanning both real extremes maps zero to the midpoint', &
            all(pixels == green))

        points(3, :) = 2
        call buffer%field(points, [3.0_dp], [3.0_dp, 3.0_dp], colors, rows = [4, 4])
        call buffer%resolve_row(4, previous)
        call check_result(ut, ti, group, 'Constant results use the middle color and respect the requested row band', &
            all(previous == green) .and. buffer%depth_at(3.5_dp, 3.5_dp) == 2 .and. buffer%depth_at(3.5_dp, 2.5_dp) == 1)

        points(3, :) = 3
        call buffer%field(points, [1.0_dp, 1.0_dp], limits, colors)
        call buffer%field(points, [0.0_dp], [1.0_dp, 0.0_dp], colors)
        call buffer%resolve_row(4, pixels)
        call check_result(ut, ti, group, 'Mismatched values and reversed limits preserve both color and pick depth', &
            all(pixels == previous) .and. buffer%depth_at(3.5_dp, 3.5_dp) == 2)
    end subroutine check_result_ranges
end module test_render_results
