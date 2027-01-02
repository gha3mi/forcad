module test_render_fields
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32
    use forcad_core, only: rk, field_input, scalar_field, diagnostic
    use forcad_render, only: default_mapping, texture_t => texture
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result

    implicit none(type, external)
    private
    public :: run_fields_tests

    integer, parameter, public :: fields_checks = 27
    character(*), parameter :: group = 'render_fields'
    type(texture_t), parameter :: field_texture = texture_t()
    ! Only the stateless name, reference and rewrite bindings are used here.
    type(scalar_field), protected :: field

contains

    subroutine run_fields_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_field_sampling(ut, ti)
        call check_field_dependencies(ut, ti)
        call check_volume_fields(ut, ti)
    end subroutine run_fields_tests

    subroutine check_field_sampling(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer(int32), parameter :: low = int(z'898989', int32), high = int(z'e1e1e1', int32), mid = int(z'bcbcbc', int32)
        integer(int32) :: pixels(2, 2), tile(8, 4), other(8, 4), wide(1025, 1)
        type(diagnostic) :: issue
        character(:), allocatable :: error
        logical :: ok

        call field_texture%sample_field('1 / (u - 0.75)', pixels, error, issue)
        call check_result(ut, ti, group, 'First invalid texel precedes a later division error', &
            issue%get_code() == 1619 .and. index(error, 'intensity') > 0)

        call field_texture%sample_field('U', pixels, error, issue)
        call check_result(ut, ti, group, 'U samples linear intensities at texel centers in every row', &
            len(error) == 0 .and. issue%ok .and. all(pixels(1, :) == low) .and. all(pixels(2, :) == high))

        call field_texture%sample_field('v', pixels, error)
        call check_result(ut, ti, group, 'The first image row samples high V', &
            len(error) == 0 .and. all(pixels(:, 1) == high) .and. all(pixels(:, 2) == low))

        call field_texture%sample_field('mix(1 cm * u, 10 mm * v, 0.5) / 10 mm', pixels, error)
        call check_result(ut, ti, group, 'Mix interpolates compatible quantities before conversion to sRGB', &
            len(error) == 0 .and. all(pixels == reshape([mid, high, low, mid], [2, 2])))

        call field_texture%sample_field('frac(2*u-1)', tile, error)
        ok = len(error) == 0 .and. all(tile(1:4, :) == tile(5:8, :)) .and. tile(1, 1) < tile(4, 1)
        call check_result(ut, ti, group, 'Negative tile coordinates repeat in the positive direction', ok)

        call field_texture%sample_field('noise(5*u, 2*v-1)', tile, error)
        ok = len(error) == 0 .and. minval(tile) < maxval(tile) .and. minval(tile) >= 0 .and. maxval(tile) <= 16777215
        call field_texture%sample_field('NOISE(5*U, 2*V-1)', other, error)
        call check_result(ut, ti, group, 'Smooth field noise is reproducible and independent of case', &
            ok .and. len(error) == 0 .and. all(tile == other))

        call field_texture%sample_field('sin(90 deg) / 2', tile, error)
        call check_result(ut, ti, group, 'A constant field uses the same angle units as design expressions', &
            len(error) == 0 .and. all(tile == mid))

        call field_texture%sample_field('private_name + u', pixels, error, issue)
        call check_result(ut, ti, group, 'Unknown field names fail without disclosing the source', &
            len(error) > 0 .and. issue%get_code() == 1608 .and. index(issue%get_message(), 'private_name') == 0)

        call field_texture%sample_field('frac(u*1 mm)', pixels, error, issue)
        ok = issue%get_code() == 1614
        call field_texture%sample_field('noise(1 mm,1 mm)', pixels, error, issue)
        ok = ok .and. issue%get_code() == 1614
        call field_texture%sample_field('u*1 cm', pixels, error, issue)
        call check_result(ut, ti, group, 'Coordinates and the final intensity must be dimensionless', &
            ok .and. issue%get_code() == 1614 .and. issue%get_location() == 'sample_field')

        call field_texture%sample_field('mix(u,v)', pixels, error, issue)
        ok = issue%get_code() == 1606
        call field_texture%sample_field('mix(u,v,1.1)', pixels, error, issue)
        call check_result(ut, ti, group, 'Mix requires a third argument in the unit interval', &
            ok .and. issue%get_code() == 1619)

        call field_texture%sample_field('u+v', pixels, error, issue)
        ok = issue%get_code() == 1619 .and. issue%get_category() == 'design'
        call field_texture%sample_field('-u', pixels, error, issue)
        call check_result(ut, ti, group, 'Out-of-range intensities fail instead of clipping', &
            ok .and. issue%get_code() == 1619 .and. len_trim(issue%get_suggestion()) > 0)

        call field_texture%sample_field('0 / (0.75-u)', pixels, error, issue)
        call check_result(ut, ti, group, 'Division by zero after the first texel reports arithmetic error', &
            len(error) > 0 .and. issue%get_code() == 1615)

        call field_texture%sample_field(repeat(' ', 256)//'u', pixels, error, issue)
        call check_result(ut, ti, group, 'Field source length is bounded before parsing', &
            issue%get_code() == 1602)

        call field_texture%sample_field('u', wide, error, issue)
        ok = issue%get_code() == 1619
        call field_texture%sample_field('u', wide(:0, :), error, issue)
        call check_result(ut, ti, group, 'An empty or oversized field is rejected', &
            ok .and. issue%get_code() == 1619)

    end subroutine check_field_sampling

    subroutine check_field_dependencies(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer(int32) :: tile(8, 4), other(8, 4)
        type(field_input) :: inputs(3), missing(1)
        type(diagnostic) :: issue
        integer, allocatable :: used(:)
        character(:), allocatable :: error, text
        logical :: ok

        inputs(1) = field_input('Mix', 0.25_rk)
        inputs(2) = field_input('Unused', 123.0_rk)
        inputs(3) = field_input('Pitch', 2.0_rk)
        call field_texture%sample_field('mix(frac(PITCH * u), v, (Mix + mix) / 2)', tile, error, inputs = inputs, used = used)
        ok = len(error) == 0 .and. allocated(used)
        if (ok) ok = size(used) == 2
        if (ok) ok = all(used == [3, 1])
        call field_texture%sample_field('mix(frac(2*u), v, 0.25)', other, error)
        call check_result(ut, ti, group, 'Named inputs match literals and preserve dependency order', &
            ok .and. len(error) == 0 .and. all(tile == other))

        call field_texture%sample_field('Mix', tile, error, inputs = inputs, used = used)
        ok = len(error) == 0 .and. all(tile == int(z'898989', int32))
        if (ok) ok = size(used) == 1 .and. all(used == 1)
        call field_texture%sample_field('u + v * 0', tile, error, used = used)
        call check_result(ut, ti, group, 'Constants sample once and coordinate fields report no links', &
            ok .and. len(error) == 0 .and. size(used) == 0)

        call field_texture%sample_field('u', tile, error, issue, missing)
        ok = issue%get_code() == 1620 .and. field%is_valid_name('U1') .and. .not. field%is_valid_name('not a name')
        missing(1)%name = 'U'
        call field_texture%sample_field('u', tile, error, issue, missing)
        call check_result(ut, ti, group, 'Field inputs need names distinct from coordinates and pi', &
            ok .and. issue%get_code() == 1620 .and. .not. field%is_valid_name('v') .and. .not. field%is_valid_name('PI'))

        inputs(2)%name = 'mix'
        call field_texture%sample_field('Mix', tile, error, issue, inputs)
        call check_result(ut, ti, group, 'Input names are unique regardless of case', &
            issue%get_code() == 1620 .and. issue%get_category() == 'design')

        inputs(2) = field_input('Invalid', ieee_value(0.0_rk, ieee_quiet_nan))
        call field_texture%sample_field('Invalid', tile, error, issue, inputs, used)
        call check_result(ut, ti, group, 'Nonfinite inputs fail before sampling or recording dependencies', &
            issue%get_code() == 1619 .and. .not. allocated(used))

        inputs(2) = field_input('mm', 0.5_rk)

        inputs(3)%value = -0.5_rk
        call field_texture%sample_field('mm - Pitch * u', tile, error, inputs = inputs)
        ok = len(error) == 0
        call field%rewrite('mm - Pitch * u', inputs, [character(8) :: '(0.25)', '(0.5)', '(-5e-1)'], text, error)
        ok = ok .and. len(error) == 0 .and. text == '(0.5) - (-5e-1) * u'
        call field_texture%sample_field(text, other, error)
        call check_result(ut, ti, group, 'Frozen inputs reproduce the tile without the source design', &
            ok .and. len(error) == 0 .and. all(tile == other))

    end subroutine check_field_dependencies

    subroutine check_volume_fields(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer(int32) :: atlas(24, 4), other(24, 4), corners(12, 2), colors(0:7)
        type(field_input) :: inputs(2)
        type(diagnostic) :: issue
        integer, allocatable :: used(:)
        character(:), allocatable :: error, text
        integer :: i
        logical :: ok

        colors = [(default_mapping%grayscale(real(i, dp)/8), i = 0, 7)]
        call field_texture%sample_field('(u+2*v+4*w)/8', corners, error, volume = .true.)
        ok = len(error) == 0
        if (ok) ok = all(corners(1:12, 1) == colors([4, 6, 5, 7, 1, 5, 3, 7, 2, 3, 6, 7]))
        if (ok) ok = all(corners(1:12, 2) == colors([0, 2, 1, 3, 0, 4, 2, 6, 0, 1, 4, 5]))
        call check_result(ut, ti, group, 'UVW faces use ordered VW, WU and UV axes with exact endpoints', ok)

        call field_texture%sample_field('(u+2*v+4*w)/8', atlas, error, volume = .true.)
        ok = len(error) == 0
        if (ok) ok = all(atlas(4, 4:1:-1) == atlas(13:16, 4)) .and. all(atlas(12, 4:1:-1) == atlas(21:24, 4)) .and. &
            all(atlas(20, 4:1:-1) == atlas(5:8, 4))
        call check_result(ut, ti, group, 'Volume edges match across reversed image directions', ok)

        inputs(1) = field_input('W', 0.25_rk)
        call field_texture%sample_field('w', atlas, error, inputs = inputs(:1))
        ok = len(error) == 0 .and. field%is_valid_name('w') .and. .not. field%is_valid_name('W', volume = .true.)
        if (ok) ok = all(atlas == colors(2))
        call field_texture%sample_field('W', atlas, error, issue, inputs(:1), volume = .true.)
        call check_result(ut, ti, group, 'W is allowed in 2D and reserved in UVW fields', &
            ok .and. issue%get_code() == 1620)

        inputs(1) = field_input('Other', 0.0_rk)
        inputs(2) = field_input('Bands', 2.0_rk)
        call field%references('frac(Bands*w)', inputs, used, error, volume = .true.)
        ok = len(error) == 0
        if (ok) ok = size(used) == 1 .and. all(used == 2)
        call field_texture%sample_field('frac(Bands*w)', atlas, error, inputs = inputs, used = used, volume = .true.)
        ok = ok .and. len(error) == 0
        if (ok) ok = size(used) == 1 .and. all(used == 2)
        call field%rewrite('frac(Bands*w)', inputs, ['(0)', '(2)'], text, error, volume = .true.)
        ok = ok .and. len(error) == 0 .and. text == 'frac((2)*w)'
        call field_texture%sample_field(text, other, error, volume = .true.)
        ok = ok .and. len(error) == 0
        if (ok) ok = all(atlas == other)
        call field%rewrite('Bands*w', inputs(2:), ['W'], text, error, issue, volume = .true.)
        call check_result(ut, ti, group, 'UVW links freeze as numbers and cannot be renamed to W', &
            ok .and. issue%get_code() == 1620)

        call field_texture%sample_field('w', atlas, error, volume = .true.)
        ok = len(error) == 0
        if (ok) ok = all(atlas(1:4, :) == atlas(5:8, :)) .and. all(atlas(9:12, :) == atlas(13:16, :)) .and. &
            all(atlas(17:20, :) == 0) .and. all(atlas(21:24, :) == 16777215) .and. atlas(1, 2) > atlas(1, 3)
        call field_texture%sample_field('0.25', other, error, volume = .true.)
        call check_result(ut, ti, group, 'Single-axis and constant fields span all six faces', &
            ok .and. len(error) == 0 .and. all(other == colors(2)))

        call field_texture%sample_field('1', atlas(:18, :3), error, issue, volume = .true.)
        ok = issue%get_code() == 1619
        call field_texture%sample_field('1', atlas(:6, :1), error, issue, volume = .true.)
        ok = ok .and. issue%get_code() == 1619
        call field_texture%sample_field('1', atlas(:20, :), error, issue, volume = .true.)
        call check_result(ut, ti, group, 'UVW requires six square power-of-two faces at least 2 by 2', &
            ok .and. issue%get_code() == 1619)

        call field_texture%sample_field('0/(1-u)', atlas, error, issue, used = used, volume = .true.)
        call check_result(ut, ti, group, 'Invalid UVW boundaries preserve field dependencies', &
            issue%get_code() == 1615 .and. .not. allocated(used))
    end subroutine check_volume_fields

end module test_render_fields
