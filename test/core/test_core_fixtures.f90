! Each column describes one degree-two spline space on six controls.
module test_core_fixtures
    use forcad_core, only: rk
    implicit none(type, external)
    private
    public :: nfamily, family_name, knot_family, quarter_turn, affine_points

    character(len=32), parameter :: family_name(*) = [character(len=32) :: &
        "uniform unclamped",&
        "nonuniform unclamped A",&
        "uniform clamped",&
        "nonuniform clamped",&
        "uniform left clamped",&
        "uniform right clamped",&
        "nonuniform left clamped",&
        "nonuniform right clamped",&
        "uniform partially clamped",&
        "nonuniform partially clamped",&
        "nonuniform unclamped B"]
    integer, parameter :: nfamily = size(family_name)
    real(rk), parameter :: knot_family(9,nfamily) = reshape([&
        0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk,&
        -1.4_rk, 0.0_rk, 0.3_rk, 1.1_rk, 2.6_rk, 3.0_rk, 4.4_rk, 4.7_rk, 5.5_rk,&
        0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 4.0_rk, 4.0_rk,&
        0.0_rk, 0.0_rk, 0.0_rk, 0.4_rk, 1.3_rk, 1.7_rk, 2.5_rk, 2.5_rk, 2.5_rk,&
        0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk,&
        -2.0_rk,-1.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 4.0_rk, 4.0_rk,&
        0.0_rk, 0.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 4.1_rk, 5.0_rk,&
        -2.0_rk,-1.0_rk, 0.0_rk, 0.2_rk, 1.4_rk, 2.0_rk, 3.5_rk, 3.5_rk, 3.5_rk,&
        0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk, 6.0_rk,&
        0.0_rk, 0.0_rk, 0.4_rk, 1.3_rk, 1.7_rk, 2.5_rk, 3.1_rk, 3.1_rk, 4.4_rk,&
        0.0_rk, 0.2_rk, 0.7_rk, 1.6_rk, 2.2_rk, 3.8_rk, 4.0_rk, 5.2_rk, 6.1_rk],&
        [9,nfamily])
contains

    ! Exact right-handed quarter turns give an independent reference for the
    ! angle-based transform of either a control net or its sampled points.
    pure function quarter_turn(points, axis) result(rotated)
        real(rk), intent(in) :: points(:, :)
        integer, intent(in) :: axis
        real(rk) :: rotated(size(points, 1), 3)

        rotated = points
        select case (axis)
        case (1)
            rotated(:, 2) = -points(:, 3)
            rotated(:, 3) =  points(:, 2)
        case (2)
            rotated(:, 1) =  points(:, 3)
            rotated(:, 3) = -points(:, 1)
        case default  ! Z
            rotated(:, 1) = -points(:, 2)
            rotated(:, 2) =  points(:, 1)
        end select
    end function quarter_turn

    ! Use the analytical map independently of the public transform routines.
    pure function affine_points(points, linear, offset, pivot) result(mapped)
        real(rk), intent(in) :: points(:, :), linear(:, :), offset(:), pivot(:)
        real(rk) :: mapped(size(points, 1), size(points, 2))
        integer :: i

        do i = 1, size(points, 1)
            mapped(i, :) = pivot + matmul(linear, points(i, :) - pivot) + offset
        end do
    end function affine_points

end module test_core_fixtures
