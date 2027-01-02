module test_render_fixtures
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: diagnostic
    use forcad_render, only: scene, render_quad, image, render_context, texture
    use forunittest, only: unit_tests

    implicit none(type, external)
    private
    public :: check_result, make_square_scene, finish_image

    ! Tensor-product sample order differs from the perimeter order used by render_quad.
    real(dp), parameter, public :: unit_grid(3, 4) = reshape( &
        real([0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0], dp), [3, 4])

contains

    subroutine check_result(ut, ti, group, name, passed)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: group, name
        logical, intent(in) :: passed

        call ut%test(ti)%check(name = name, group = group, res = passed, expected = .true.)
        ti = ti + 1
    end subroutine check_result

    subroutine make_square_scene(model)
        type(scene), intent(out) :: model
        type(render_quad), allocatable :: faces(:)
        logical :: ready

        allocate(faces(1))
        faces(1)%object = 1
        faces(1)%cell = 1
        faces(1)%face = 1
        faces(1)%xyz = reshape(real([-1, -1, 0, 1, -1, 0, 1, 1, 0, -1, 1, 0], dp), [3, 4])
        call model%build(faces, ready)
        if (.not. ready) error stop 'Cannot build square scene fixture'
    end subroutine make_square_scene

    subroutine finish_image(output, light, packet, threads, images)
        type(image), intent(inout) :: output
        type(render_context), intent(in) :: light
        integer, intent(in) :: packet, threads
        type(texture), intent(in), optional :: images(:)
        type(diagnostic) :: issue

        ! Stop if a broken fixture would otherwise retry the same packet forever.
        do while (.not. output%finished)
            call output%advance(light, images, packet, threads, 0.0_dp, issue)
            if (issue%has_error()) error stop 'Cannot complete test image'
        end do
    end subroutine finish_image

end module test_render_fixtures
