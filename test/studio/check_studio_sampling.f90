module forcad_test_studio_sampling
    use forunittest, only: unit_tests
    use, intrinsic :: iso_c_binding, only: dp => c_double
    use studio_commands, only: quality_fast,quality_balanced,quality_fine,quality_presentation
    use studio_display_sampling_policy, only: display_sampling_error, display_sample_counts
    use studio_viewport_camera, only: viewport_axis_drag
    use studio_viewport_face_pull, only: face_pull_corner_ids
    implicit none
    private
    public :: run_studio_sampling_tests

contains

    subroutine run_studio_sampling_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: n = 17
        real(dp) :: points(3, n), error(3), u, saddle(3, 4)
        integer :: i, base(3), near(3), far(3), levels(3,4)
        real(dp) :: distance
        logical :: valid

        call check_points_only_sampling(ut,ti)
        base = [n, 1, 1]
        do i = 1, n
            u = real(i-1, dp)/real(n-1, dp)
            points(:, i) = [u*u, 2*u*u, -u*u]
        end do
        error = display_sampling_error(points, base, 1)
        call ut%test(ti)%check(name="Nonuniform straight curve needs no extra samples", group="studio_sampling", &
            res=error, expected=[0.0_dp, 0.0_dp, 0.0_dp], tol=1.0e-12_dp)
        ti = ti + 1
        call ut%test(ti)%check(name="Zoom preserves straight sample counts", group="studio_sampling", &
            res=display_sample_counts(base, 1, error, 10000.0_dp), expected=base)
        ti = ti + 1
        do i = 1, n
            u = 2*acos(-1.0_dp)*real(i-1, dp)/real(n-1, dp)
            points(:, i) = [cos(u), sin(u), 0.0_dp]
        end do
        error = display_sampling_error(points, base, 1)
        near = display_sample_counts(base, 1, error, 500.0_dp)
        far = display_sample_counts(base, 1, error, 10.0_dp)
        call ut%test(ti)%check(name="Distant circle uses the base sampling", group="studio_sampling", &
            res=far, expected=base)
        ti = ti + 1
        call ut%test(ti)%check(name="Zoom refines the curved direction", group="studio_sampling", &
            res=near(1) > far(1), expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Refined samples include the original intervals", group="studio_sampling", &
            res=mod(near(1)-1, base(1)-1), expected=0)
        ti = ti + 1
        call ut%test(ti)%check(name="Scrolling within the hysteresis band retains detail", group="studio_sampling", &
            res=display_sample_counts(base, 1, error, 0.40_dp/error(1), previous=[33, 1, 1]), expected=[33, 1, 1])
        ti = ti + 1
        near = display_sample_counts(base, 1, error, 1.0e8_dp, max_points=64)
        call ut%test(ti)%check(name="Zoom respects the requested display budget", group="studio_sampling", &
            res=near(1) > n .and. near(1) <= 64, expected=.true.)
        ti = ti + 1
        do i = quality_fast, quality_presentation
            levels(:,i) = display_sample_counts(base, 1, error, 0.6_dp/error(1), quality=i)
        end do
        call ut%test(ti)%check(name="Fast uses the original curve samples", group="studio_sampling", &
            res=levels(:,quality_fast), expected=base)
        ti = ti + 1
        call ut%test(ti)%check(name="Each quality level adds visible curve detail", group="studio_sampling", &
            res=all(levels(1,2:)>levels(1,:3)), expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Balanced preserves the default display tolerance", group="studio_sampling", &
            res=levels(:,quality_balanced), expected=display_sample_counts(base, 1, error, 0.6_dp/error(1)))
        ti = ti + 1
        near = display_sample_counts(base, 1, error, 1.0e8_dp, max_points=64, quality=quality_presentation)
        call ut%test(ti)%check(name="Presentation respects the display budget", group="studio_sampling", &
            res=near(1)<=64, expected=.true.)
        ti = ti + 1
        base = [2, 2, 1]
        saddle = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], [3, 4])
        error = display_sampling_error(saddle, base, 2)
        near = display_sample_counts(base, 2, error, 400.0_dp)
        call ut%test(ti)%check(name="A twisted quad refines both surface directions", group="studio_sampling", &
            res=all(near(:2) > 2) .and. near(3) == 1, expected=.true.)
        ti = ti + 1

        call viewport_axis_drag([20.0_dp, 15.0_dp], [0.5_dp, 0.0_dp], 40.0_dp, distance, valid)
        call ut%test(ti)%check(name="An oblique drag ignores motion across the axis", group="studio_sampling", &
            res=valid.and.abs(distance-1.0_dp)<1.0e-12_dp, expected=.true.)
        ti = ti + 1
        call viewport_axis_drag([-20.0_dp, 0.0_dp], [0.5_dp, 0.0_dp], 80.0_dp, distance, valid)
        call ut%test(ti)%check(name="Axis drag preserves sign and accounts for zoom", group="studio_sampling", &
            res=valid.and.abs(distance+0.5_dp)<1.0e-12_dp, expected=.true.)
        ti = ti + 1
        call viewport_axis_drag([20.0_dp, 0.0_dp], [0.01_dp, 0.0_dp], 40.0_dp, distance, valid)
        call ut%test(ti)%check(name="Axis drag declines a nearly end-on axis", group="studio_sampling", &
            res=.not.valid, expected=.true.)
        ti = ti + 1

        call ut%test(ti)%check(name="Face pull corners follow the U max tensor boundary", group="studio_sampling", &
            res=face_pull_corner_ids([2, 3, 4], 2), expected=[2, 6, 24, 20])
        ti = ti + 1
        call ut%test(ti)%check(name="Face pull corners follow the V min tensor boundary", group="studio_sampling", &
            res=face_pull_corner_ids([2, 3, 4], 3), expected=[1, 19, 20, 2])
        ti = ti + 1
        call ut%test(ti)%check(name="Face pull rejects missing volume samples", group="studio_sampling", &
            res=face_pull_corner_ids([2, 3, 1], 6), expected=[0, 0, 0, 0])
        ti = ti + 1
    end subroutine run_studio_sampling_tests

    subroutine check_points_only_sampling(ut,ti)
        use forcad, only: rk,nurbs_curve,nurbs_surface,nurbs_volume,hexahedron_Xc
        use forcad_utils, only: tetragon_Xc
        use studio_forcad_patch_data, only: sample_patch_geometry
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        logical :: curve_ok,surface_ok,volume_ok

        call curve%set(degree=1,nc=2,Xc=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
        call surface%set(degree=[1,1],nc=[2,2],Xc=tetragon_Xc([1.0_rk,2.0_rk],[2,2]))
        call volume%set(degree=[1,1,1],nc=[2,2,2],Xc=hexahedron_Xc([1.0_rk,2.0_rk,3.0_rk],[2,2,2]))
        curve_ok=matches(curve,5,2)
        surface_ok=matches(surface,20,4)
        volume_ok=matches(volume,60,8)
        call ut%test(ti)%check(name="Points-only sampling matches sampling with controls for every patch rank", &
            group="studio_sampling",res=curve_ok.and.surface_ok.and.volume_ok,expected=.true.)
        ti=ti+1
    contains
        logical function matches(geometry,samples,control_count)
            class(*),intent(inout) :: geometry
            integer,intent(in) :: samples,control_count
            real(rk),allocatable :: points(:,:),reference(:,:),controls(:,:)

            matches=.false.
            if (.not.sample_patch_geometry(geometry,[5,4,3],reference,controls)) return
            if (.not.sample_patch_geometry(geometry,[5,4,3],points)) return
            if (size(points,1)/=samples.or.size(controls,1)/=control_count) return
            if (any(shape(points)/=shape(reference))) return
            matches=all(points==reference)
        end function matches
    end subroutine check_points_only_sampling

end module forcad_test_studio_sampling
