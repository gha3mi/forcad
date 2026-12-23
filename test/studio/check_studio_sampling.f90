module forcad_test_studio_sampling
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_display_sampling_policy, only: refinement_point_limit
    use studio_viewport_camera, only: viewport_thread_count
    use studio_display_refinement, only: reuse_samples
    use studio_display_cache, only: display_cache_entry
    use, intrinsic :: iso_c_binding, only: dp => c_double
    use studio_commands, only: quality_fast,quality_balanced,quality_fine,quality_presentation,quality_custom
    use studio_display_sampling_policy, only: display_sampling_error, display_sample_counts, quality_settings_t, quality_settings
    implicit none
    private
    public :: run_studio_sampling_tests

contains

    subroutine run_studio_sampling_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(quality_settings_t) :: custom
        type(display_cache_entry) :: entry
        logical :: reused
        integer, parameter :: n = 17, face_points(3)=[27,15,45]
        real(dp) :: points(3, n), error(3), u, saddle(3, 4)
        integer :: i, j, base(3), near(3), far(3), levels(3,4)

        entry%counts=[5,9,3]
        do i=1,6
            allocate(entry%grids(i)%points(3,face_points((i+1)/2)))
            entry%grids(i)%points=spread([(real(j,dp),j=1,size(entry%grids(i)%points,2))],1,3)
        end do
        reused=reuse_samples(entry,3,[4,5,3])
        call ut%test(ti)%check(name="Non-nested view changes retain the old grid until resampled", group="studio_sampling", &
            res=.not.reused.and.all(entry%counts==[5,9,3]),expected=.true.)
        ti=ti+1
        reused=reuse_samples(entry,3,[3,5,3])
        if(reused)then
            reused=all(entry%grids(1)%points(1,:)==[1,3,5,7,9,10,12,14,16,18,19,21,23,25,27]).and. &
                all(entry%grids(4)%points(1,:)==[1,2,3,7,8,9,13,14,15]).and. &
                all(entry%grids(6)%points(1,:)==[1,3,5,11,13,15,21,23,25,31,33,35,41,43,45])
        end if
        call ut%test(ti)%check(name="Nested zoom levels reuse native samples on all volume axes",group="studio_sampling", &
            res=reused,expected=.true.)
        ti=ti+1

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
        custom = quality_settings(quality_presentation)
        near = display_sample_counts(base, 1, error, 0.6_dp/error(1), quality=quality_custom, custom=custom)
        call ut%test(ti)%check(name="Custom tolerance matches Presentation at the same target", group="studio_sampling", &
            res=near, expected=levels(:,quality_presentation))
        ti = ti + 1
        near = display_sample_counts(base, 1, error, 1.0e8_dp, max_points=4096, quality=quality_custom, custom=custom)
        call ut%test(ti)%check(name="An enlarged display budget refines a close curve beyond 1025 samples", group="studio_sampling", &
            res=near(1)>1025.and.near(1)<=4096.and.mod(near(1)-1,n-1)==0, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Only active work needs scratch storage in a large assembly", &
            group="studio_sampling", res=refinement_point_limit([1024,512],4,328_int64*1024)==1024.and. &
            refinement_point_limit([1536,832],4000,4_int64*1024**3)>=32768.and. &
            refinement_point_limit([640,480],1,256_int64*1024**2)==640*480, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Thread teams scale down to the available work", group="studio_sampling", &
            res=viewport_thread_count(63,64)==1.and.viewport_thread_count(65,64)<=2, expected=.true.)
        ti = ti + 1
        custom%adaptive = .false.
        near = display_sample_counts(base, 1, error, 1.0e8_dp, previous=near, quality=quality_custom, custom=custom)
        call ut%test(ti)%check(name="Disabling adaptive refinement restores the base sampling", group="studio_sampling", &
            res=near, expected=base)
        ti = ti + 1
        base = [2, 2, 1]
        saddle = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], [3, 4])
        error = display_sampling_error(saddle, base, 2)
        near = display_sample_counts(base, 2, error, 400.0_dp)
        call ut%test(ti)%check(name="A twisted quad refines both surface directions", group="studio_sampling", &
            res=all(near(:2) > 2) .and. near(3) == 1, expected=.true.)
        ti = ti + 1
    end subroutine run_studio_sampling_tests

end module forcad_test_studio_sampling
