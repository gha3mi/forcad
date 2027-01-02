module test_studio_sampling
    use test_studio_checks, only: require_result, setup_failed
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_sampling_policy, only: refinement_point_limit, display_sampling_error, display_sample_counts, &
        quality_settings_t
    use forcad_studio_viewport_camera, only: viewport_thread_count
    use forcad_studio_refinement, only: reuse_samples,reusable_face_pair
    use forcad_studio_display_cache, only: display_cache_entry
    use, intrinsic :: iso_c_binding, only: dp => c_double

    implicit none(type, external)
    private
    integer, parameter, public :: sampling_checks = 39
    character(*), parameter :: check_group = 'studio_sampling'
    public :: run_sampling_tests

contains

    subroutine run_sampling_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(quality_settings_t) :: custom
        type(display_cache_entry) :: entry
        logical :: reused
        integer, parameter :: n = 17, face_points(3)=[27,15,45]
        real(dp) :: points(3, n), error(3), u, saddle(3, 4)
        integer :: i, j, base(3), near(3), far(3)

        call check_resident_samples(ut,ti)

        entry%counts=[5,9,3]
        do i=1,6
            allocate(entry%grids(i)%points(3,face_points(shiftr(i+1,1))))
            entry%grids(i)%points=spread([(real(j,dp),j=1,size(entry%grids(i)%points,2))],1,3)
        end do
        call ut%test(ti)%check(name="Anisotropic refinement preserves only faces normal to its axis", &
            group="studio_sampling",res=[reusable_face_pair(entry,[9,9,3]),reusable_face_pair(entry,[5,17,3]), &
            reusable_face_pair(entry,[5,9,5]),reusable_face_pair(entry,[9,17,3])],expected=[1,2,3,0])
        ti=ti+1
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
            res=display_sample_counts(base, 1, error, 0.28_dp/error(1), previous=[33, 1, 1]), expected=[33, 1, 1])
        ti = ti + 1
        near = display_sample_counts(base, 1, error, 1.0e8_dp, max_points=64)
        call ut%test(ti)%check(name="Zoom respects the requested display budget", group="studio_sampling", &
            res=near(1) > n .and. near(1) <= 64, expected=.true.)
        ti = ti + 1
        far = display_sample_counts(base, 1, error, 0.6_dp/error(1))
        call ut%test(ti)%check(name="Omitted settings use the same numeric defaults as Studio", group="studio_sampling", &
            res=display_sample_counts(base, 1, error, 0.6_dp/error(1), quality=custom), expected=far)
        ti = ti + 1
        custom%tolerance=0.02_dp
        near = display_sample_counts(base, 1, error, 0.6_dp/error(1), quality=custom)
        call ut%test(ti)%check(name="A smaller error target adds samples", group="studio_sampling", &
            res=near(1)>far(1), expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Fixed quality ignores frame time", group="studio_sampling", &
            res=custom%next_scale(1.0_dp,80.0_dp)==1.0_dp, expected=.true.)
        ti = ti + 1
        custom%auto_fps=.true.
        custom%target_fps=50.0_dp
        call ut%test(ti)%check(name="Auto FPS tracks sustained cost and ignores small fluctuations", group="studio_sampling", &
            res=custom%next_scale(1.0_dp,80.0_dp)==2.0_dp.and.custom%next_scale(2.0_dp,21.0_dp)==2.0_dp.and. &
            custom%next_scale(2.0_dp,10.0_dp)<2.0_dp, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Auto FPS keeps detail within bounds", group="studio_sampling", &
            res=custom%next_scale(4.0_dp,800.0_dp)==4.0_dp.and.custom%next_scale(1.0_dp,2.0_dp)==1.0_dp, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="The Auto FPS floor limits the resolution drop",group="studio_sampling", &
            res=custom%next_scale(2.0_dp,800.0_dp,50.0_dp)==2.0_dp.and.custom%next_scale(1.0_dp,800.0_dp,100.0_dp)==1.0_dp, &
            expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name="One fast frame does not undo a navigation quality adjustment",group="studio_sampling", &
            res=custom%next_scale(2.0_dp,7.0_dp,previous_ms=28.0_dp)==2.0_dp.and. &
                custom%next_scale(2.0_dp,7.0_dp,previous_ms=8.0_dp)<2.0_dp,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name="Auto FPS damps single stalls and reacts to sustained slow frames",group="studio_sampling", &
            res=custom%next_scale(1.0_dp,100.0_dp,previous_ms=20.0_dp)<1.5_dp.and. &
                custom%next_scale(1.0_dp,100.0_dp,previous_ms=60.0_dp)==2.0_dp,expected=.true.)
        ti=ti+1
        near = display_sample_counts(base, 1, error, 1.0e8_dp, max_points=4096, quality=custom)
        call ut%test(ti)%check(name="Larger display budget refines a close curve beyond 1025 samples", group="studio_sampling", &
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
        near = display_sample_counts(base, 1, error, 1.0e8_dp, previous=near, quality=custom)
        call ut%test(ti)%check(name="Disabling adaptive refinement restores the base sampling", group="studio_sampling", &
            res=near, expected=base)
        ti = ti + 1
        ! Both rows bend within the same plane. Extruding the grid places
        ! each curved row on the shared boundary of two volume faces.
        do j = 0, 3
            do i = 1, 3
                points(:,3*j+i) = [real(i-1,dp),real(mod(j,2),dp)+merge(0.25_dp,0.0_dp,i==2),real(j/2,dp)]
            end do
        end do
        call ut%test(ti)%check(name="An axis-aligned plane preserves curved row error", group="studio_sampling", &
            res=display_sampling_error(points(:,:6),[3,2,1],2), expected=[0.0625_dp,0.0_dp,0.0_dp], tol=1.0e-12_dp)
        ti = ti + 1
        call ut%test(ti)%check(name="Volume refinement counts curvature on shared boundary rows", group="studio_sampling", &
            res=display_sampling_error(points(:,:12),[3,2,2],3), expected=[0.0625_dp,0.0_dp,0.0_dp], tol=1.0e-12_dp)
        ti = ti + 1
        base = [2, 2, 1]
        saddle = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], [3, 4])
        error = display_sampling_error(saddle, base, 2)
        near = display_sample_counts(base, 2, error, 400.0_dp)
        call ut%test(ti)%check(name="A twisted quad refines both surface directions", group="studio_sampling", &
            res=all(near(:2) > 2) .and. near(3) == 1, expected=.true.)
        ti = ti + 1
    end subroutine run_sampling_tests

    subroutine check_resident_samples(ut,ti)
        use forcad_core, only: rk
        use forcad_studio_core_transforms, only: studio_native_patch
        use forcad_studio_core_primitives, only: stage_studio_primitive, line_shape, rectangle_shape, box_shape, circle_shape, &
            cylinder_shape
        use forcad_studio_patch, only: studio_patch_catalog, single_patch_scene
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_patch_catalog) :: catalog
        type(single_patch_scene) :: scene

        call sample(line_shape)
        call ut%test(ti)%check(name="An affine line uses its two endpoints",group="studio_sampling", &
            res=scene%sample_counts,expected=[2,1,1])
        ti=ti+1
        call sample(rectangle_shape)
        call ut%test(ti)%check(name="A planar rectangle needs one native quad",group="studio_sampling", &
            res=scene%sample_counts,expected=[2,2,1])
        ti=ti+1
        call sample(box_shape)
        call ut%test(ti)%check(name="A box retains all eight corners",group="studio_sampling", &
            res=scene%sample_counts,expected=[2,2,2])
        ti=ti+1
        call sample(circle_shape)
        call ut%test(ti)%check(name="A rational circle keeps its dense sampling",group="studio_sampling", &
            res=scene%sample_counts(1)>=81,expected=.true.)
        ti=ti+1
        call sample(cylinder_shape)
        call ut%test(ti)%check(name="A cylinder uses endpoints only along the extrusion",group="studio_sampling", &
            res=maxval(scene%sample_counts(:2))>=17.and.minval(scene%sample_counts(:2))==2,expected=.true.)
        ti=ti+1
        call sample(rectangle_shape,[81,81,1])
        call ut%test(ti)%check(name="An explicit grid can exceed the automatic seed budget",group="studio_sampling", &
            res=scene%sample_counts,expected=[81,81,1])
        ti=ti+1
        call sample(box_shape,[3,9,83])
        call ut%test(ti)%check(name="Explicit resolution can concentrate points on one axis",group="studio_sampling", &
            res=scene%sample_counts,expected=[3,9,83])
        ti=ti+1
    contains
        subroutine sample(primitive,resolution)
            integer,intent(in) :: primitive
            integer,intent(in),optional :: resolution(3)
            type(studio_native_patch) :: geometry(1)
            integer :: kind,id,counts(3,1)
            character(:),allocatable :: error

            counts=0
            if(present(resolution))counts(:,1)=resolution
            call stage_studio_primitive(primitive,[0,0,0]*1.0_rk,[20,40,5]*1.0_rk,geometry(1),error)
            if (setup_failed(ut, ti, check_group, error)) return
            call catalog%publish(geometry,['Sampling'],kind,id,error,record=.false.,resolutions=counts)
            if (setup_failed(ut, ti, check_group, error)) return
            call catalog%read_scene(kind,scene,id)
            if (.not. require_result(ut, ti, check_group, 'Geometry sampling succeeds', &
                scene%valid)) return
        end subroutine sample
    end subroutine check_resident_samples

end module test_studio_sampling
