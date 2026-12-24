module forcad_test_studio_mesh_section
    use forunittest, only: unit_tests
    use studio_state, only: dp, studio_t, initialize_state
    use studio_display_cache, only: viewport_shadow_cache
    use studio_visibility, only: prepare_visibility
    use forcad_visibility, only: visibility_hit
    use forcad,only: coordinate_frame,plane_yz
    use forcad_camera, only: viewport_camera, project_vertices, unproject_vertex
    use studio_mesh_section, only: build_mesh_section, mesh_section_face
    implicit none
    private
    public :: run_studio_mesh_section_tests

contains

    subroutine run_studio_mesh_section_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: counts(3) = [3, 2, 2]
        type(coordinate_frame) :: world_frame,plane
        integer :: cells(2, 8), i, j, k, node, caps, owner, corners
        real(dp) :: world(3, 12), screen(3, 12), depth, vertex(3)
        type(viewport_camera) :: camera
        type(mesh_section_face), allocatable :: faces(:)

        do k = 0, 1
            do j = 0, 1
                do i = 0, 2
                    node = 1+i+3*j+6*k
                    world(:, node) = real([i, j, k], dp)
                end do
            end do
        end do
        screen(1, :) = world(2, :)
        screen(2, :) = -world(3, :)
        screen(3, :) = world(1, :)
        do i = 1, 2
            cells(i, :) = i + [0, 1, 3, 4, 6, 7, 9, 10]
        end do
        plane=world_frame%on_plane(plane_yz)
        call build_mesh_section(world, screen, cells, counts, [0, 0, 0], [2, 1, 1], plane, 1.0_dp, .false., .true., faces)
        caps = 0
        owner = 0
        corners = 0
        depth = -1.0_dp
        if (allocated(faces)) then
            do i = 1, size(faces)
                if (faces(i)%side /= 0) cycle
                caps = caps + 1
                owner = faces(i)%cell
                corners = faces(i)%count
                depth = maxval(abs(faces(i)%points(3, :corners)-1.0_dp))
            end do
        end if
        call ut%test(ti)%check(name="A cut on a shared face produces one cap", group="studio_mesh_section", &
            res=caps, expected=1)
        ti = ti + 1
        call ut%test(ti)%check(name="Cut face keeps the original cell index", group="studio_mesh_section", &
            res=owner, expected=1)
        ti = ti + 1
        call ut%test(ti)%check(name="Hex cap has four vertices", group="studio_mesh_section", &
            res=corners, expected=4)
        ti = ti + 1
        call ut%test(ti)%check(name="All cap vertices lie on the cutting plane", group="studio_mesh_section", &
            res=depth, expected=0.0_dp, tol=1.0e-12_dp)
        ti = ti + 1
        call build_mesh_section(world, screen, cells, counts, [0, 0, 0], [2, 1, 1], plane, 2.0_dp, .false., .true., faces)
        call ut%test(ti)%check(name="A fully visible block uses its original faces", group="studio_mesh_section", &
            res=allocated(faces), expected=.false.)
        ti = ti + 1
        call build_mesh_section(world, screen, cells, counts, [0, 0, 0], [2, 1, 1], plane, -1.0_dp, .false., .true., faces)
        caps = -1
        if (allocated(faces)) caps = size(faces)
        call ut%test(ti)%check(name="A fully clipped block has an empty section", group="studio_mesh_section", &
            res=caps, expected=0)
        ti = ti + 1

        ! Cutting through the second cell must interpolate before perspective division.
        camera%distance=4
        camera%near=0.1_dp
        camera%basis=reshape([0,0,1,1,0,0,0,-1,0],[3,3])
        call project_vertices(camera,world,screen)
        call build_mesh_section(world,screen,cells,counts,[0,0,0],[2,1,1],plane,1.5_dp,.false.,.true.,faces,camera)
        depth=0
        owner=0
        if(allocated(faces))then
            do i=1,size(faces)
                if(faces(i)%side/=0)cycle
                owner=faces(i)%cell
                do j=1,faces(i)%count
                    vertex=unproject_vertex(camera,faces(i)%points(:,j))
                    depth=max(depth,abs(vertex(1)-1.5_dp),maxval(abs(vertex(2:)-anint(vertex(2:)))))
                end do
            end do
        end if
        call ut%test(ti)%check(name="Perspective cut keeps its source cell", group="studio_mesh_section", &
            res=owner, expected=2)
        ti = ti + 1
        call ut%test(ti)%check(name="Perspective cap vertices recover the physical edge intersections", &
            group="studio_mesh_section",res=depth,expected=0.0_dp,tol=1.0e-12_dp)
        ti = ti + 1
        call check_world_visibility(ut, ti, world, counts)
    end subroutine run_studio_mesh_section_tests

    subroutine check_world_visibility(ut, ti, world, counts)
        use, intrinsic :: iso_fortran_env, only: int64
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        use forcad_visibility, only: visibility_storage
        use studio_system_memory, only: memory_limit_message
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, intent(in) :: counts(3)
        real(dp), intent(in) :: world(:, :)
        type(studio_t) :: s
        type(viewport_shadow_cache) :: cache
        type(visibility_hit) :: hit
        character(:), allocatable :: warning
        integer(int64) :: needed
        real(dp), parameter :: eye(3) = [1000.5_dp, 0.5_dp, 10.0_dp], ray(3) = [0.0_dp, 0.0_dp, -1.0_dp]
        logical :: ok

        call initialize_state(s)
        s%tool%kind = 3
        s%tool%grid%counts = counts
        s%tool%grid%points = world
        s%tool%grid%points(1, :) = world(1, :) + 1000.0_dp
        call prepare_visibility(s, cache, ok)
        call cache%index%nearest(eye, ray, 20.0_dp, 2, 0.0_dp, hit)
        call ut%test(ti)%check(name="Offscreen volume casts from its ten boundary quads", group="studio_mesh_section", &
            res=ok.and.cache%index%count()==10.and.hit%kind==3.and.hit%face==6.and.hit%cell==1, expected=.true.)
        ti = ti + 1
        s%tool%grid%points(3, :) = world(3, :) + 5.0_dp
        call prepare_visibility(s, cache, ok)
        call cache%index%nearest(eye, ray, 20.0_dp, 2, 0.0_dp, hit)
        call ut%test(ti)%check(name="Motion refits live caster bounds without a document edit", group="studio_mesh_section", &
            res=ok.and.abs(hit%distance-4.0_dp)<1.0e-12_dp, expected=.true.)
        ti = ti + 1
        needed = visibility_storage(10_int64)
        call prepare_visibility(s, cache, ok, warning, needed-1)
        ok = .not.ok.and.cache%index%count()==0.and.allocated(warning)
        if (ok) ok = index(warning,memory_limit_message('Ray index',needed,needed-1))==1
        if (ok) call prepare_visibility(s, cache, ok, warning, needed)
        call ut%test(ti)%check(name="A ray budget refusal drops stale hits and recovers at the exact required size", &
            group="studio_mesh_section", res=ok.and.cache%index%count()==10.and..not.allocated(warning), expected=.true.)
        ti = ti + 1
        s%tool%grid%points(1,1) = ieee_value(0.0_dp, ieee_quiet_nan)
        call prepare_visibility(s, cache, ok, warning, needed)
        ok = .not.ok.and.cache%index%count()==0.and.allocated(warning)
        if (ok) ok = index(warning,'Invalid ray geometry')==1
        call ut%test(ti)%check(name="Invalid ray coordinates are identified separately from memory failures", &
            group="studio_mesh_section", res=ok, expected=.true.)
        ti = ti + 1
        deallocate(s%tool%grid%points)
        call prepare_visibility(s, cache, ok)
        call ut%test(ti)%check(name="Closing the construction clears its shadow", group="studio_mesh_section", &
            res=ok.and.cache%index%count()==0, expected=.true.)
        ti = ti + 1
    end subroutine check_world_visibility

end module forcad_test_studio_mesh_section
