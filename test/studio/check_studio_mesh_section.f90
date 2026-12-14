module forcad_test_studio_mesh_section
    use forunittest, only: unit_tests
    use studio_state, only: dp
    use forcad,only: coordinate_frame,plane_yz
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
        real(dp) :: world(3, 12), screen(3, 12), depth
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
    end subroutine run_studio_mesh_section_tests

end module forcad_test_studio_mesh_section
