module forcad_test_studio_mesh
    use forunittest, only: unit_tests
    use forcad, only: rk, nurbs_volume, nurbs_multipatch_volume
    use studio_mesh, only: studio_mesh_t, build_studio_mesh, build_planned_volume_mesh, stitch_studio_volume_mesh
    use studio_multipatch, only: multipatch_join
    use studio_single_patch, only: studio_patch_catalog, single_patch_revision
    implicit none
    private
    public :: run_studio_mesh_tests

contains

    subroutine run_studio_mesh_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: samples(3) = [5, 4, 3], nodes(3) = [5, 20, 60], cells(3) = [4, 12, 24]
        type(studio_patch_catalog) :: catalog
        type(studio_mesh_t) :: mesh
        type(nurbs_volume) :: block
        type(nurbs_multipatch_volume) :: group
        type(multipatch_join) :: joins(1)
        integer :: rank, saved_ids(6, 4)
        logical :: source_matches, shared
        character(:), allocatable :: error

        do rank = 1, 3
            call build_studio_mesh(rank, 2, 0, [2], samples, mesh, error, catalog=catalog)
            call ut%test(ti)%check(name="Mesh generation succeeds for each rank", group="studio_mesh", &
                res=len(error), expected=0)
            ti = ti + 1
            call ut%test(ti)%check(name="Structured node count", group="studio_mesh", &
                res=mesh%nodes, expected=nodes(rank))
            ti = ti + 1
            call ut%test(ti)%check(name="Structured cell count", group="studio_mesh", &
                res=mesh%elements, expected=cells(rank))
            ti = ti + 1
            call ut%test(ti)%check(name="Mesh records its source patch", group="studio_mesh", &
                res=mesh%variant, expected=2)
            ti = ti + 1
            source_matches = .false.
            if (allocated(mesh%parts)) then
                if (size(mesh%parts)==1) source_matches = mesh%parts(1)%revision == single_patch_revision(rank, 2, &
                    catalog=catalog)
            end if
            call ut%test(ti)%check(name="Mesh revision matches its source", group="studio_mesh", &
                res=source_matches, expected=.true.)
            ti = ti + 1
        end do
        call build_studio_mesh(3, 2, 0, [2], [huge(1), huge(1), huge(1)], mesh, error, catalog=catalog)
        call ut%test(ti)%check(name="Excessive cell count is rejected before allocation", group="studio_mesh", &
            res=len(error)>0 .and. .not.allocated(mesh%parts), expected=.true.)
        ti = ti + 1

        call block%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call group%add_patch(block)
        call block%translate_Xc(block%cmp_Xg([1.0_rk, 0.0_rk, 0.0_rk])-block%cmp_Xg([0.0_rk, 0.0_rk, 0.0_rk]))
        call group%add_patch(block)
        call group%connect(1,'u_max', 2,'u_min', 0)
        joins = [multipatch_join(patch_a=1, side_a=2, patch_b=2, side_b=1)]
        call build_planned_volume_mesh([2, 3, 4], joins, group, mesh, error)
        call ut%test(ti)%check(name="Conforming volume mesh generated", group="studio_mesh", &
            res=len(error), expected=0)
        ti = ti + 1
        call ut%test(ti)%check(name="Interface nodes counted once", group="studio_mesh", &
            res=mesh%nodes, expected=36)
        ti = ti + 1
        call ut%test(ti)%check(name="Cell count across two blocks", group="studio_mesh", &
            res=mesh%elements, expected=12)
        ti = ti + 1
        shared = .false.
        saved_ids = 0
        if (allocated(mesh%connected_cells)) then
            if (all(shape(mesh%connected_cells)==[12, 8])) then
                saved_ids = mesh%connected_cells(:6, [2, 4, 6, 8])
                shared = all(saved_ids == mesh%connected_cells(7:, [1, 3, 5, 7])) .and. all(saved_ids > 0)
            end if
        end if
        call ut%test(ti)%check(name="Adjacent hexes share all four global face nodes", group="studio_mesh", &
            res=shared, expected=.true.)
        ti = ti + 1
        joins(1)%flip(1) = .true.
        call stitch_studio_volume_mesh(mesh, joins, error)
        call ut%test(ti)%check(name="Incompatible orientation is rejected", group="studio_mesh", &
            res=len(error) > 0, expected=.true.)
        ti = ti + 1
        shared = .false.
        if (allocated(mesh%connected_cells)) then
            if (all(shape(mesh%connected_cells)==[12, 8])) shared = all(mesh%connected_cells(:6, [2, 4, 6, 8])==saved_ids)
        end if
        call ut%test(ti)%check(name="A rejected restitch keeps the original connectivity", group="studio_mesh", &
            res=shared, expected=.true.)
        ti = ti + 1
    end subroutine run_studio_mesh_tests

end module forcad_test_studio_mesh
