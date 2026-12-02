module forcad_test_studio_selection
    use forunittest, only: unit_tests
    use studio_selection, only: selection_set_t, selection_target_t, selection_replace, selection_add, &
        selection_toggle, selection_patch, selection_control, selection_mesh, pick_face, patch_edge_boundaries, &
            change_selection_batch
    implicit none
    private
    public :: run_studio_selection_tests

contains

    subroutine run_studio_selection_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(selection_set_t) :: selected
        type(selection_target_t) :: patch, control, cell, next_cell, batch(3)

        patch = selection_target_t(selection_patch, 4, 3)
        control = selection_target_t(selection_control, 4, 3, item=1)
        cell = selection_target_t(selection_mesh, 4, 3, part=2, item=1)
        next_cell = cell
        next_cell%item = 2
        call selected%change(patch, selection_replace)
        call selected%change(patch, selection_add)
        call ut%test(ti)%check(name="Adding the same patch twice", group="studio_selection", &
            res=selected%count(), expected=1)
        ti = ti + 1
        call selected%change(control, selection_add)
        call selected%change(cell, selection_add)
        call ut%test(ti)%check(name="Geometry, control and mesh IDs are independent", group="studio_selection", &
            res=selected%count(), expected=3)
        ti = ti + 1
        cell%feature = pick_face
        call ut%test(ti)%check(name="A mesh cell keeps its identity across pick modes", group="studio_selection", &
            res=selected%contains(cell), expected=.true.)
        ti = ti + 1
        call selected%change(control, selection_toggle)
        call ut%test(ti)%check(name="Toggling a control removes only that control", group="studio_selection", &
            res=selected%contains(control), expected=.false.)
        ti = ti + 1
        call ut%test(ti)%check(name="The mesh cell stays selected", group="studio_selection", &
            res=selected%contains(cell), expected=.true.)
        ti = ti + 1
        batch = [cell, next_cell, next_cell]
        call change_selection_batch(selected, batch, selection_replace)
        call ut%test(ti)%check(name="Box selection merges repeated cell hits", group="studio_selection", &
            res=selected%count(), expected=2)
        ti = ti + 1
        call ut%test(ti)%check(name="Replacing the selection clears the old patch", group="studio_selection", &
            res=selected%contains(patch), expected=.false.)
        ti = ti + 1
        call change_selection_batch(selected, batch(:2), selection_toggle)
        call ut%test(ti)%check(name="Each distinct cell toggles once", group="studio_selection", &
            res=selected%count(), expected=0)
        ti = ti + 1
        call ut%test(ti)%check(name="Surface boundary index", group="studio_selection", &
            res=patch_edge_boundaries(2, 4), expected=[4, 0])
        ti = ti + 1
        call ut%test(ti)%check(name="First volume edge lies on two faces", group="studio_selection", &
            res=patch_edge_boundaries(3, 1), expected=[3, 5])
        ti = ti + 1
        call ut%test(ti)%check(name="A volume has twelve selectable edges", group="studio_selection", &
            res=patch_edge_boundaries(3, 13), expected=[0, 0])
        ti = ti + 1
    end subroutine run_studio_selection_tests

end module forcad_test_studio_selection
