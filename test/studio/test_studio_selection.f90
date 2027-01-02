module test_studio_selection
    use forunittest, only: unit_tests
    use forcad_studio, only: selection_t => selection, target
    use forcad_studio_selection, only: patch_edge_boundaries
    implicit none(type, external)
    private
    integer, parameter, public :: selection_checks = 15
    public :: run_selection_tests

contains

    subroutine run_selection_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(selection_t) :: selected
        type(target) :: patch, control, cell, next_cell, batch(3), item

        call patch%patch(3, 4)
        call control%control(3, 4, 1)
        call cell%cell(4, 2, 1)
        call next_cell%cell(4, 2, 2)
        call selected%replace(patch)
        call selected%add(patch)
        call ut%test(ti)%check(name="Adding the same patch twice", group="studio_selection", &
            res=selected%count(), expected=1)
        ti = ti + 1
        call selected%add(control)
        call selected%add(cell)
        call ut%test(ti)%check(name="Geometry, control and mesh IDs are independent", group="studio_selection", &
            res=selected%count(), expected=3)
        ti = ti + 1
        call cell%cell(4, 2, 1, face=1)
        call ut%test(ti)%check(name="A mesh cell keeps its identity across pick modes", group="studio_selection", &
            res=selected%contains(cell), expected=.true.)
        ti = ti + 1
        call selected%toggle(control)
        call ut%test(ti)%check(name="Toggling a control removes only that control", group="studio_selection", &
            res=selected%contains(control), expected=.false.)
        ti = ti + 1
        call ut%test(ti)%check(name="The mesh cell stays selected", group="studio_selection", &
            res=selected%contains(cell), expected=.true.)
        ti = ti + 1
        batch = [cell, next_cell, next_cell]
        call selected%replace(batch)
        call ut%test(ti)%check(name="Box selection merges repeated cell hits", group="studio_selection", &
            res=selected%count(), expected=2)
        ti = ti + 1
        call ut%test(ti)%check(name="Replacing the selection clears the old patch", group="studio_selection", &
            res=selected%contains(patch), expected=.false.)
        ti = ti + 1
        item=selected%at(2)
        call ut%test(ti)%check(name="An ordered selection exposes its last distinct cell", group="studio_selection", &
            res=item%is_cell().and.item%item==2, expected=.true.)
        ti = ti + 1
        item=selected%at(3)
        call ut%test(ti)%check(name="Out-of-range selection lookup returns an empty target", group="studio_selection", &
            res=item%id, expected=0)
        ti = ti + 1
        call selected%toggle(batch(:2))
        call ut%test(ti)%check(name="Each distinct cell toggles once", group="studio_selection", &
            res=selected%count(), expected=0)
        ti = ti + 1
        call ut%test(ti)%check(name="Toggling off the final target preserves explicit empty selection", group="studio_selection", &
            res=selected%is_set(), expected=.true.)
        ti = ti + 1
        call selected%reset()
        call ut%test(ti)%check(name="Reset restores implicit workspace focus", group="studio_selection", &
            res=selected%is_set(), expected=.false.)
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
    end subroutine run_selection_tests

end module test_studio_selection
