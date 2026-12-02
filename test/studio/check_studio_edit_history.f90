module forcad_test_studio_edit_history
    use forunittest, only: unit_tests
    use forcad, only: rk
    use studio_document, only: studio_document_t, set_document_project_directory
    use studio_single_patch, only: add_single_patch, read_single_patch_controls, commit_single_patch_controls, &
        single_patch_controls, single_patch_available, rename_single_patch
    use studio_edit_history, only: undo_document_edit, redo_document_edit, document_can_redo, document_undo_stamp, &
        document_undo_result_t
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    private
    public :: run_studio_edit_history_tests

contains

    subroutine run_studio_edit_history_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir

        character(14), parameter :: names(3) = [character(14) :: "Fixture curve", "Fixture sheet", "Fixture solid"]
        type(studio_document_t) :: doc, other
        type(single_patch_controls) :: original, edited, readback
        type(document_undo_result_t) :: undone
        integer(int64) :: before, independent
        integer :: rank, id, other_id
        logical :: changed, redone
        character(:), allocatable :: error

        call set_document_project_directory(doc, output_dir)
        call add_single_patch(1, 1,'Independent curve', other_id, error, catalog=other%patches)
        independent = document_undo_stamp(other)
        do rank = 1, 3
            call add_single_patch(rank, 1, trim(names(rank)), id, error, catalog=doc%patches)
            if (len(error)>0) error stop error
            call read_single_patch_controls(rank, original, id, doc%patches)
            if (.not.original%valid) error stop 'Could not read the edited patch controls'
            before = document_undo_stamp(doc)
            edited = original
            edited%weights(1) = 1.6_rk
            edited%points(3, 1) = original%points(3, 1) + 0.25_rk
            call commit_single_patch_controls(rank, edited, changed, error, catalog=doc%patches, patch_id=id)
            call ut%test(ti)%check(name="Control point and weight edit accepted", group="studio_edit_history", &
                res=changed .and. len(error)==0, expected=.true.)
            ti = ti + 1
            call read_single_patch_controls(rank, readback, id, doc%patches)
            call ut%test(ti)%check(name="Applied control net", group="studio_edit_history", &
                res=same_controls(readback, edited), expected=.true.)
            ti = ti + 1
            call undo_document_edit(doc, undone)
            call ut%test(ti)%check(name="One Undo restores the previous history position", group="studio_edit_history", &
                res=undone%changed .and. document_undo_stamp(doc)==before, expected=.true.)
            ti = ti + 1
            call read_single_patch_controls(rank, readback, id, doc%patches)
            call ut%test(ti)%check(name="Undo restores coordinates and weights", group="studio_edit_history", &
                res=same_controls(readback, original), expected=.true.)
            ti = ti + 1
            call ut%test(ti)%check(name="Undo preserves the edited patch", group="studio_edit_history", &
                res=single_patch_available(rank, id, catalog=doc%patches), expected=.true.)
            ti = ti + 1
            redone = redo_document_edit(doc, error)
            call read_single_patch_controls(rank, readback, id, doc%patches)
            call ut%test(ti)%check(name="Redo restores exactly the edited net", group="studio_edit_history", &
                res=redone .and. same_controls(readback, edited), expected=.true.)
            ti = ti + 1
            call undo_document_edit(doc, undone)
            call rename_single_patch(rank, id,'Renamed '//trim(names(rank)), error, catalog=doc%patches)
            if (len(error)>0) error stop error
            call ut%test(ti)%check(name="A new edit discards the old Redo branch", group="studio_edit_history", &
                res=document_can_redo(doc), expected=.false.)
            ti = ti + 1
        end do
        call ut%test(ti)%check(name="Editing one document preserves the other history", group="studio_edit_history", &
            res=document_undo_stamp(other)==independent, expected=.true.)
        ti = ti + 1
    end subroutine run_studio_edit_history_tests

    logical function same_controls(first, second) result(equal)
        type(single_patch_controls), intent(in) :: first, second
        equal = .false.
        if (.not.first%valid .or. .not.second%valid) return
        if (any(shape(first%points)/=shape(second%points)) .or. size(first%weights)/=size(second%weights)) return
        equal = all(abs(first%points-second%points)<1.0e-12_rk) .and. all(abs(first%weights-second%weights)<1.0e-12_rk)
    end function same_controls

end module forcad_test_studio_edit_history
