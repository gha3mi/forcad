module forcad_test_studio_multipatch_refinement
    use forunittest, only: unit_tests
    use forcad, only: rk, nurbs_surface
    use studio_geometry_operations, only: commit_patch_range
    use studio_document, only: studio_document_t
    use studio_edit_history, only: document_undo_stamp, undo_document_edit, redo_document_edit, document_undo_result_t
    use studio_multipatch, only: multipatch_draft, multipatch_join
    use studio_multipatch_collection, only: save_multipatch
    use studio_multipatch_refinement, only: plan_multipatch_refinement,multipatch_refinement_plan_t, &
        commit_multipatch_refinement,plan_multipatch_knot_removal,commit_multipatch_knot_removal, &
        plan_multipatch_degree_reduction,commit_multipatch_degree_reduction
    use studio_single_patch, only: studio_native_patch, publish_native_patches, read_single_patch, single_patch_info
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    private
    public :: run_studio_multipatch_refinement_tests

contains

    subroutine run_studio_multipatch_refinement_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(studio_document_t) :: doc
        type(nurbs_surface) :: surface
        type(studio_native_patch) :: members(2)
        type(multipatch_draft) :: assembly
        type(multipatch_refinement_plan_t) :: plan
        type(document_undo_result_t) :: undone
        type(single_patch_info) :: patch
        integer :: id, last, count_rows, child
        integer(int64) :: stamp
        character(:), allocatable :: error
        logical :: changed, redone
        real(rk), parameter :: probe(3) = 0.25_rk

        call surface%set_tetragon([1.0_rk, 1.0_rk], [2, 2])
        allocate(members(1)%geometry, source=surface%reparameterize(dir=2, a=2.0_rk, b=6.0_rk))
        call surface%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        surface = surface%reverse(2)
        allocate(members(2)%geometry, source=surface%reparameterize(dir=2, a=-3.0_rk, b=5.0_rk))
        call publish_native_patches(members, ['Member A','Member B'], assembly%kind, last, error, catalog=doc%patches)
        assembly%name = 'Reversed join'
        assembly%members = [last-1, last]
        assembly%joins = [multipatch_join(patch_a=last-1, side_a=2, patch_b=last, side_b=1, continuity=1, reverse=.true.)]
        id = 0
        call save_multipatch(doc%multipatches, id, assembly, error, catalog=doc%patches)
        call ut%test(ti)%check(name="Joined surfaces with reversed coordinates", group="studio_multipatch_refinement", &
            res=len(error), expected=0)
        ti = ti + 1
        stamp = document_undo_stamp(doc)
        call plan_multipatch_refinement(doc, id, last-1, 2, 1, plan, error, knot=3.0_rk)
        count_rows = 0
        if (allocated(plan%rows)) count_rows = size(plan%rows)
        call ut%test(ti)%check(name="Refinement preview includes both patches", group="studio_multipatch_refinement", &
            res=count_rows, expected=2)
        ti = ti + 1
        call ut%test(ti)%check(name="Preview leaves history unchanged", group="studio_multipatch_refinement", &
            res=document_undo_stamp(doc)==stamp, expected=.true.)
        ti = ti + 1
        call commit_multipatch_refinement(doc, id, last-1, 2, 1, error, changed, knot=3.0_rk)
        call ut%test(ti)%check(name="Tangential knot refinement applied", group="studio_multipatch_refinement", &
            res=changed .and. len(error)==0, expected=.true.)
        ti = ti + 1
        call read_single_patch(2, probe, 2, patch, patch_id=last, catalog=doc%patches)
        call ut%test(ti)%check(name="Opposite knot maps into its physical parameter interval", &
            group="studio_multipatch_refinement", &
            res=knot_count(patch, 3.0_rk), expected=1)
        ti = ti + 1
        call undo_document_edit(doc, undone)
        call ut%test(ti)%check(name="Joined refinement consumes one Undo", group="studio_multipatch_refinement", &
            res=undone%changed .and. document_undo_stamp(doc)==stamp, expected=.true.)
        ti = ti + 1
        call read_single_patch(2, probe, 2, patch, patch_id=last, catalog=doc%patches)
        call ut%test(ti)%check(name="Undo removes the propagated knot", group="studio_multipatch_refinement", &
            res=knot_count(patch, 3.0_rk), expected=0)
        ti = ti + 1
        redone = redo_document_edit(doc, error)
        call ut%test(ti)%check(name="Joined refinement can be redone", group="studio_multipatch_refinement", &
            res=redone, expected=.true.)
        ti = ti + 1
        call read_single_patch(2, probe, 2, patch, patch_id=last, catalog=doc%patches)
        call ut%test(ti)%check(name="Redo restores the propagated knot", group="studio_multipatch_refinement", &
            res=knot_count(patch, 3.0_rk), expected=1)
        ti = ti + 1
        stamp=document_undo_stamp(doc)
        call plan_multipatch_knot_removal(doc,id,last-1,2,1,3.0_rk,plan,error)
        count_rows=0
        if(allocated(plan%rows))count_rows=size(plan%rows)
        call ut%test(ti)%check(name='Connected removal preview maps the same native knot without editing', &
            group='studio_multipatch_refinement', &
            res=len(error)==0.and.plan%removing.and.count_rows==2.and.document_undo_stamp(doc)==stamp,expected=.true.)
        ti=ti+1
        call commit_multipatch_knot_removal(doc,id,last-1,2,1,3.0_rk,error,changed)
        call read_single_patch(2,probe,2,patch,patch_id=last,catalog=doc%patches)
        call ut%test(ti)%check(name='Connected removal keeps the reflected seam valid', group='studio_multipatch_refinement', &
            res=changed.and.len(error)==0.and.knot_count(patch,3.0_rk)==0.and. &
                doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undone)
        call read_single_patch(2,probe,2,patch,patch_id=last,catalog=doc%patches)
        call ut%test(ti)%check(name='Undo restores all connected knots in one step', group='studio_multipatch_refinement', &
            res=undone%changed.and.document_undo_stamp(doc)==stamp.and.knot_count(patch,3.0_rk)==1,expected=.true.)
        ti=ti+1
        call commit_multipatch_refinement(doc,id,last-1,2,1,error,changed)
        if(len(error)>0.or..not.changed)error stop 'Degree reduction fixture could not be elevated'
        stamp=document_undo_stamp(doc)
        call plan_multipatch_degree_reduction(doc,id,last-1,2,1.0e-8_rk,plan,error)
        count_rows=0
        if(allocated(plan%rows))count_rows=size(plan%rows)
        call ut%test(ti)%check(name='Degree reduction preview follows connected directions without editing', &
            group='studio_multipatch_refinement', &
            res=len(error)==0.and.plan%reducing.and.count_rows==2.and.document_undo_stamp(doc)==stamp,expected=.true.)
        ti=ti+1
        call commit_multipatch_degree_reduction(doc,id,last-1,2,1.0e-8_rk,changed,error)
        call ut%test(ti)%check(name='Connected degree reduction keeps the reflected seam valid', &
            group='studio_multipatch_refinement', &
            res=changed.and.len(error)==0.and.doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undone)
        call ut%test(ti)%check(name='Undo restores degree on the whole connected set',group='studio_multipatch_refinement', &
            res=undone%changed.and.document_undo_stamp(doc)==stamp,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undone)
        if(.not.undone%changed)error stop 'Could not restore pre-elevation split fixture'

        stamp=document_undo_stamp(doc)
        call commit_patch_range(doc,2,last-1,2,3.0_rk,3.0_rk,.true.,child,error)
        if(len(error)>0)error stop error
        call ut%test(ti)%check(name="An assembly split creates the propagated children and joins",group="studio_multipatch_refinement", &
            res=child==last+1.and.doc%patches%patch_count(2)==last+2.and.size(doc%multipatches%groups(id)%definition%joins)==4 &
                .and.doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undone)
        call ut%test(ti)%check(name="One Undo restores both unsplit surfaces and topology",group="studio_multipatch_refinement", &
            res=undone%changed.and.document_undo_stamp(doc)==stamp.and.doc%patches%patch_count(2)==last.and. &
                size(doc%multipatches%groups(id)%definition%joins)==1.and.doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti=ti+1
        redone=redo_document_edit(doc,error)
        call ut%test(ti)%check(name="One Redo restores the complete split assembly",group="studio_multipatch_refinement", &
            res=redone.and.doc%patches%patch_count(2)==last+2.and.size(doc%multipatches%groups(id)%definition%members)==4.and. &
                doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti=ti+1
    end subroutine run_studio_multipatch_refinement_tests

    integer function knot_count(patch, knot)
        type(single_patch_info), intent(in) :: patch
        real(rk), intent(in) :: knot
        knot_count = -1
        if (patch%valid .and. allocated(patch%knots)) knot_count = count(abs(patch%knots-knot) < 1.0e-12_rk)
    end function knot_count

end module forcad_test_studio_multipatch_refinement
