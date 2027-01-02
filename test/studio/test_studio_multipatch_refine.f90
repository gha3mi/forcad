module test_studio_multipatch_refine
    use test_studio_checks, only: setup_failed
    use forunittest, only: unit_tests
    use fordebug, only: debug
    use forcad_core, only: rk, surface_t => surface, volume
    use forcad_studio_multipatch_refine, only: plan_document_degree, edit_document_degree, plan_multipatch_refinement, &
        multipatch_refinement_plan_t, commit_multipatch_refinement
    use forcad_studio_geometry_ops, only: commit_patch_range
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_edit_history, only: document_undo_stamp, undo_document_edit, redo_document_edit, document_undo_result_t
    use forcad_studio_multipatch, only: multipatch_draft, multipatch_join
    use forcad_studio_patch_groups, only: save_multipatch
    use forcad_studio_patch, only: studio_native_patch, single_patch_info
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none(type, external)
    private
    integer, parameter, public :: multipatch_refine_checks = 18
    character(*), parameter :: check_group = 'studio_multipatch_refine'
    public :: run_multipatch_refine_tests

contains

    subroutine run_multipatch_refine_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(studio_document_t) :: doc
        type(surface_t) :: surface
        type(studio_native_patch) :: members(2)
        type(multipatch_draft) :: assembly
        type(multipatch_refinement_plan_t) :: plan
        type(document_undo_result_t) :: undone
        type(single_patch_info) :: patch
        type(debug) :: issue
        real(rk) :: bound
        integer :: id, last, count_rows, child, accepted
        integer(int64) :: stamp
        character(:), allocatable :: error
        logical :: changed, redone, rejected
        real(rk), parameter :: probe(3) = 0.25_rk

        call surface%rectangle([1.0_rk, 1.0_rk], [2, 2])
        allocate(members(1)%geometry, source=surface%reparameterize(direction=2, a=2.0_rk, b=6.0_rk))
        call surface%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        surface = surface%reverse(2)
        allocate(members(2)%geometry, source=surface%reparameterize(direction=2, a=-3.0_rk, b=5.0_rk))
        call doc%patches%publish(members, ['Member A','Member B'], assembly%kind, last, error)
        assembly%name = 'Reversed join'
        assembly%members = [last-1, last]
        assembly%joins = [multipatch_join(patch_a=last-1, side_a=2, patch_b=last, side_b=1, continuity=1, reverse=.true.)]
        id = 0
        assembly%joins(1)%patch_b = last+1
        call save_multipatch(doc%multipatches, id, assembly, error, catalog=doc%patches, diagnostic=issue)
        rejected = id==0.and.issue%get_code()==2069.and.error==issue%get_message()
        assembly%joins(1)%patch_b = last
        call save_multipatch(doc%multipatches, id, assembly, error, catalog=doc%patches, diagnostic=issue)
        call ut%test(ti)%check(name="Bad member creates no group and a corrected reversed join works", &
            group="studio_multipatch_refinement", res=rejected.and.issue%ok.and.len(error)==0.and.id==1, expected=.true.)
        ti = ti + 1
        stamp = document_undo_stamp(doc)
        call commit_multipatch_refinement(doc, id, last-1, 2, huge(1), error, changed, diagnostic=issue)
        call ut%test(ti)%check(name="An oversized elevation fails before changing either member", &
            group="studio_multipatch_refinement", &
            res=issue%get_code()==1123.and..not.changed.and.document_undo_stamp(doc)==stamp, expected=.true.)
        ti = ti + 1
        call plan_document_degree(doc,2,last-1,2,'refine',1,2,0.0_rk,accepted,bound,count_rows,error,issue)
        call ut%test(ti)%check(name="Combined refinement plans both reversed members without history", &
            group="studio_multipatch_refinement", &
            res=issue%ok.and.count_rows==2.and.accepted==1.and.document_undo_stamp(doc)==stamp,expected=.true.)
        ti = ti + 1
        call edit_document_degree(doc,2,last-1,2,'refine',1,2,0.0_rk,accepted,bound,changed,error,issue)
        call doc%patches%read_info(2, probe, 2, patch, patch_id=last)
        call ut%test(ti)%check(name="Reversed join splits the opposite interval at its own midpoint", &
            group="studio_multipatch_refinement", res=issue%ok.and.changed.and.accepted==1.and.patch%degree(2)==2.and. &
            knot_count(patch,1.0_rk)==1.and.doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti = ti + 1
        call undo_document_edit(doc, undone)
        call ut%test(ti)%check(name="One Undo restores both degrees and spans", group="studio_multipatch_refinement", &
            res=undone%changed.and.document_undo_stamp(doc)==stamp,expected=.true.)
        ti = ti + 1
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
        call doc%patches%read_info(2, probe, 2, patch, patch_id=last)
        call ut%test(ti)%check(name="Opposite knot maps into its physical parameter interval", &
            group="studio_multipatch_refinement", &
            res=knot_count(patch, 3.0_rk), expected=1)
        ti = ti + 1
        call undo_document_edit(doc, undone)
        call ut%test(ti)%check(name="Joined refinement consumes one Undo", group="studio_multipatch_refinement", &
            res=undone%changed .and. document_undo_stamp(doc)==stamp, expected=.true.)
        ti = ti + 1
        call doc%patches%read_info(2, probe, 2, patch, patch_id=last)
        call ut%test(ti)%check(name="Undo removes the propagated knot", group="studio_multipatch_refinement", &
            res=knot_count(patch, 3.0_rk), expected=0)
        ti = ti + 1
        redone = redo_document_edit(doc, error)
        call ut%test(ti)%check(name="Joined refinement can be redone", group="studio_multipatch_refinement", &
            res=redone, expected=.true.)
        ti = ti + 1
        call doc%patches%read_info(2, probe, 2, patch, patch_id=last)
        call ut%test(ti)%check(name="Redo restores the propagated knot", group="studio_multipatch_refinement", &
            res=knot_count(patch, 3.0_rk), expected=1)
        ti = ti + 1
        stamp=document_undo_stamp(doc)
        call commit_patch_range(doc,2,last-1,2,3.0_rk,3.0_rk,.true.,child,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name="An assembly split creates the propagated children and joins", &
            group="studio_multipatch_refinement", &
            res=child==last+1.and.doc%patches%patch_count(2)==last+2.and.size(doc%multipatches%groups(id)%definition%joins)==4 &
                .and.doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undone)
        call ut%test(ti)%check(name="One Undo restores both unsplit surfaces and topology",group="studio_multipatch_refinement", &
            res=undone%changed.and.document_undo_stamp(doc)==stamp.and.doc%patches%patch_count(2)==last.and. &
                size(doc%multipatches%groups(id)%definition%joins)==1.and.doc%multipatches%groups(id)%validation%valid, &
                expected=.true.)
        ti=ti+1
        redone=redo_document_edit(doc,error)
        call ut%test(ti)%check(name="One Redo restores the complete split assembly",group="studio_multipatch_refinement", &
            res=redone.and.doc%patches%patch_count(2)==last+2.and.size(doc%multipatches%groups(id)%definition%members)==4.and. &
                doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti=ti+1
        call check_swapped_refinement(ut,ti)
    end subroutine run_multipatch_refine_tests

    subroutine check_swapped_refinement(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_document_t) :: doc
        type(volume) :: solid
        type(studio_native_patch) :: members(2)
        type(multipatch_draft) :: pair
        type(document_undo_result_t) :: undone
        type(single_patch_info) :: patch
        type(debug) :: issue
        integer :: i,id,last,accepted
        integer(int64) :: stamp
        real(rk) :: xyz(8,3),bound
        character(:),allocatable :: error
        logical :: changed

        do i=0,7
            xyz(i+1,:)=real([ibits(i,0,1),ibits(i,1,1),ibits(i,2,1)],rk)
        end do
        call solid%define(counts=[2,2,2],points=xyz)
        allocate(members(1)%geometry,source=solid)
        xyz(:,1)=xyz(:,1)+1
        xyz(:,2:3)=xyz(:,[3,2])
        call solid%define(counts=[2,2,2],points=xyz)
        allocate(members(2)%geometry,source=solid)
        call doc%patches%publish(members,['Left ','Right'],pair%kind,last,error)
        pair%name='Swapped face'
        pair%members=[last-1,last]
        pair%joins=[multipatch_join(patch_a=last-1,side_a=2,patch_b=last,side_b=1,continuity=1,swap=.true.)]
        id=0
        call save_multipatch(doc%multipatches,id,pair,error,catalog=doc%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        stamp=document_undo_stamp(doc)
        call edit_document_degree(doc,3,last-1,2,'refine',1,3,0.0_rk,accepted,bound,changed,error,issue)
        call doc%patches%read_info(3,[0.5_rk,0.5_rk,0.5_rk],3,patch,patch_id=last)
        call ut%test(ti)%check(name="A swapped face maps V elevation and subdivision to W only", &
            group="studio_multipatch_refinement", &
            res=issue%ok.and.changed.and.accepted==1.and.all(patch%degree==[1,1,2]).and.all(patch%controls==[2,2,5]).and. &
            doc%multipatches%groups(id)%validation%valid,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undone)
        call ut%test(ti)%check(name="Undo restores both volumes on the swapped face",group="studio_multipatch_refinement", &
            res=undone%changed.and.document_undo_stamp(doc)==stamp,expected=.true.)
        ti=ti+1
    end subroutine check_swapped_refinement

    integer function knot_count(patch, knot)
        type(single_patch_info), intent(in) :: patch
        real(rk), intent(in) :: knot
        knot_count = -1
        if (patch%valid .and. allocated(patch%knots)) knot_count = count(abs(patch%knots-knot) < 1.0e-12_rk)
    end function knot_count

end module test_studio_multipatch_refine
