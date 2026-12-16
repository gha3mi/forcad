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

    subroutine check_linked_history(ut,ti,output_dir)
        use studio_dimensions, only: dimension_edit,resolve_fields
        use studio_parametric, only: create_design_patch,edit_dimension,dimension_ids
        use studio_forcad, only: rectangle_shape,extrude_operation
        use studio_units, only: unit_mm
        use studio_document, only: commit_working_frames,mark_document_saved,document_has_changes, &
            commit_document_deletion,clear_document_history
        use studio_coordinate_frames, only: frame_collection
        use studio_project_merge, only: merge_studio_document
        use studio_selection, only: selection_target_t,selection_patch
        use forcad, only: coordinate_frame
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: output_dir
        character(*),parameter :: group='studio_edit_history'
        type(studio_document_t) :: doc,clip
        type(dimension_edit) :: edit
        type(coordinate_frame) :: base
        type(frame_collection) :: next
        type(single_patch_controls) :: initial,after
        type(document_undo_result_t) :: undo
        character(:),allocatable :: error
        real(rk) :: values(2)
        integer(int64) :: stamp,revision
        integer,allocatable :: ids(:)
        integer :: width,height,face,solid,id,i
        logical :: changed

        call set_document_project_directory(doc,output_dir)
        doc%model_unit=unit_mm
        clip%model_unit=unit_mm
        clip%show_templates=.false.
        doc%show_templates=.false.
        base%axes=reshape([1,0,0,0,0,1,0,-1,0],[3,3])
        if(.not.doc%frames%append('Tilt',base))error stop 'Expected a tilted working frame'
        associate(c=>doc%patches)
            face=c%patch_count(2)+1
            solid=c%patch_count(3)+1
            edit=dimension_edit(shape=rectangle_shape,kind=2,variant=face,frame_index=1,base=base)
            edit%placement%origin=[1,2,3]
            call resolve_fields(c%design,unit_mm,2,face,['Width ','Height'],[character(18)::'Width=20','Height=2*Width'], &
                unit_mm,edit%fields,values,error)
            if(len(error)>0)error stop error
            call create_design_patch(c,edit,'Sheet',error)
            if(len(error)>0)error stop error
            width=c%design%model%id('Width')
            height=c%design%model%id('Height')
            edit=dimension_edit(shape=-extrude_operation,kind=3,variant=solid,source=c%linked_feature(2,face))
            edit%axis=[0,0,1]
            call resolve_fields(c%design,unit_mm,3,solid,['Depth'],['Depth=5'],unit_mm,edit%fields,values(:1),error)
            if(len(error)>0)error stop error
            call create_design_patch(c,edit,'Solid',error)
            if(len(error)>0)error stop error
            call mark_document_saved(doc)
            stamp=document_undo_stamp(doc)
            revision=c%patch_revision(3,solid)
            call edit_dimension(doc,height,'Width+Width',unit_mm,changed,error)
            call ut%test(ti)%check(name='A formula-only edit dirties the design without touching the solid',group=group, &
                res=changed.and.document_has_changes(doc).and.c%patch_revision(3,solid)==revision,expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            call ut%test(ti)%check(name='Formula Undo returns exactly to the saved state',group=group, &
                res=undo%changed.and..not.document_has_changes(doc).and.document_undo_stamp(doc)==stamp,expected=.true.)
            ti=ti+1
            changed=redo_document_edit(doc,error)
            call ut%test(ti)%check(name='Formula Redo leaves native revisions unchanged',group=group, &
                res=changed.and.document_has_changes(doc).and.c%patch_revision(3,solid)==revision,expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            call read_single_patch_controls(3,initial,solid,c)
            next=doc%frames
            next%entries(1)%placement%origin=base%vector_to_world([0,0,5]*1.0_rk)
            changed=commit_working_frames(doc,next,'Move frame',error)
            if(len(error)>0)error stop error
            call read_single_patch_controls(3,after,solid,c)
            call ut%test(ti)%check(name='A 5 mm local Z frame move updates every control of the dependent solid',group=group, &
                res=changed.and.maxval(abs(after%points-initial%points-spread([0,-5,0],2,size(initial%points,2))))<1.0e-10_rk,expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            call ut%test(ti)%check(name='Frame and all linked results undo as one edit',group=group, &
                res=undo%changed.and..not.document_has_changes(doc).and.document_undo_stamp(doc)==stamp,expected=.true.)
            ti=ti+1
            changed=redo_document_edit(doc,error)
            call read_single_patch_controls(3,initial,solid,c)
            call ut%test(ti)%check(name='Frame Redo restores placement, geometry and bindings',group=group, &
                res=changed.and.doc%frames%equivalent(next).and.all(initial%points==after%points).and.c%linked_feature(3,solid)>0, &
                expected=.true.)
            ti=ti+1
            stamp=document_undo_stamp(doc)
            changed=commit_working_frames(doc,next,'Unchanged frame')
            call commit_document_deletion(doc,reshape([2,face],[2,1]),[integer::],[integer::],.false.,error)
            call ut%test(ti)%check(name='No-op frame and rejected source removal preserve history',group=group, &
                res=changed.and.index(error,'Detach')>0.and.document_undo_stamp(doc)==stamp.and.c%patch_available(2,face),expected=.true.)
            ti=ti+1
            call c%detach_feature(3,solid,error)
            if(len(error)>0)error stop error
            call commit_document_deletion(doc,reshape([2,face],[2,1]),[integer::],[integer::],.false.,error)
            call ut%test(ti)%check(name='Detached solid survives removal of its source',group=group, &
                res=len(error)==0.and.c%linked_feature(3,solid)==0.and..not.c%patch_available(2,face),expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            call undo_document_edit(doc,undo)
            call ut%test(ti)%check(name='Undo deletion and detach restores both links',group=group, &
                res=document_undo_stamp(doc)==stamp.and.c%linked_feature(3,solid)>0.and.c%linked_feature(2,face)>0,expected=.true.)
            ti=ti+1
            call commit_document_deletion(doc,reshape([2,face,3,solid],[2,2]),[integer::],[integer::],.false.,error)
            if(len(error)>0)error stop error
            call undo_document_edit(doc,undo)
            changed=redo_document_edit(doc,error)
            call ut%test(ti)%check(name='Deleting profile and result together replays atomically',group=group, &
                res=changed.and..not.c%patch_available(2,face).and..not.c%patch_available(3,solid),expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            changed=merge_studio_document(clip,doc,error,[selection_target_t(selection_patch,solid,3)])
            if(.not.changed)error stop error
            call clear_document_history(clip)
            call dimension_ids(clip%patches,3,solid,ids)
            call ut%test(ti)%check(name='Copy of the solid alone retains its inputs without a visible profile',group=group, &
                res=size(ids)==3.and..not.clip%patches%patch_available(2,face),expected=.true.)
            ti=ti+1
            id=0
            do i=1,size(ids)
                if(index(clip%patches%design%model%name(ids(i)),'Width')>0)id=ids(i)
            end do
            call edit_dimension(clip,id,'30',unit_mm,changed,error)
            call read_single_patch_controls(3,after,solid,clip%patches)
            call ut%test(ti)%check(name='Editing copied upstream inputs updates the private profile only',group=group, &
                res=changed.and.maxval(after%points(1,:))-minval(after%points(1,:))==30,expected=.true.)
            ti=ti+1
            changed=merge_studio_document(doc,clip,error)
            if(.not.changed)error stop error
            call undo_document_edit(doc,undo)
            call ut%test(ti)%check(name='Merge Undo removes only the copied design branch',group=group, &
                res=document_undo_stamp(doc)==stamp.and.c%linked_feature(3,solid+1)==0.and.c%linked_feature(3,solid)>0,expected=.true.)
            ti=ti+1
            changed=redo_document_edit(doc,error)
            if(.not.changed)error stop error
            revision=c%patch_revision(3,solid+1)
            call edit_dimension(doc,width,'25',unit_mm,changed,error)
            call ut%test(ti)%check(name='Merge Redo restores an independent editable feature',group=group, &
                res=changed.and.c%linked_feature(3,solid+1)>0.and.c%patch_revision(3,solid+1)==revision,expected=.true.)
            ti=ti+1
            call add_single_patch(2,face,'Offset sheet',id,error,[2.0_rk,3.0_rk,4.0_rk],c)
            if(len(error)>0)error stop error
            call dimension_ids(c,2,id,ids)
            do i=1,size(ids)
                if(index(c%design%model%name(ids(i)),'Width')>0)exit
            end do
            if(i>size(ids))error stop 'Expected a copied width'
            call edit_dimension(doc,ids(i),'35',unit_mm,changed,error)
            call read_single_patch_controls(2,initial,face,c)
            call read_single_patch_controls(2,after,id,c)
            call ut%test(ti)%check(name='Duplicate retains a world offset and an independent driver on rotated axes',group=group, &
                res=changed.and.norm2(after%points(:,1)-initial%points(:,1)-[2,3,4])<1.0e-10_rk.and. &
                maxval(after%points(1,:))-minval(after%points(1,:))==35.and. &
                maxval(initial%points(1,:))-minval(initial%points(1,:))==25,expected=.true.)
            ti=ti+1
            changed=merge_studio_document(clip,doc,error,[selection_target_t(selection_patch,face,2), &
                selection_target_t(selection_patch,solid,3)])
            if(.not.changed)error stop error
            call dimension_ids(clip%patches,2,face,ids)
            id=clip%patches%linked_feature(3,solid+1)
            call ut%test(ti)%check(name='Copied pair shares one independent profile definition',group=group, &
                res=id>0.and.clip%patches%design%links(id)%source==clip%patches%linked_feature(2,face),expected=.true.)
            ti=ti+1
        end associate
        call clear_document_history(clip)
        call clear_document_history(doc)
    end subroutine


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

        call check_linked_history(ut,ti,output_dir)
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
