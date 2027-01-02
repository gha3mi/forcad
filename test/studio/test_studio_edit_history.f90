module test_studio_edit_history
    use test_studio_checks, only: require_result, setup_failed
    use forunittest, only: unit_tests
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use forcad_core, only: rk
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_patch, only: single_patch_controls
    use forcad_studio_edit_history, only: undo_document_edit, redo_document_edit, document_can_redo, document_undo_stamp, &
        document_undo_result_t
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none(type, external)
    private
    integer, parameter, public :: edit_history_checks = 75
    character(*), parameter :: check_group = 'studio_edit_history'
    public :: run_edit_history_tests

contains

    subroutine check_linked_history(ut,ti,output_dir)
        use forcad_studio_dimensions, only: dimension_edit,resolve_fields
        use forcad_studio_parametric, only: create_design_patch,edit_dimension,dimension_ids
        use forcad_studio_core_primitives, only: rectangle_shape
        use forcad_studio_core_create, only: extrude_operation
        use forcad_studio_units, only: unit_mm
        use forcad_studio_document, only: commit_document_deletion
        use forcad_studio_coordinate_frames, only: frame_collection
        use forcad_studio_project_merge, only: merge_studio_document
        use forcad_studio_scene, only: set_studio_material,get_studio_material,scene_patch_appearance,restore_patch_appearance
        use forcad_studio_materials, only: material_slots
        use forcad_studio_property_stream, only: appearance_fields
        use forcad_studio_selection, only: selection_target_t,selection_patch
        use forcad_core, only: frame_t => frame
        use fordebug, only: debug
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: output_dir
        character(*),parameter :: group='studio_edit_history'
        type(debug) :: issue
        type(studio_document_t) :: doc,clip
        type(dimension_edit) :: sheet,extrusion
        type(frame_t) :: base
        type(frame_collection) :: next
        type(single_patch_controls) :: initial,after
        type(document_undo_result_t) :: undo
        character(:),allocatable :: error
        real(rk) :: values(2)
        integer(int64) :: stamp,revision
        integer,allocatable :: ids(:)
        integer :: width,height,face,solid,id,i,rgb(3),opacity,metallic,roughness
        integer :: fields(appearance_fields)
        logical :: changed

        call doc%set_directory(output_dir)
        doc%model_unit=unit_mm
        clip%model_unit=unit_mm
        clip%show_templates=.false.
        doc%show_templates=.false.
        base%axes=reshape([1,0,0,0,0,1,0,-1,0],[3,3])
        if (.not. require_result(ut, ti, check_group, 'Verify a tilted working frame', &
            doc%frames%append('Tilt',base))) return
        associate(c=>doc%patches)
            face=c%patch_count(2)+1
            solid=c%patch_count(3)+1
            sheet%shape=rectangle_shape
            sheet%kind=2
            sheet%variant=face
            sheet%frame_index=1
            sheet%base=base
            sheet%placement%origin=[1,2,3]
            call resolve_fields(c%design,unit_mm,2,face,['Width ','Height'],[character(18)::'Width=20','Height=2*Width'], &
                unit_mm,sheet%fields,values,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call create_design_patch(c,sheet,'Sheet',error)
            if (setup_failed(ut, ti, check_group, error)) return
            width=c%design%model%id('Width')
            height=c%design%model%id('Height')
            extrusion%shape=-extrude_operation
            extrusion%kind=3
            extrusion%variant=solid
            extrusion%source=c%linked_feature(2,face)
            extrusion%axis=[0,0,1]
            call resolve_fields(c%design,unit_mm,3,solid,['Depth'],['Depth=5'],unit_mm,extrusion%fields,values(:1),error)
            if (setup_failed(ut, ti, check_group, error)) return
            call create_design_patch(c,extrusion,'Solid',error)
            if (setup_failed(ut, ti, check_group, error)) return
            call doc%mark_saved()
            stamp=document_undo_stamp(doc)
            revision=c%patch_revision(3,solid)
            call edit_dimension(doc,height,'Width/0',unit_mm,changed,error,diagnostic=issue)
            call ut%test(ti)%check(name='Bad formula preserves cause, native revision and Undo',group=group, &
                res=issue%get_code()==1615.and.issue%get_location()=='evaluate_expression'.and..not.changed.and. &
                c%patch_revision(3,solid)==revision.and.document_undo_stamp(doc)==stamp,expected=.true.)
            ti=ti+1
            call edit_dimension(doc,height,'Width+Width',unit_mm,changed,error,diagnostic=issue)
            call ut%test(ti)%check(name='Formula-only edits dirty the design and preserve the solid',group=group, &
                res=issue%ok.and.changed.and.doc%modified().and.c%patch_revision(3,solid)==revision,expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            call ut%test(ti)%check(name='Formula Undo returns exactly to the saved state',group=group, &
                res=undo%changed.and..not.doc%modified().and.document_undo_stamp(doc)==stamp,expected=.true.)
            ti=ti+1
            changed=redo_document_edit(doc,error)
            call ut%test(ti)%check(name='Formula Redo leaves native revisions unchanged',group=group, &
                res=changed.and.doc%modified().and.c%patch_revision(3,solid)==revision,expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            call c%read_controls(3,initial,solid)
            next=doc%frames
            next%entries(1)%placement%origin=base%vector_to_world([0,0,5]*1.0_rk)
            changed=doc%commit_frames(next,'Move frame',error)
            if (setup_failed(ut, ti, check_group, error)) return
            call c%read_controls(3,after,solid)
            call ut%test(ti)%check(name='5 mm along local Z moves all dependent solid controls',group=group, &
                res=changed.and.maxval(abs(after%points-initial%points-spread([0,-5,0],2,size(initial%points,2))))<1.0e-10_rk, &
                expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            call ut%test(ti)%check(name='Frame and all linked results undo as one edit',group=group, &
                res=undo%changed.and..not.doc%modified().and.document_undo_stamp(doc)==stamp,expected=.true.)
            ti=ti+1
            changed=redo_document_edit(doc,error)
            call c%read_controls(3,initial,solid)
            call ut%test(ti)%check(name='Frame Redo restores placement, geometry and bindings',group=group, &
                res=changed.and.doc%frames%equivalent(next).and.all(initial%points==after%points).and.c%linked_feature(3,solid)>0, &
                expected=.true.)
            ti=ti+1
            stamp=document_undo_stamp(doc)
            changed=doc%commit_frames(next,'Unchanged frame')
            call commit_document_deletion(doc,reshape([2,face],[2,1]),[integer::],[integer::],error)
            call ut%test(ti)%check(name='No-op frame and rejected source removal preserve history',group=group, &
                res=changed.and.index(error,'Detach')>0.and.document_undo_stamp(doc)==stamp.and.c%patch_available(2,face), &
                expected=.true.)
            ti=ti+1
            call c%detach_feature(3,solid,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call commit_document_deletion(doc,reshape([2,face],[2,1]),[integer::],[integer::],error)
            call ut%test(ti)%check(name='Detached solid survives removal of its source',group=group, &
                res=len(error)==0.and.c%linked_feature(3,solid)==0.and..not.c%patch_available(2,face),expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            call undo_document_edit(doc,undo)
            call ut%test(ti)%check(name='Undo deletion and detach restores both links',group=group, &
                res=document_undo_stamp(doc)==stamp.and.c%linked_feature(3,solid)>0.and.c%linked_feature(2,face)>0,expected=.true.)
            ti=ti+1
            call commit_document_deletion(doc,reshape([2,face,3,solid],[2,2]),[integer::],[integer::],error)
            if (setup_failed(ut, ti, check_group, error)) return
            call undo_document_edit(doc,undo)
            changed=redo_document_edit(doc,error)
            call ut%test(ti)%check(name='Deleting profile and result together replays atomically',group=group, &
                res=changed.and..not.c%patch_available(2,face).and..not.c%patch_available(3,solid),expected=.true.)
            ti=ti+1
            call undo_document_edit(doc,undo)
            changed=merge_studio_document(clip,doc,error,[selection_target_t(selection_patch,solid,3)])
            if (setup_failed(ut, ti, check_group, error, changed)) return
            call clip%clear_history()
            call dimension_ids(clip%patches,3,solid,ids)
            call ut%test(ti)%check(name='Solid-only copy keeps inputs without a visible profile',group=group, &
                res=size(ids)==3.and..not.clip%patches%patch_available(2,face),expected=.true.)
            ti=ti+1
            id=0
            do i=1,size(ids)
                if(index(clip%patches%design%model%name(ids(i)),'Width')>0)id=ids(i)
            end do
            call edit_dimension(clip,id,'30',unit_mm,changed,error)
            call clip%patches%read_controls(3,after,solid)
            call ut%test(ti)%check(name='Editing copied upstream inputs updates the private profile only',group=group, &
                res=changed.and.maxval(after%points(1,:))-minval(after%points(1,:))==30,expected=.true.)
            ti=ti+1
            call set_studio_material(clip%scene,3,solid,[22,163,242],195,0,45)
            allocate(doc%scene%library%items(1),clip%scene%library%items(2))
            doc%scene%library%items(1)%name='Trim'
            doc%scene%library%items(1)%value%rgb=[34,60,81]
            clip%scene%library%items(1)%name='Trim'
            clip%scene%library%items(1)%value%rgb=[232,115,91]
            clip%scene%library%items(2)%name='Unused'
            clip%scene%library%items(2)%value%rgb=[33,74,111]
            fields=scene_patch_appearance(clip%scene,3,solid)
            fields(9)=1
            fields(14)=1
            call restore_patch_appearance(clip%scene,3,solid,fields)
            changed=merge_studio_document(doc,clip,error)
            if (setup_failed(ut, ti, check_group, error, changed)) return
            call undo_document_edit(doc,undo)
            call ut%test(ti)%check(name='Merge Undo keeps the original material library',group=group, &
                res=material_slots(doc%scene%library)==1.and.doc%scene%library%items(1)%name=='Trim'.and. &
                    all(doc%scene%library%items(1)%value%rgb==[34,60,81]),expected=.true.)
            ti=ti+1
            call ut%test(ti)%check(name='Merge Undo removes only the copied design branch',group=group, &
                res=document_undo_stamp(doc)==stamp.and.c%linked_feature(3,solid+1)==0.and.c%linked_feature(3,solid)>0, &
                expected=.true.)
            ti=ti+1
            changed=redo_document_edit(doc,error)
            if (setup_failed(ut, ti, check_group, error, changed)) return
            call get_studio_material(doc%scene,3,solid+1,rgb,opacity,metallic,roughness)
            fields=scene_patch_appearance(doc%scene,3,solid+1)
            call ut%test(ti)%check(name='Two transferred faces share one new material after Redo',group=group, &
                res=fields(9)==2.and.fields(14)==2.and.material_slots(doc%scene%library)==2,expected=.true.)
            ti=ti+1
            if (.not. require_result(ut, ti, check_group, 'Verify only the referenced material to transfer', &
                material_slots(doc%scene%library) == 2)) return
            call ut%test(ti)%check(name='Name conflicts are resolved without changing the imported finish',group=group, &
                res=doc%scene%library%items(2)%name/='Trim'.and.all(doc%scene%library%items(2)%value%rgb==[232,115,91]), &
                expected=.true.)
            ti=ti+1
            call ut%test(ti)%check(name='Merge Redo restores the transferred finish',group=group, &
                res=all(rgb==[22,163,242]).and.opacity==195.and.metallic==0.and.roughness==45,expected=.true.)
            ti=ti+1
            revision=c%patch_revision(3,solid+1)
            call edit_dimension(doc,width,'25',unit_mm,changed,error)
            call ut%test(ti)%check(name='Merge Redo restores an independent editable feature',group=group, &
                res=changed.and.c%linked_feature(3,solid+1)>0.and.c%patch_revision(3,solid+1)==revision,expected=.true.)
            ti=ti+1
            call c%add(2,face,'Offset sheet',id,error,[2.0_rk,3.0_rk,4.0_rk])
            if (setup_failed(ut, ti, check_group, error)) return
            call dimension_ids(c,2,id,ids)
            do i=1,size(ids)
                if(index(c%design%model%name(ids(i)),'Width')>0)exit
            end do
            if (.not. require_result(ut, ti, check_group, 'Verify a copied width', &
                i <= size(ids))) return
            call edit_dimension(doc,ids(i),'35',unit_mm,changed,error)
            call c%read_controls(2,initial,face)
            call c%read_controls(2,after,id)
            call ut%test(ti)%check(name='Rotated copy keeps its world offset and independent driver',group=group, &
                res=changed.and.norm2(after%points(:,1)-initial%points(:,1)-[2,3,4])<1.0e-10_rk.and. &
                maxval(after%points(1,:))-minval(after%points(1,:))==35.and. &
                maxval(initial%points(1,:))-minval(initial%points(1,:))==25,expected=.true.)
            ti=ti+1
            changed=merge_studio_document(clip,doc,error,[selection_target_t(selection_patch,face,2), &
                selection_target_t(selection_patch,solid,3)])
            if (setup_failed(ut, ti, check_group, error, changed)) return
            call dimension_ids(clip%patches,2,face,ids)
            id=clip%patches%linked_feature(3,solid+1)
            call ut%test(ti)%check(name='Copied pair shares one independent profile definition',group=group, &
                res=id>0.and.clip%patches%design%links(id)%source==clip%patches%linked_feature(2,face),expected=.true.)
            ti=ti+1
        end associate
        call clip%clear_history()
        call check_saved_design(ut,ti,output_dir,doc,face,solid)
        call doc%clear_history()
    end subroutine check_linked_history

    subroutine check_saved_design(ut,ti,folder,doc,face,solid)

        use forcad_studio_project_file, only: save_project_document,open_project_document
        use forcad_studio_fortran_export, only: export_project_fortran
        use forcad_studio_coordinate_frames, only: frame_collection
        use forcad_studio_parametric, only: edit_dimension,dimension_ids
        use forcad_studio_units, only: unit_mm
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: folder
        type(studio_document_t),intent(inout) :: doc
        integer,intent(in) :: face,solid
        character(*),parameter :: group='studio_project_file'
        type(studio_document_t) :: loaded
        type(single_patch_controls) :: initial,after
        type(document_undo_result_t) :: undo
        type(frame_collection) :: next
        character(:),allocatable :: path,error,source
        integer,allocatable :: ids(:)
        integer :: width,depth,unit,n
        integer(int64) :: revision
        logical :: changed

        path=folder//'linked.fcad'
        call doc%patches%rename(2,face,'Renamed profile',error)
        if (setup_failed(ut, ti, check_group, error)) return
        width=doc%patches%design%model%id('Width')
        call save_project_document(doc,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(c=>loaded%patches)
            call dimension_ids(c,3,solid,ids)
            call ut%test(ti)%check(name='Reopen binds the original drivers by ID after a rename',group=group, &
                res=size(ids)==3.and.any(ids==width).and.c%linked_feature(3,solid)==doc%patches%linked_feature(3,solid) &
                    .and.c%patch_name(2,face)=='Renamed profile'.and..not.loaded%modified(),expected=.true.)
            ti=ti+1
            call dimension_ids(c,3,solid+1,ids)
            call ut%test(ti)%check(name='Private copied inputs stay independent after reopening',group=group, &
                res=size(ids)==3.and..not.any(ids==width),expected=.true.)
            ti=ti+1
            call c%read_controls(3,initial,solid)
            revision=c%patch_revision(3,solid+1)
            call edit_dimension(loaded,width,'30',unit_mm,changed,error)
            call c%read_controls(3,after,solid)
            call ut%test(ti)%check(name='Reopened expression rebuilds the tilted solid and skips its copy',group=group, &
                res=changed.and.maxval(after%points(3,:))-minval(after%points(3,:))==60.and. &
                    c%patch_revision(3,solid+1)==revision,expected=.true.)
            ti=ti+1
            call undo_document_edit(loaded,undo)
            call c%read_controls(3,after,solid)
            call ut%test(ti)%check(name='One Undo returns to the reopened saved design',group=group, &
                res=undo%changed.and.same_controls(initial,after).and..not.loaded%modified(),expected=.true.)
            ti=ti+1
            next=loaded%frames
            next%entries(1)%placement%origin(1)=5
            changed=loaded%commit_frames(next,'Move reopened frame',error)
            call c%read_controls(3,after,solid)
            call ut%test(ti)%check(name='A document frame still drives reloaded features',group=group, &
                res=changed.and.all(after%points(1,:)==initial%points(1,:)+5),expected=.true.)
            ti=ti+1

            call export_project_fortran(loaded,folder//'linked.f90',error)
            if (setup_failed(ut, ti, check_group, error)) return
            call read_source(folder//'linked.f90')
            call ut%test(ti)%check(name='Fortran export keeps formulas, placements and profile references',group=group, &
                res=index(source,'2*Width')>0.and.index(source,'call design%set_parameter')>0.and. &
                    index(source,'call design%extrude')>0.and.index(source,'call design%move')>0.and. &
                    index(source,'call build_volume_')==0.and.index(source,'use studio_')==0,expected=.true.)
            ti=ti+1

            call c%detach_feature(2,face,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call save_project_document(loaded,path,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call open_project_document(loaded,path,error)
            if (setup_failed(ut, ti, check_group, error)) return
            depth=c%design%model%id('Depth')
            call ut%test(ti)%check(name='Pruning unused inputs preserves dimension and feature IDs',group=group, &
                res=c%design%persistent_id(depth)==doc%patches%design%model%id('Depth').and. &
                    c%design%persistent_id(c%linked_feature(3,solid))==doc%patches%linked_feature(3,solid),expected=.true.)
            ti=ti+1
            call ut%test(ti)%check(name='Reopened design resolves stable ids and rejects discarded inputs',group=group, &
                res=c%design%local_handle(doc%patches%design%model%id('Depth'))==depth.and. &
                    c%design%local_handle(doc%patches%design%model%id('Width'))==0,expected=.true.)
            ti=ti+1
            call edit_dimension(loaded,depth,'8',unit_mm,changed,error)
            call c%read_controls(3,after,solid)
            call ut%test(ti)%check(name='Fixed profile supports linked extrusion after reopening',group=group, &
                res=changed.and.c%linked_feature(2,face)==0.and.c%design%model%id('Width')==0.and. &
                    maxval(after%points(2,:))-minval(after%points(2,:))==8,expected=.true.)
            ti=ti+1
            call export_project_fortran(loaded,folder//'fixed.f90',error)
            if (setup_failed(ut, ti, check_group, error)) return
            call read_source(folder//'fixed.f90')
            call ut%test(ti)%check(name='Export uses an exact fixed input and an editable depth',group=group, &
                res=index(source,'call design%add_snapshot')>0.and.index(source,'call design%extrude')>0,expected=.true.)
            ti=ti+1

            initial=after
            initial%points(1,1)=initial%points(1,1)+0.25_rk
            call c%commit_controls(3,initial,changed,error,solid)
            if (.not. require_result(ut, ti, check_group, 'Verify an independent control edit', &
                changed)) return
            call save_project_document(loaded,path,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call open_project_document(loaded,path,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call c%read_controls(3,after,solid)
            call ut%test(ti)%check(name='Direct edits reopen exactly and stay detached from stale links',group=group, &
                res=c%linked_feature(3,solid)==0.and.same_controls(initial,after).and.c%linked_feature(3,solid+1)>0,expected=.true.)
            ti=ti+1

            open(newunit=unit,file=path,access='stream',form='unformatted',status='old',action='readwrite')
            inquire(unit,size=n)
            deallocate(source)
            allocate(character(n)::source)
            read(unit)source
            n=index(source,'ForCAD design')
            if (.not. require_result(ut, ti, check_group, 'Verify a Core checkpoint', &
                n > 0)) return
            write(unit,pos=n)'!'
            close(unit)
            revision=c%patch_revision(3,solid)
            call open_project_document(loaded,path,error)
            call ut%test(ti)%check(name='Corrupt graph leaves the active document intact',group=group, &
                res=len(error)>0.and.c%patch_revision(3,solid)==revision.and.c%linked_feature(3,solid+1)>0,expected=.true.)
            ti=ti+1
        end associate
        call loaded%clear_history()
    contains
        subroutine read_source(file)
            character(*),intent(in) :: file
            if(allocated(source))deallocate(source)
            open(newunit=unit,file=file,access='stream',form='unformatted',status='old',action='read')
            inquire(unit,size=n)
            allocate(character(n)::source)
            read(unit)source
            close(unit)
        end subroutine read_source
    end subroutine check_saved_design

    subroutine run_edit_history_tests(ut, ti, output_dir)
        use fordebug, only: debug
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir

        character(14), parameter :: names(3) = [character(14) :: "Fixture curve", "Fixture sheet", "Fixture solid"]
        type(studio_document_t) :: doc, other
        type(single_patch_controls) :: original, edited, readback
        type(document_undo_result_t) :: undone
        type(debug) :: diagnostic
        integer(int64) :: before, independent
        integer :: rank, id, other_id
        logical :: changed, redone
        character(:), allocatable :: error

        call check_linked_history(ut,ti,output_dir)
        call doc%set_directory(output_dir)
        call other%patches%add(1, 1,'Independent curve', other_id, error)
        independent = document_undo_stamp(other)
        do rank = 1, 3
            call doc%patches%add(rank, 1, trim(names(rank)), id, error)
            if (setup_failed(ut, ti, check_group, error)) return
            call doc%patches%read_controls(rank, original, id)
            if (.not. require_result(ut, ti, check_group, 'Read edited patch controls', &
                original%valid)) return
            before = document_undo_stamp(doc)
            call doc%patches%commit_controls(rank, original, changed, error, patch_id=id, diagnostic=diagnostic)
            call ut%test(ti)%check(name="An unchanged control net leaves history untouched", group="studio_edit_history", &
                res=diagnostic%ok .and. .not.changed .and. len(error)==0 .and. document_undo_stamp(doc)==before, expected=.true.)
            ti = ti + 1
            edited = original
            edited%points(3,1) = original%points(3,1) + 0.25_rk
            edited%weights(size(edited%weights)) = 0.0_rk
            call doc%patches%commit_controls(rank, edited, changed, error, patch_id=id, diagnostic=diagnostic)
            call doc%patches%read_controls(rank, readback, id)
            call ut%test(ti)%check(name="A rejected weight rolls back the coordinate edit", group="studio_edit_history", &
                res=.not.changed .and. diagnostic%get_code()==1003 .and. error==diagnostic%get_message() .and. &
                document_undo_stamp(doc)==before .and. same_controls(readback,original), &
                expected=.true.)
            ti = ti + 1
            edited = original
            edited%points(2,1) = ieee_value(0.0_rk,ieee_quiet_nan)
            call doc%patches%commit_controls(rank, edited, changed, error, patch_id=id, diagnostic=diagnostic)
            call doc%patches%read_controls(rank, readback, id)
            call ut%test(ti)%check(name="A nonfinite coordinate cannot enter history", group="studio_edit_history", &
                res=.not.changed .and. diagnostic%get_code()==1007 .and. error==diagnostic%get_message() .and. &
                document_undo_stamp(doc)==before .and. same_controls(readback,original), &
                expected=.true.)
            ti = ti + 1
            edited = original
            edited%weights = original%weights(2:)
            call doc%patches%commit_controls(rank, edited, changed, error, patch_id=id, diagnostic=diagnostic)
            call ut%test(ti)%check(name="An incomplete weight vector keeps the core count error", group="studio_edit_history", &
                res=.not.changed .and. diagnostic%get_code()==1002 .and. error==diagnostic%get_message() .and. &
                document_undo_stamp(doc)==before, expected=.true.)
            ti = ti + 1
            edited = original
            edited%weights(1) = 1.6_rk
            edited%points(3, 1) = original%points(3, 1) + 0.25_rk
            call doc%patches%commit_controls(rank, edited, changed, error, patch_id=id, diagnostic=diagnostic)
            call ut%test(ti)%check(name="Control point and weight edit accepted", group="studio_edit_history", &
                res=diagnostic%ok .and. changed .and. len(error)==0, expected=.true.)
            ti = ti + 1
            call doc%patches%read_controls(rank, readback, id)
            call ut%test(ti)%check(name="Applied control net", group="studio_edit_history", &
                res=same_controls(readback, edited), expected=.true.)
            ti = ti + 1
            call undo_document_edit(doc, undone)
            call ut%test(ti)%check(name="One Undo restores the previous history position", group="studio_edit_history", &
                res=undone%changed .and. document_undo_stamp(doc)==before, expected=.true.)
            ti = ti + 1
            call doc%patches%read_controls(rank, readback, id)
            call ut%test(ti)%check(name="Undo restores coordinates and weights", group="studio_edit_history", &
                res=same_controls(readback, original), expected=.true.)
            ti = ti + 1
            call ut%test(ti)%check(name="Undo preserves the edited patch", group="studio_edit_history", &
                res=doc%patches%patch_available(rank, id), expected=.true.)
            ti = ti + 1
            redone = redo_document_edit(doc, error)
            call doc%patches%read_controls(rank, readback, id)
            call ut%test(ti)%check(name="Redo restores exactly the edited net", group="studio_edit_history", &
                res=redone .and. same_controls(readback, edited), expected=.true.)
            ti = ti + 1
            call undo_document_edit(doc, undone)
            call doc%patches%rename(rank, id,'Renamed '//trim(names(rank)), error)
            if (setup_failed(ut, ti, check_group, error)) return
            call ut%test(ti)%check(name="A new edit discards the old Redo branch", group="studio_edit_history", &
                res=document_can_redo(doc), expected=.false.)
            ti = ti + 1
        end do
        call ut%test(ti)%check(name="Editing one document preserves the other history", group="studio_edit_history", &
            res=document_undo_stamp(other)==independent, expected=.true.)
        ti = ti + 1
    end subroutine run_edit_history_tests

    logical function same_controls(first, second) result(equal)
        type(single_patch_controls), intent(in) :: first, second
        equal = .false.
        if (.not.first%valid .or. .not.second%valid) return
        if (any(shape(first%points)/=shape(second%points)) .or. size(first%weights)/=size(second%weights)) return
        equal = all(abs(first%points-second%points)<1.0e-12_rk) .and. all(abs(first%weights-second%weights)<1.0e-12_rk)
    end function same_controls

end module test_studio_edit_history
