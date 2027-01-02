module test_studio_construction_edits
    use test_studio_checks, only: check_result, require_result, setup_failed, fail_case
    use forcad_studio_state, only: studio_t, initialize_state
    use forcad_studio_operations, only: execute_operation
    use fordebug, only: debug
    use forcad_core, only: frame_t => frame, volume_t => volume, lattice_t => lattice, surface_t => surface, rk, &
        transform_t => transform
    use qt, only: QJsonArray, QJsonDocument, QJsonDocument_fromJson, QJsonObject, QJsonValue
    use forcad_studio_patch, only: scene_transform_step, scene_rotate, scene_translate
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit, redo_document_edit, &
        document_undo_stamp
    use forcad_studio_mcp_effects, only: studio_tool_effect, studio_tool_result_effect
    use forcad_studio_mcp_construction, only: preview_model, build_model, construct_existing
    use forunittest, only: unit_tests
    use forcad_studio_core_primitives, only: box_shape, rectangle_shape
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_document, only: studio_document_t, record_document_properties, move_studio_document
    use forcad_studio_project_file, only: reset_project_document, save_project_document, open_project_document
    use forcad_studio_selection, only: selection_target_t, selection_patch, pick_face, pick_edge
    use forcad_studio_patch_groups, only: extend_assembly_face
    use forcad_studio_geometry_ops, only: commit_document_transform
    use forcad_studio_mcp_inspection, only: query_closest_point, default_scene_page
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_labels, only: integer_text
    use forcad_studio_boundary_ops, only: publish_boundary_feature
    use forcad_studio_ui, only: build_ui, new_studio_project
    use forcad_studio_mcp_schema, only: studio_mcp_catalog, studio_mcp_tool_schema, studio_mcp_valid_arguments
    implicit none(type, external)
    private

    public :: check_working_frames, check_nurbs_construction, check_picked_fill, check_extension_review

    character(*), parameter :: check_group = 'studio_construction_edits'

contains

    subroutine check_working_frames(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),target :: state
        type(studio_document_t) :: project,restored
        type(frame_t) :: frame,identity
        type(transform_t) :: transform
        class(*),allocatable :: geom
        type(lattice_t) :: lattice
        real(rk),allocatable :: controls(:,:),evaluated(:,:),handles(:,:)
        type(scene_transform_step) :: steps(2)
        integer(int64) :: before
        type(QJsonArray) :: positions
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        integer :: rank,id
        real(rk),parameter :: origin(3)=[5,3,-2],zero(3)=0,xyz(3)=[2,4,8]
        real(rk) :: actual(3)
        logical :: ok
        character(:),allocatable :: file
        call initialize_state(state)
        file=output_dir//'working-frames.fcad'
        call reset_project_document(project,.false.)
        call project%set_directory(output_dir)
        call project%mark_saved()
        call frame%define(origin,[1.0_rk,0.0_rk,1.0_rk],[-1.0_rk,0.0_rk,1.0_rk],ok)
        call check_result(ut, ti, check_group, 'Define a tilted working frame', ok)
        call check_result(ut, ti, check_group, &
            'Frame history', record_document_properties(project,'Create frame',frames=.true.))
        call check_result(ut, ti, check_group, 'Register the named frame', project%frames%append('Flange',frame))
        call check_result(ut, ti, check_group, 'Frame edits mark the project as changed', project%modified())
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, &
            'Undo frame', undone%changed .and. project%frames%count()==0 .and. .not.project%modified())
        call check_result(ut, ti, check_group, 'Redo frame', redo_document_edit(project))
        call construct_studio_primitive(box_shape,'Flange block',zero,xyz,rank,id,error,project%patches,frame=frame)
        if (setup_failed(ut, ti, check_group, error)) return
        call project%patches%copy_geometry(rank,id,geom)
        select type(geom)
        type is(volume_t)
            actual=geom%evaluate([1.0_rk,1.0_rk,1.0_rk])
            call check_result(ut, ti, check_group, &
                'Tilted box dimensions', maxval(abs(frame%point_to_local(actual)-xyz))<=1.0e-10_rk)
        class default
            call fail_case(ut, ti, check_group, 'Missing box')
            return
        end select
        transform%offset=frame%vector_to_world([0.0_rk,0.0_rk,3.0_rk])
        call commit_document_transform(project,rank,[id],0,transform,ok,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Move on local Z', ok)
        call project%patches%copy_geometry(rank,id,geom)
        select type(geom)
        type is(volume_t)
            actual=geom%evaluate(zero)
            call check_result(ut, ti, check_group, &
                'Move uses the local displacement', maxval(abs(frame%point_to_local(actual)-[0,0,3]))<=1.0e-10_rk)
        end select
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, &
            'Undo preserves the working frame', undone%changed .and. project%frames%active==1)
        call save_project_document(project,file,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(restored,file,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call move_studio_document(restored,state%document)
        call check_result(ut, ti, check_group, &
            'Reopening and switching tabs preserve the frame', project%frames%equivalent(state%document%frames))
        json=QJsonDocument_fromJson('{"steps":[{"op":"box","name":"Flange","frame":"Flange","origin":[0,0,0],"values":[2,4,8]}]}')
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        if (.not. require_result(ut, ti, check_group, 'Working frame construction is available', &
            allocated(state%construction))) return
        select type(g=>state%construction%patches(1)%geometry)
        type is(volume_t)
            actual=g%evaluate([1.0_rk,1.0_rk,1.0_rk])
            call check_result(ut, ti, check_group, &
                'Assistant uses the named frame', maxval(abs(frame%point_to_local(actual)-xyz))<=1.0e-10_rk)
        class default
            call fail_case(ut, ti, check_group, 'Unexpected construction geometry')
            return
        end select
        call args%delete()
        call result%delete()
        call json%delete()
        state%home_active=.false.
        json=QJsonDocument_fromJson('{"kind":"volume","id":'//integer_text(id)//',"frame":"Flange","face":6,"point":[1,2,12]}')
        args=json%object()
        result=QJsonObject()
        call query_closest_point(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        positions=result%arrayValue('position')
        actual=[positions%doubleAt(0),positions%doubleAt(1),positions%doubleAt(2)]
        call check_result(ut, ti, check_group, 'Closest point is returned in the requested frame', &
            result%stringValue('frame')=='Flange' .and. norm2(actual-[1,2,8])<=1.0e-8_rk)
        call positions%delete()
        call args%delete()
        call result%delete()
        call json%delete()

        before=document_undo_stamp(state%document)
        steps=[scene_transform_step(op=scene_rotate,axis=3,value=90.0_rk),scene_transform_step(op=scene_translate,axis=3, &
            value=3.0_rk)]
        call state%document%patches%transform_scene(reshape([rank,id],[2,1]),steps,state%document%model_unit,ok,error,frame)
        if (setup_failed(ut, ti, check_group, error)) return
        call state%document%patches%copy_geometry(rank,id,geom)
        select type(geom)
        type is(volume_t)
            actual=frame%point_to_local(geom%evaluate([1.0_rk,1.0_rk,1.0_rk]))
            call check_result(ut, ti, check_group, &
                'Rotation and translation use the working frame', norm2(actual-[-4,2,11])<=1.0e-9_rk)
        end select
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'Batch transform needs one Undo', undone%changed .and. document_undo_stamp(state%document)==before)
        call state%document%patches%copy_geometry(rank,id,geom)
        select type(geom)
        type is(volume_t)
            controls=geom%control_points()
            actual=frame%point_to_local(geom%evaluate([1.0_rk,1.0_rk,1.0_rk]))
            call check_result(ut, ti, check_group, &
                'Undo restores the original shape after the batch transform', norm2(actual-xyz)<=1.0e-9_rk)
        end select
        call lattice%fit(controls,error,frame=frame)
        if (setup_failed(ut, ti, check_group, error)) return
        handles=lattice%volume%control_points()
        call check_result(ut, ti, check_group, &
            'Lower lattice corner in local coordinates', norm2(frame%point_to_local(handles(1,:)))<=1.0e-9_rk)
        call check_result(ut, ti, check_group, 'Upper lattice corner in local coordinates', &
            norm2(frame%point_to_local(handles(size(handles,1),:))-xyz)<=1.0e-9_rk)
        call lattice%evaluate(evaluated,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Binding preserves the source geometry', .not.any(evaluated/=controls))
        call lattice%volume%transform(identity%axes,frame%axes(:,3))
        call lattice%evaluate(evaluated,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Lattice displacement uses local axes once', &
            maxval(abs(evaluated-controls-spread(frame%axes(:,3),1,size(controls,1))))<=1.0e-9_rk)
    end subroutine check_working_frames

    subroutine check_nurbs_construction(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(document_undo_result_t) :: undone
        type(studio_t),target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,reported
        type(surface_t) :: surface
        character(*),parameter :: start='{"steps":[{"op":"nurbs","name":"Panel",'
        character(*),parameter :: net='"knots":[[0,1,2,3,4,5],[0,1,2,3,4,5]],'// &
            '"points":[[0,0],[1,0],[2,0],[3,0],[0,1],[1,1],[2,1],[3,1],[0,2],[1,2],[2,2],[3,2]]}]}'
        real(rk),parameter :: knots(6)=[0,1,2,3,4,5]
        real(rk) :: xyz(12,3)
        integer(int64) :: before
        integer :: i

        call initialize_state(state)
        call build_ui(state,empty_document=.true.)
        call new_studio_project(state,output_dir)
        before=document_undo_stamp(state%document)
        do i=1,12
            xyz(i,:)=real([mod(i-1,4),(i-1)/4,0],rk)
        end do
        call surface%define(knots,knots,xyz)
        json=QJsonDocument_fromJson(start//net)
        args=json%object()
        call execute_operation(state,'preview_model',args,result)
        reported=result%objectValue('diagnostic')
        associate(issue=>surface%err)
            call check_result(ut, ti, check_group, &
                'An ambiguous preview returns the original core diagnostic',issue%get_code()==1138.and. &
                .not.result%boolValue('ok').and.reported%intValue('code')==issue%get_code().and. &
                reported%stringValue('category')==issue%get_category().and. &
                reported%stringValue('location')==issue%get_location().and. &
                reported%stringValue('message')==issue%get_message().and. &
                reported%stringValue('suggestion')==issue%get_suggestion().and. &
                reported%stringValue('severity')=='error'.and..not.allocated(state%construction))
        end associate
        call reported%delete()
        call result%delete()
        call execute_operation(state,'build_model',args,result)
        reported=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Ambiguous direct construction leaves the project unchanged',.not.result%boolValue('ok').and. &
            reported%intValue('code')==1138.and.document_undo_stamp(state%document)==before)
        call reported%delete()
        call result%delete()
        call args%delete()
        call json%delete()

        json=QJsonDocument_fromJson(start//'"degrees":[1,2],'//net)
        args=json%object()
        call execute_operation(state,'build_model',args,result)
        call check_result(ut, ti, check_group, 'Explicit degrees resolve the same control net',result%boolValue('ok').and. &
            .not.result%contains('diagnostic').and.document_undo_stamp(state%document)/=before)
        call result%delete()
        call args%delete()
        call json%delete()
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'One Undo removes the corrected surface',undone%changed.and.document_undo_stamp(state%document)==before)

        json=QJsonDocument_fromJson(start//'"knots":[[0,0,1,1],[0,0,1,1]],"weights":[1,2,1,1],'// &
            '"points":[[0,0],[1,0],[0,1],[1,1]]}]}')
        args=json%object()
        call execute_operation(state,'build_model',args,result)
        call check_result(ut, ti, check_group, &
            'The Assistant can omit unambiguous degrees on a rational surface',result%boolValue('ok').and. &
            document_undo_stamp(state%document)/=before)
        call result%delete()
        call args%delete()
        call json%delete()
        call verify_guarded_batch(ut, ti, state)
        call state%window%delete()
    end subroutine check_nurbs_construction

    subroutine verify_guarded_batch(ut, ti, state)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(document_undo_result_t) :: undone
        type(studio_t),intent(inout),target :: state
        type(studio_tool_effect) :: effect
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,item,schema
        type(QJsonArray) :: page,catalog
        type(QJsonValue) :: value
        character(:),allocatable :: revision,current
        integer(int64) :: before,after
        integer :: bytes,source
        integer,parameter :: copies=2*default_scene_page

        args=QJsonObject()
        call args%insert('scope','summary')
        call execute_operation(state,'inspect',args,result)
        bytes=len(result%toJson(.true.))
        revision=result%stringValue('design_revision')
        call check_result(ut, ti, check_group, 'Initial scene summary omits geometry payload', &
            result%boolValue('ok').and.result%intValue('object_count')==1.and.len(revision)>0.and..not.result%contains('objects'))
        call result%delete()
        call args%delete()

        source=state%document%patches%active_id(2)
        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{"op":"linear","copies":'//integer_text(copies)//',"distance":5,"axis":"Y",'// &
            '"targets":[{"kind":"surface","id":'//integer_text(source)//'}],"if_revision":"'//revision//'"}')
        args=json%object()
        call json%delete()
        catalog=studio_mcp_catalog()
        schema=studio_mcp_tool_schema(catalog,'pattern_selection')
        value=QJsonValue(args)
        call check_result(ut, ti, check_group, &
            'Pattern restrictions allow the revision on the tool envelope',studio_mcp_valid_arguments(value,schema))
        call value%delete()
        call schema%delete()
        call catalog%delete()
        call execute_operation(state,'pattern_selection',args,result)
        current=result%stringValue('design_revision')
        after=document_undo_stamp(state%document)
        page=result%arrayValue('created_objects')
        call check_result(ut, ti, check_group, 'A guarded pattern returns one page and selects every copy', &
            result%boolValue('ok').and.len(current)>0.and.current/=revision.and.after/=before.and. &
            result%intValue('created_object_count')==copies.and.state%selection%count()==copies.and. &
            result%intValue('next_selected_offset')==default_scene_page.and.page%size()==default_scene_page)
        item=QJsonObject()
        call item%insert('ok',.true.)
        call item%insert('created',page)
        call item%insert('created_truncated',.true.)
        call item%insert('created_patch_count',copies)
        effect=studio_tool_result_effect(state,'build_model',args,item,.true.)
        call check_result(ut, ti, check_group, &
            'Paged construction counts all results and skips partial Locate', &
            effect%summary=='Created '//integer_text(copies)//' patches'.and..not.allocated(effect%targets).and.effect%id==0)
        call item%delete()
        call page%delete()
        call result%delete()
        call execute_operation(state,'pattern_selection',args,result)
        call check_result(ut, ti, check_group, &
            'A stale retry cannot duplicate a grouped edit',.not.result%boolValue('ok').and. &
            index(result%stringValue('error'),'stale')>0.and.document_undo_stamp(state%document)==after)
        call result%delete()
        call args%delete()

        args=QJsonObject()
        call args%insert('scope','summary')
        call execute_operation(state,'inspect',args,result)
        call check_result(ut, ti, check_group, 'One summary stays compact after adding a large selection', &
            result%intValue('object_count')==copies+1.and.result%intValue('selected_count')==copies.and. &
            len(result%toJson(.true.))<=bytes+64.and..not.result%contains('selected_items'))
        call result%delete()
        call args%insert('scope','selection')
        call args%insert('offset',copies-1)
        call args%insert('if_revision',current)
        call execute_operation(state,'inspect',args,result)
        page=result%arrayValue('selected_items')
        item=page%objectAt(0)
        call check_result(ut, ti, check_group, 'Selection paging reaches the last copy without reading controls', &
            result%boolValue('ok').and.page%size()==1.and.result%intValue('next_offset')==copies.and. &
            item%intValue('id')==source+copies.and..not.result%contains('objects').and..not.result%contains('controls'))
        call item%delete()
        call page%delete()
        call result%delete()
        call args%insert('scope','objects')
        call args%insert('offset',copies)
        call execute_operation(state,'inspect',args,result)
        page=result%arrayValue('objects')
        item=page%objectAt(0)
        call check_result(ut, ti, check_group, 'A small object page preserves full scene IDs and counts', &
            page%size()==1.and.result%intValue('object_count')==copies+1.and.item%intValue('id')==source+copies)
        call item%delete()
        call page%delete()
        call result%delete()
        call args%delete()
        args=QJsonObject()
        call args%insert('command','design.inspect')
        call args%insert('if_revision',revision)
        call execute_operation(state,'execute',args,result)
        call check_result(ut, ti, check_group, 'Registry commands reject stale design IDs before routing', &
            .not.result%boolValue('ok').and.index(result%stringValue('error'),'stale')>0)
        call args%delete()
        call result%delete()
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, 'One Undo removes the complete guarded pattern',undone%changed.and. &
            document_undo_stamp(state%document)==before.and.state%document%patches%patch_count(2)==source)
    end subroutine verify_guarded_batch

    subroutine check_picked_fill(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_document_t),target :: project
        type(selection_target_t) :: faces(6),edges(4)
        integer :: i,rank,box,rectangle,new_id,ncurve,nsurface,nvolume
        call reset_project_document(project,.false.)
        call project%set_directory(output_dir)
        call construct_studio_primitive(box_shape,'Box',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,3.0_rk,4.0_rk], &
            rank,box,error,project%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call construct_studio_primitive(rectangle_shape,'Face',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,3.0_rk,0.0_rk], &
            rank,rectangle,error,project%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        ncurve=project%patches%patch_count(1)
        nsurface=project%patches%patch_count(2)
        nvolume=project%patches%patch_count(3)
        faces=[(selection_target_t(selection_patch,box,3,item=i,feature=pick_face),i=1,6)]
        call publish_boundary_feature(project%patches,2,faces,0,0.0_rk,'Filled box',rank,new_id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Volume fill keeps intermediate faces private', &
            rank==3 .and. new_id==nvolume+1 .and. project%patches%patch_count(2)==nsurface)
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, &
            'Picked face fill Undo', undone%changed .and. .not.project%patches%patch_available(3,new_id))
        edges=[(selection_target_t(selection_patch,rectangle,2,item=i,feature=pick_edge),i=1,4)]
        call publish_boundary_feature(project%patches,1,edges,0,0.0_rk,'Filled face',rank,new_id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Surface fill keeps intermediate edges private', &
            rank==2 .and. new_id==nsurface+1 .and. project%patches%patch_count(1)==ncurve)
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, &
            'Picked edge fill Undo', undone%changed .and. .not.project%patches%patch_available(2,new_id))
    end subroutine check_picked_fill

    subroutine check_extension_review(ut, ti, path, right, first)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        integer, intent(in) :: right, first
        character(:), allocatable :: error
        type(studio_t),target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        integer :: extra
        type(debug) :: diagnostic
        integer(int64) :: before
        character(:),allocatable :: revision
        call initialize_state(state)
        call reset_project_document(state%document,.false.)
        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{"steps":[{"op":"box","name":"First","origin":[0,0,0],"values":[1,1,1]},'// &
            '{"op":"box","name":"Second","origin":[1,0,0],"values":[1,1,1]}],"assembly":"Joined pair"}')
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Connected draft is valid', result%boolValue('can_apply'))
        call check_result(ut, ti, check_group, 'Preview preserves history', document_undo_stamp(state%document)==before)
        revision=result%stringValue('preview_revision')
        call build_model(state,args,result,error)
        call check_result(ut, ti, check_group, 'Pending construction prevents direct mutation', index(error,'on screen')/=0)
        call args%delete()
        call result%delete()
        call json%delete()
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('cancel',.true.)
        call args%insert('preview_revision',revision)
        call preview_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Discard preserves the project', &
            .not.allocated(state%construction) .and. document_undo_stamp(state%document)==before)
        call result%delete()
        call args%delete()

        call open_project_document(state%document,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{"op":"extrude","name":"Extension","preview":true,"assembly":'//integer_text(first)// &
            ',"targets":[{"kind":"volume","id":'//integer_text(right)//',"feature":"face","index":2}],"distance":1}')
        args=json%object()
        result=QJsonObject()
        call construct_existing(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Assembly extension is available', result%boolValue('can_apply'))
        call check_result(ut, ti, check_group, &
            'Extension preview preserves the model', document_undo_stamp(state%document)==before)
        call check_result(ut, ti, check_group, 'Preview joins the intended members', &
            state%construction%extension_join%patch_a==right .and. state%construction%extension_group==first)
        revision=result%stringValue('preview_revision')
        call check_result(ut, ti, check_group, &
            'Preview preserves the assembly member count', size(state%document%multipatches%groups(first)%definition%members)==2)
        call args%delete()
        call result%delete()
        call json%delete()
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('preview_revision',revision)
        call extend_assembly_face(state%document%multipatches,first,right,2,[1.0_rk,0.0_rk,0.0_rk],'Another edit', &
            extra,diagnostic,state%document%patches,state%document%meshes)
        call check_result(ut, ti, check_group, 'A valid extension returns a clear diagnostic',diagnostic%ok)
        call build_model(state,args,result,error)
        call check_result(ut, ti, check_group, 'Reject a stale assembly extension', index(error,'preview changed')/=0)
        call check_result(ut, ti, check_group, 'Stale preview preserves the assembly', &
            size(state%document%multipatches%groups(first)%definition%members)==3)
        call args%delete()
        call result%delete()
    end subroutine check_extension_review

end module test_studio_construction_edits
