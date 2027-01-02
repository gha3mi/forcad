module test_studio_refinement_edits
    use test_studio_checks, only: check_result, require_result, setup_failed, fail_case
    use forcad_studio_state, only: studio_t, initialize_state
    use forcad_studio_operations, only: execute_operation
    use fordebug, only: debug
    use forcad_core, only: curve_t => curve, surface_t => surface, rk
    use qt, only: QJsonDocument, QJsonDocument_fromJson, QJsonObject
    use forcad_studio_patch, only: studio_native_patch
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit, redo_document_edit, &
        document_undo_stamp
    use forcad_studio_mcp_construction, only: preview_model
    use forunittest, only: unit_tests
    use forcad_studio_core_primitives, only: box_shape
    use forcad_studio_construction, only: construct_studio_primitive, construction_normal, construction_axis, &
        resolve_construction_profile, selected_placement
    use forcad_studio_project_file, only: open_project_document
    use forcad_studio_selection, only: selection_target_t, selection_patch, pick_face, pick_vertex, pick_edge
    use forcad_studio_mesh_ops, only: mesh_source_t, mesh_publication_t, read_document_mesh_source, &
        generate_document_mesh
    use forcad_studio_patch_groups, only: extend_assembly_face
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_labels, only: integer_text
    use forcad_studio_ui, only: build_ui, new_studio_project
    use test_studio_multipatch_edits, only: check_rejected_extension
    implicit none(type, external)
    private

    public :: check_refinement_inputs, check_connected_extension

    character(*), parameter :: check_group = 'studio_refinement_edits'

contains

    subroutine check_refinement_inputs(ut, ti, output_dir)
        use forcad_studio_multipatch_refine, only: edit_document_knots,move_document_knots
        use forcad_studio_patch, only: patch_inspection
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),target :: state
        type(patch_inspection) :: data
        type(debug) :: issue
        integer :: rank,id,applied
        integer(int64) :: before,inserted,moved
        logical :: changed
        character(:),allocatable :: target

        call initialize_state(state)
        call build_ui(state,empty_document=.true.)
        call new_studio_project(state,output_dir)
        call construct_studio_primitive(box_shape,'Knot edits',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            rank,id,error,catalog=state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        target='"target":{"kind":"volume","id":'//integer_text(id)//'},"axis":"U",'
        before=document_undo_stamp(state%document)
        call check_parameter_request(ut, ti, state,target//'"op":"reduce_degree","count":2',1132,'reduce_degree')
        call check_degree_requests(ut, ti, state,target)
        call check_parameter_request(ut, ti, state,target//'"op":"split","value":0',1113,'split')
        call check_parameter_request(ut, ti, state,target//'"op":"extract","lower":-1,"upper":1',1115,'restrict')
        call check_parameter_request(ut, ti, state,target//'"op":"set_interval","lower":1,"upper":1',1114,'reparameterize')
        call check_parameter_request(ut, ti, state,target//'"op":"insert_knot","value":0.5,"count":3',1118,'insert_knots')
        call check_parameter_request(ut, ti, state,target//'"op":"remove_knot","value":0.5',1119,'remove_knots')
        call check_parameter_request(ut, ti, state,target//'"op":"move_knot","value":0,"to":-1',1109,'set_knots')
        call edit_document_knots(state%document,rank,id,1,0.5_rk,2,.false.,applied,error,issue)
        inserted=document_undo_stamp(state%document)
        call check_result(ut, ti, check_group, &
            'Valid insertion after rejection records the accepted count once',issue%ok.and.applied==2.and. &
            len(error)==0.and.inserted/=before)
        call check_parameter_request(ut, ti, state,target//'"op":"set_knot_values","values":[0,0,0.2,0.5,1,1]',1110,'set_knots')
        call move_document_knots(state%document,rank,id,1,[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk],changed,error,issue)
        call check_result(ut, ti, check_group, &
            'Unchanged knot groups do not create history',issue%ok.and.len(error)==0.and..not.changed.and. &
            document_undo_stamp(state%document)==inserted)
        call move_document_knots(state%document,rank,id,1,[0.0_rk,0.0_rk,0.25_rk,0.25_rk,1.0_rk,1.0_rk],changed,error,issue)
        moved=document_undo_stamp(state%document)
        call state%document%patches%inspect(rank,id,data,0,6,0,0)
        call check_result(ut, ti, check_group, &
            'Retry updates all repeated members and inspection metadata',issue%ok.and.changed.and. &
            moved/=inserted.and.all(data%axes(1)%knots(3:4)==0.25_rk))
        call edit_document_knots(state%document,rank,id,1,0.25_rk,2,.true.,applied,error,issue)
        call check_result(ut, ti, check_group, &
            'Removal accepts just the copies that preserve the patch',issue%ok.and.applied==1.and.len(error)==0)
        call check_unchanged_removal(ut, ti, state,target)
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'One Undo restores the moved group before partial removal',undone%changed.and. &
            document_undo_stamp(state%document)==moved)
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, 'One Undo restores the insertion before the move',undone%changed.and. &
            document_undo_stamp(state%document)==inserted)
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'One Undo restores the original patch',undone%changed.and.document_undo_stamp(state%document)==before)
        call state%window%delete()
    end subroutine check_refinement_inputs

    subroutine check_degree_requests(ut, ti, state,target)
        use forcad_studio_mcp_refinement, only: patch_approval_summary
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),intent(inout),target :: state
        character(*),intent(in) :: target
        type(debug) :: issue
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,reported
        character(:),allocatable :: summary
        integer(int64) :: before,elevated
        logical :: ok

        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{'//target//'"op":"reduce_degree","tolerance":-1}')
        args=json%object()
        call execute_operation(state,'edit_patch',args,result)
        reported=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Schema rejects negative tolerance before validation', &
            .not.result%boolValue('ok').and.index(result%stringValue('error'),'tolerance')>0.and. &
            reported%intValue('code')==2101.and.reported%stringValue('location')=='prepare_operation'.and. &
            document_undo_stamp(state%document)==before)
        call reported%delete()
        call result%delete()
        call args%delete()
        call json%delete()

        json=QJsonDocument_fromJson('{'//target//'"op":"reduce_degree","tolerance":0}')
        args=json%object()
        call patch_approval_summary(state,args,summary,error,issue)
        ok=len(error)==0.and.issue%get_code()==1136.and.len(summary)>0
        call execute_operation(state,'edit_patch',args,result)
        reported=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Out-of-tolerance reduction returns a warning without history', &
            ok.and.result%boolValue('ok').and..not.result%boolValue('changed').and.result%intValue('applied')==0.and. &
            reported%intValue('code')==1136.and.reported%stringValue('severity')=='warning'.and. &
            reported%stringValue('suggestion')==issue%get_suggestion().and.document_undo_stamp(state%document)==before)
        call reported%delete()
        call result%delete()
        call args%delete()
        call json%delete()

        json=QJsonDocument_fromJson('{'//target//'"op":"refine","divisions":1,"degree_steps":0}')
        args=json%object()
        call patch_approval_summary(state,args,summary,error,issue)
        call execute_operation(state,'edit_patch',args,result)
        call check_result(ut, ti, check_group, &
            'Identity refinement skips publication and Undo',issue%ok.and.len(error)==0.and.len(summary)>0.and. &
            result%boolValue('ok').and..not.result%boolValue('changed').and.document_undo_stamp(state%document)==before)
        call result%delete()
        call args%delete()
        call json%delete()

        json=QJsonDocument_fromJson('{'//target//'"op":"elevate_degree","count":1}')
        args=json%object()
        call execute_operation(state,'edit_patch',args,result)
        ok=result%boolValue('ok').and.result%boolValue('changed').and.result%intValue('applied')==1
        call result%delete()
        call args%delete()
        call json%delete()
        elevated=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{'//target//'"op":"reduce_degree","count":2,"tolerance":1e-8}')
        args=json%object()
        call patch_approval_summary(state,args,summary,error,issue)
        ok=ok.and.len(error)==0.and.issue%has_warning().and.index(summary,'1 of 2')>0.and. &
            document_undo_stamp(state%document)==elevated
        call execute_operation(state,'edit_patch',args,result)
        reported=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Partial reduction reports the accepted bound and warning', &
            ok.and.result%boolValue('ok').and.result%boolValue('changed').and.result%intValue('applied')==1.and. &
            result%contains('error_bound').and.result%doubleValue('error_bound')<=1.0e-8_rk.and.reported%intValue('code')==1136)
        call reported%delete()
        call result%delete()
        call args%delete()
        call json%delete()
        call undo_document_edit(state%document,undone)
        ok=undone%changed.and.elevated/=before.and.document_undo_stamp(state%document)==elevated
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'One Undo per accepted degree edit restores the original volume',ok.and.undone%changed.and. &
            document_undo_stamp(state%document)==before)
    end subroutine check_degree_requests

    subroutine check_unchanged_removal(ut, ti, state,target)
        use forcad_studio_mcp_refinement, only: patch_approval_summary
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(studio_t),intent(inout),target :: state
        character(*),intent(in) :: target
        type(debug) :: issue
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        character(:),allocatable :: summary
        integer(int64) :: before

        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{'//target//'"op":"remove_knot","value":0.25,"tolerance":0}')
        args=json%object()
        call patch_approval_summary(state,args,summary,error,issue)
        call execute_operation(state,'edit_patch',args,result)
        call check_result(ut, ti, check_group, &
            'Unremovable copy succeeds without Undo or diagnostic',issue%ok.and. &
            len(error)==0.and.index(summary,'0 of 1')>0.and.result%boolValue('ok').and.result%intValue('applied')==0.and. &
            result%contains('error_bound').and.result%doubleValue('error_bound')==0.0_rk.and. &
            .not.result%boolValue('changed').and..not.result%contains('diagnostic').and.document_undo_stamp(state%document)==before)
        call result%delete()
        call args%delete()
        call json%delete()
    end subroutine check_unchanged_removal

    subroutine check_parameter_request(ut, ti, state,fields,code,location,inspect)
        use forcad_studio_mcp_refinement, only: patch_approval_summary,preview_refinement
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(studio_t),intent(inout),target :: state
        character(*),intent(in) :: fields,location
        integer,intent(in) :: code
        logical,optional,intent(in) :: inspect
        type(debug) :: issue
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,reported
        character(:),allocatable :: summary
        integer(int64) :: before
        logical :: ok

        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{'//fields//'}')
        args=json%object()
        call patch_approval_summary(state,args,summary,error,issue)
        ok=issue%get_code()==code.and.issue%get_location()==location.and.issue%get_category()=='parameterization'.and. &
            issue%has_error().and.len_trim(issue%get_suggestion())>0.and.document_undo_stamp(state%document)==before
        if(present(inspect))then
            result=QJsonObject()
            call preview_refinement(state,args,result,error)
            reported=result%objectValue('diagnostic')
            ok=ok.and.reported%intValue('code')==code.and.reported%stringValue('location')==location
            call reported%delete()
            call result%delete()
        end if
        call execute_operation(state,'edit_patch',args,result)
        reported=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Read-only approval and rejected edit share the cause for '//location,ok.and. &
            .not.result%boolValue('ok').and.reported%intValue('code')==code.and.reported%stringValue('location')==location.and. &
            reported%stringValue('category')==issue%get_category().and.reported%stringValue('severity')=='error'.and. &
            reported%stringValue('message')==issue%get_message().and. &
            reported%stringValue('suggestion')==issue%get_suggestion().and. &
            document_undo_stamp(state%document)==before)
        call reported%delete()
        call result%delete()
        call args%delete()
        call json%delete()
    end subroutine check_parameter_request

    subroutine check_connected_extension(ut, ti, path, left, right, first)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        integer, intent(in) :: left, right, first
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        type(selection_target_t) :: face,edge,vertices(2)
        type(debug) :: diagnostic
        type(studio_native_patch) :: boundary
        type(mesh_source_t) :: target
        type(mesh_publication_t) :: generated
        integer :: added,count
        integer(int64) :: before
        real(rk) :: normal(3),point(3),direction(3)
        real(rk),allocatable :: xyz(:)

        call initialize_state(state)
        call open_project_document(state%document,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        count=state%document%patches%patch_count(3)
        before=document_undo_stamp(state%document)
        face=selection_target_t(selection_patch,right,3,item=2,feature=pick_face)
        call construction_normal(face,normal,error,state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Outward planar face normal', maxval(abs(normal-[1.0_rk,0.0_rk,0.0_rk]))<=1.0e-12_rk)
        call selected_placement([face],point,direction,error,state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Selected plane direction', maxval(abs(direction-normal))<=1.0e-12_rk)
        call resolve_construction_profile(face,boundary,error,state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        select type(surface=>boundary%geometry)
        type is(surface_t)
            xyz=surface%evaluate([0.5_rk,0.5_rk])
            call check_result(ut, ti, check_group, 'Selected plane center', maxval(abs(point-xyz))<=1.0e-12_rk)
        class default
            call fail_case(ut, ti, check_group, 'Selected plane resolution')
            return
        end select
        edge=selection_target_t(selection_patch,right,3,item=9,feature=pick_edge)
        call construction_axis([edge],point,direction,error,state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Volume edge axis', maxval(abs(direction-[0.0_rk,0.0_rk,1.0_rk]))<=1.0e-12_rk)
        vertices=[selection_target_t(selection_patch,right,3,item=1,feature=pick_vertex), &
            selection_target_t(selection_patch,right,3,item=5,feature=pick_vertex)]
        call construction_axis(vertices,point,direction,error,state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call resolve_construction_profile(edge,boundary,error,state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        select type(curve=>boundary%geometry)
        type is(curve_t)
            xyz=curve%evaluate(curve%knots(curve%degree()+1))
            call check_result(ut, ti, check_group, 'Selected axis endpoints', maxval(abs(point-xyz))<=1.0e-12_rk)
        class default
            call fail_case(ut, ti, check_group, 'Volume edge resolution')
            return
        end select
        json=QJsonDocument_fromJson('{"steps":[{"op":"existing","name":"Side","target":{"kind":"volume","id":'// &
             integer_text(right)//',"feature":"face","index":2}},{"op":"extrude","name":"Extension","source":1,"values":[1,0,0]}]}')
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Read-only existing reference', &
            result%intValue('output_count')==1 .and. document_undo_stamp(state%document)==before)
        call result%delete()
        call args%delete()
        call json%delete()
        call extend_assembly_face(state%document%multipatches,0,left,2,normal,'Missing',added,diagnostic,state%document%patches)
        call check_result(ut, ti, check_group, 'Missing assembly stops the workspace before geometry changes', &
            diagnostic%get_category()=='workspace'.and.diagnostic%get_code()==2002.and.added==0.and. &
            document_undo_stamp(state%document)==before)
        call check_rejected_extension(ut, ti, state,first,left,1402,'Connected face',diagnostic)
        call extend_assembly_face(state%document%multipatches,first,right,2,normal,'Extension',added,diagnostic, &
            state%document%patches)
        call check_result(ut, ti, check_group, &
            'The retry clears the previous failure',diagnostic%ok.and.diagnostic%get_code()==0)
        call check_result(ut, ti, check_group, 'The extension connects to the selected assembly', &
            added==count+1 .and. size(state%document%multipatches%groups(first)%definition%members)==3)
        target=read_document_mesh_source(state%document,3,0,first,0)
        call generate_document_mesh(state%document,target,[2,2,2],.true.,0,generated,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(mesh=>state%document%meshes(generated%id))
            call check_result(ut, ti, check_group, &
                'Conforming extension mesh', allocated(mesh%connected_points) .and. size(mesh%parts)==3)
            call check_result(ut, ti, check_group, &
                'Joined faces share mesh nodes', mesh%nodes<sum([(size(mesh%parts(added)%points,1),added=1,3)]))
        end associate
        call check_parameter_request(ut, ti, state,'"op":"insert_knot","target":{"kind":"assembly","id":'//integer_text(first)// &
            '},"member":'//integer_text(left)//',"axis":"V","value":0',1113,'insert_knots',inspect=.true.)
        call check_weight_edit(ut, ti, state,first,generated%id)
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, 'Undo extension mesh', undone%changed)
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'Extension takes one Undo', undone%changed .and. document_undo_stamp(state%document)==before)
        call check_result(ut, ti, check_group, 'Undo removes the new patch', state%document%patches%patch_count(3)==count)
        call check_result(ut, ti, check_group, &
            'Undo removes the new join', size(state%document%multipatches%groups(first)%definition%members)==2)
        call check_result(ut, ti, check_group, 'Redo extension', redo_document_edit(state%document))
        call check_result(ut, ti, check_group, &
            'Redo restores the connected patch', size(state%document%multipatches%groups(first)%definition%members)==3)
    end subroutine check_connected_extension

    subroutine check_weight_edit(ut, ti, state,group,mesh_id)
        use forcad_studio_multipatch_tools, only: multipatch_controls_t,multipatch_control_preview_t, &
            read_document_multipatch_controls,preview_document_multipatch_controls,commit_document_multipatch_controls
        use forcad_studio_mcp_controls, only: control_approval_summary,edit_mcp_controls,preview_mcp_controls
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),intent(inout),target :: state
        integer,intent(in) :: group,mesh_id
        type(multipatch_controls_t) :: initial,edited,readback
        type(multipatch_control_preview_t) :: preview
        type(debug) :: issue,approval
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,reported
        character(:),allocatable :: summary
        logical :: changed
        integer(int64) :: stamp
        integer :: id,kind,active

        call read_document_multipatch_controls(state%document,group,initial)
        if (.not.initial%valid) then
            call fail_case(ut, ti, check_group, initial%message)
            return
        end if
        id=findloc(initial%copies>1,.true.,dim=1)
        if (.not. require_result(ut, ti, check_group, 'Verify shared controls', &
            id >= 1)) return
        stamp=document_undo_stamp(state%document)
        call commit_document_multipatch_controls(state%document,group,initial,changed,error,issue)
        call check_result(ut, ti, check_group, &
            'Unchanged shared controls keep the conforming mesh and history',issue%ok.and..not.changed.and. &
            len(error)==0.and.state%document%mesh_valid(mesh_id).and.document_undo_stamp(state%document)==stamp)
        edited=initial
        edited%weights(id)=0.0_rk
        call preview_document_multipatch_controls(state%document,group,edited,preview,error, &
            interactive=.true.,baseline=initial,diagnostic=issue)
        call check_result(ut, ti, check_group, &
            'Live validation also works without requesting display geometry',issue%get_code()==1003.and. &
            error==issue%get_message().and..not.allocated(preview%ids).and.document_undo_stamp(state%document)==stamp)
        call commit_document_multipatch_controls(state%document,group,edited,changed,error,issue)
        call check_result(ut, ti, check_group, &
            'A rejected shared weight keeps the core diagnostic',.not.changed.and.issue%get_code()==1003.and. &
            error==issue%get_message().and.state%document%mesh_valid(mesh_id).and.document_undo_stamp(state%document)==stamp)
        json=QJsonDocument_fromJson('{"op":"control","target":{"kind":"assembly","id":'//integer_text(group)// &
            '},"point":'//integer_text(id)//',"weight":0}')
        args=json%object()
        call control_approval_summary(state,args,summary,error,approval)
        call check_result(ut, ti, check_group, &
            'Approval reports the same control error',approval%get_code()==issue%get_code().and. &
            error==issue%get_message().and.len(summary)==0)
        result=QJsonObject()
        call preview_mcp_controls(state,args,result,error)
        reported=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Control inspection preserves the diagnostic fields',reported%intValue('code')==issue%get_code().and. &
            reported%stringValue('category')==issue%get_category().and.reported%stringValue('location')==issue%get_location().and. &
            reported%stringValue('severity')=='error'.and.reported%stringValue('message')==issue%get_message().and. &
            reported%stringValue('suggestion')==issue%get_suggestion())
        call reported%delete()
        call result%delete()
        result=QJsonObject()
        call edit_mcp_controls(state,args,result,error,kind,active,changed)
        reported=result%objectValue('diagnostic')
        call read_document_multipatch_controls(state%document,group,readback)
        call check_result(ut, ti, check_group, 'Assistant rejection leaves both sides and mesh intact',.not.changed.and. &
            reported%intValue('code')==issue%get_code().and.all(readback%weights==initial%weights).and. &
            state%document%mesh_valid(mesh_id).and.document_undo_stamp(state%document)==stamp)
        call reported%delete()
        call result%delete()
        call args%delete()
        call json%delete()

        edited%weights(id)=1.25_rk*initial%weights(id)
        call commit_document_multipatch_controls(state%document,group,edited,changed,error,issue)
        call check_result(ut, ti, check_group, &
            'Retrying a shared edit clears the error and invalidates the mesh',changed.and.issue%ok.and. &
            len(error)==0.and..not.state%document%mesh_valid(mesh_id).and.document_undo_stamp(state%document)/=stamp)
        call undo_document_edit(state%document,undone)
        call read_document_multipatch_controls(state%document,group,readback)
        call check_result(ut, ti, check_group, &
            'One Undo restores shared weights and the conforming mesh',undone%changed.and. &
            all(readback%weights==initial%weights).and.state%document%mesh_valid(mesh_id).and. &
            document_undo_stamp(state%document)==stamp)
    end subroutine check_weight_edit

end module test_studio_refinement_edits
