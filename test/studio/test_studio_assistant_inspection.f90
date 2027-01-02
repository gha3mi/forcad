module test_studio_assistant_inspection
    use test_studio_checks, only: check_result, setup_failed
    use forcad_studio_state, only: studio_t, initialize_state
    use forcad_studio_operations, only: execute_operation
    use fordebug, only: debug
    use qt, only: QJsonArray, QJsonDocument, QJsonDocument_fromJson, QJsonObject
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit, document_undo_stamp
    use forcad_studio_mcp_effects, only: studio_tool_effect, studio_tool_result_effect, review_studio_change
    use forunittest, only: unit_tests
    use forcad_studio_project_file, only: open_project_document
    use forcad_studio_mesh_ops, only: mesh_source_t, mesh_publication_t, read_document_mesh_source, &
        generate_document_mesh
    use forcad_studio_multipatch, only: multipatch_draft
    use forcad_studio_mcp_inspection, only: inspect_scene, inspect_assembly
    use forcad_studio_labels, only: integer_text
    use forcad_studio_mcp_mesh, only: preview_mesh, mesh_approval_summary
    use forcad_studio_mcp_paths, only: checked_export_path
    use forcad_studio_ai_results, only: result_history, tool_link
    use forcad_studio_mcp_interfaces, only: preview_interfaces, interface_preview_revision, reviewed_assembly
    use forcad_studio_mcp_edits, only: assemble_patches, mesh_selection
    implicit none(type, external)
    private

    public :: check_assistant_changes, check_assistant_assembly_inspection, check_assistant_mesh_preview

    character(*), parameter :: check_group = 'studio_assistant_inspection'

contains

    subroutine check_assistant_changes(ut, ti, output_dir, path, left)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(*), intent(in) :: path
        integer, intent(in) :: left
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(result_history) :: links
        integer :: token
        type(studio_t) :: studio
        type(studio_tool_effect) :: effect
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        character(:),allocatable :: original

        call initialize_state(studio)
        studio%home_active=.false.
        call open_project_document(studio%document,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call studio%document%set_directory(output_dir)
        call check_result(ut, ti, check_group, &
            'Resolve an exported project',checked_export_path(studio,'assemblies.fcad')==path)
        call check_result(ut, ti, check_group, &
            'Reject export links outside the project',len(checked_export_path(studio,'../assemblies.fcad'))==0)
        call check_result(ut, ti, check_group, 'Reject missing exports',len(checked_export_path(studio,'missing.vtk'))==0)
        json=QJsonDocument_fromJson('{"steps":[{"op":"rotate","axis":"X",'// &
            '"value":90},{"op":"move","axis":"Z","value":5,"unit":"mm"}]}')
        args=json%object()
        call review_studio_change(studio,'transform_scene',args,'',effect)
        call check_result(ut, ti, check_group, 'Review ordered transforms with units', &
            index(effect%summary,'Rotate X 90°')>0.and.index(effect%summary,'Move Z 5 mm')>index(effect%summary,'Rotate X 90°'))
        call check_result(ut, ti, check_group, &
            'Scene review identifies both volumes',size(effect%targets,2)==2.and.all(effect%targets(1,:)==3))
        call args%delete()
        call json%delete()

        original=studio%document%patches%patch_name(3,left)
        args=QJsonObject()
        call args%insert('kind','volume')
        call args%insert('id',left)
        call args%insert('name','Left block')
        call review_studio_change(studio,'rename_patch',args,'',effect)
        call check_result(ut, ti, check_group, &
            'Review rename before editing',index(effect%summary,original//' → Left block')>0.and..not.effect%undoable)
        call studio%document%patches%rename(3,left,'Left block',error)
        if (setup_failed(ut, ti, check_group, error)) return
        result=QJsonObject()
        call result%insert('ok',.true.)
        effect=studio_tool_result_effect(studio,'rename_patch',args,result,.true.)
        call check_result(ut, ti, check_group, 'Rename result points to the edited volume', &
            effect%id==left.and.effect%rank==3.and.index(effect%summary,'Left block')>0)
        call check_result(ut, ti, check_group, 'Only the committed edit can be undone', &
            effect%undoable.and.effect%stamp==document_undo_stamp(studio%document))
        call links%append(tool_link('rename_patch',effect))
        token=links%undo_token(studio)
        call check_result(ut, ti, check_group, &
            'The latest edit has a live result and one Undo action',token==1.and.links%items(1)%current(studio))
        call undo_document_edit(studio%document,undone)
        token=links%undo_token(studio)
        call check_result(ut, ti, check_group, &
            'Earlier result actions cannot undo a different edit',token==0.and..not.links%items(1)%current(studio))
        call check_result(ut, ti, check_group, &
            'Undo invalidates the result stamp',undone%changed.and.effect%stamp/=document_undo_stamp(studio%document))
        call result%insert('ok',.false.)
        call result%insert('path','assemblies.fcad')
        effect=studio_tool_result_effect(studio,'export_file',args,result,.false.)
        call check_result(ut, ti, check_group, &
            'No file link on a failed export',len(effect%path)==0.and..not.effect%undoable)
        call args%delete()
        call result%delete()
    end subroutine check_assistant_changes

    subroutine check_assistant_assembly_inspection(ut, ti, path, left, right, first, second)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        integer, intent(in) :: left, right, first, second
        character(:), allocatable :: error
        type(studio_t),target :: studio
        type(QJsonObject) :: args,result,row
        type(QJsonArray) :: page
        character(:),allocatable :: revision,ticket
        type(multipatch_draft) :: reviewed
        type(studio_tool_effect) :: effect
        integer :: reviewed_id

        call initialize_state(studio)
        studio%home_active=.false.
        call open_project_document(studio%document,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        result=QJsonObject()
        call inspect_scene(studio,result,1,1,'assemblies')
        page=result%arrayValue('assemblies')
        row=page%objectAt(0)
        call check_result(ut, ti, check_group, 'Assembly-only page', &
            .not.result%contains('objects') .and. .not.result%contains('meshes') .and. .not.result%boolValue('has_more'))
        call check_result(ut, ti, check_group, 'Assembly page offset', &
            result%intValue('assembly_count')==2 .and. page%size()==1 .and. row%intValue('id')==second)
        call row%delete()
        call page%delete()
        call result%delete()
        args=QJsonObject()
        call args%insert('id',first)
        result=QJsonObject()
        call inspect_assembly(studio,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Assembly summary', &
            result%intValue('join_count')==1 .and. .not.result%contains('joins') .and. &
            .not.result%contains('controls'))
        call result%delete()
        call args%insert('member_offset',1)
        call args%insert('member_limit',1)
        call execute_operation(studio,'inspect_assembly',args,result)
        row=result%objectValue('assembly')
        page=row%arrayValue('members')
        call check_result(ut, ti, check_group, &
            'Member paging keeps patch IDs without joining or sampling', &
            result%boolValue('ok').and.page%size()==1.and.page%intAt(0)==right.and.result%intValue('next_member_offset')==2.and. &
            .not.result%boolValue('members_have_more').and..not.result%contains('joins').and..not.result%contains('controls'))
        call page%delete()
        call row%delete()
        call result%delete()
        call args%remove('member_offset')
        call args%remove('member_limit')
        result=QJsonObject()
        call args%insert('detail','joins')
        call inspect_assembly(studio,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        page=result%arrayValue('joins')
        row=page%objectAt(0)
        call check_result(ut, ti, check_group, 'Exact assembly join', &
            page%size()==1 .and. row%intValue('patch_a')==left .and. row%intValue('patch_b')==right)
        call row%delete()
        call page%delete()
        call result%delete()
        call args%delete()
        revision=interface_preview_revision(studio)
        args=QJsonObject()
        call args%insert('id',first)
        result=QJsonObject()
        call preview_interfaces(studio,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        ticket=result%stringValue('preview_revision')
        call result%insert('ok',.true.)
        effect=studio_tool_result_effect(studio,'preview_interfaces',args,result,.false.)
        call check_result(ut, ti, check_group, &
            'Interface result links both sides',size(effect%targets,2)==2.and.all(effect%targets(1,:)==3).and. &
            any(effect%targets(2,:)==left).and.any(effect%targets(2,:)==right).and..not.effect%undoable)
        call check_result(ut, ti, check_group, 'Interface plan revision', &
            len(ticket)>0 .and. ticket/=revision .and. interface_preview_revision(studio)==revision)
        call check_result(ut, ti, check_group, &
            'Reviewed join count', result%boolValue('can_apply') .and. result%intValue('proposed_join_count')==1)
        page=result%arrayValue('items')
        row=page%objectAt(0)
        call check_result(ut, ti, check_group, 'Saved join preview', &
            page%size()==1 .and. row%stringValue('status')=='matched' .and. row%intValue('saved_join_index')==1)
        call row%delete()
        call page%delete()
        call result%delete()
        result=QJsonObject()
        call args%insert('filter','issues')
        call preview_interfaces(studio,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Filtered cached interface report', &
            result%intValue('total')==0 .and. result%stringValue('preview_revision')==ticket)
        call result%delete()
        result=QJsonObject()
        call args%delete()
        args=QJsonObject()
        call args%insert('preview_revision',ticket)
        call args%insert('name','Reviewed')
        call reviewed_assembly(studio,args,reviewed_id,reviewed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Complete reviewed definition', reviewed_id==first .and. size(reviewed%joins)==1)
        page=QJsonArray()
        call args%insert('joins',page)
        call page%delete()
        call assemble_patches(studio,args,result,error)
        call check_result(ut, ti, check_group, 'Reject an incomplete plan', &
            index(error,'differ from the reviewed plan')>0 .and. interface_preview_revision(studio)==revision)
        call args%insert('preview_revision','stale')
        call assemble_patches(studio,args,result,error)
        call check_result(ut, ti, check_group, 'Stale assembly preview', &
            index(error,'changed after the interface preview')>0 .and. interface_preview_revision(studio)==revision)
        call result%delete()
        call args%delete()
    end subroutine check_assistant_assembly_inspection

    subroutine check_assistant_mesh_preview(ut, ti, path, left, right, first)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        integer, intent(in) :: left, right, first
        character(:), allocatable :: error
        type(studio_t),target :: studio
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,row
        type(QJsonArray) :: page
        character(:),allocatable :: revision,ticket,summary
        type(debug) :: issue
        type(mesh_source_t) :: target
        type(mesh_publication_t) :: built
        type(document_undo_result_t) :: undo
        integer :: counts(3,2)
        call initialize_state(studio)
        call open_project_document(studio%document,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        revision=interface_preview_revision(studio)
        json=QJsonDocument_fromJson('{"target":{"kind":"assembly","id":'//integer_text(first)//'},"conforming":true,'// &
            '"patch_cells":[{"patch_id":'//integer_text(right)//',"cells":[2,5,3]},{"patch_id":'//integer_text(left)// &
            ',"cells":[2,2,3]}]}')
        args=json%object()
        result=QJsonObject()
        call preview_mesh(studio,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Conflicting exact mesh preview', &
            .not.result%boolValue('can_apply') .and. result%intValue('total_cells')==42)
        row=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, 'A blocked mesh retains the core reason and corrective action', &
            row%intValue('code')==1502.and.row%stringValue('category')=='mesh'.and. &
            row%stringValue('location')=='resolve_mesh_cells'.and.row%stringValue('severity')=='error'.and. &
            len(row%stringValue('message'))>0.and.len(row%stringValue('suggestion'))>0)
        call row%delete()
        page=result%arrayValue('conflicts')
        row=page%objectAt(0)
        call check_result(ut, ti, check_group, 'Preview maps the interface counts', &
            page%size()==1 .and. row%intValue('patch_a')==left .and. row%stringValue('axis_b')=='V' .and. &
            row%intValue('synchronized')==5)
        call row%delete()
        call page%delete()
        ticket=result%stringValue('preview_revision')
        call result%delete()
        call mesh_approval_summary(studio,args,summary,error,issue)
        call check_result(ut, ti, check_group, &
            'Approval preserves a face count mismatch',issue%get_code()==1502.and.len(error)>0)
        result=QJsonObject()
        call mesh_selection(studio,args,result,error)
        row=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, 'Mesh execution preserves a rejected approval without edits', &
            row%intValue('code')==1502.and.len(error)>0.and.interface_preview_revision(studio)==revision)
        call row%delete()
        call result%delete()
        call args%insert('synchronize',.true.)
        call args%insert('preview_revision',ticket)
        call mesh_approval_summary(studio,args,summary,error)
        call check_result(ut, ti, check_group, &
            'Changed sizing needs a fresh preview', index(error,'changed after the mesh preview')/=0)
        call args%delete()
        args=json%object()
        call args%insert('synchronize',.true.)
        result=QJsonObject()
        call preview_mesh(studio,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Synchronized mesh preview', &
            result%boolValue('can_apply') .and. result%intValue('total_cells')==60 .and. &
            result%intValue('patches_to_synchronize')==1.and.result%intValue('requested_total_cells')==42)
        call args%insert('preview_revision',result%stringValue('preview_revision'))
        call mesh_approval_summary(studio,args,summary,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Read-only mesh approval', &
            index(summary,'60 hexes')>0 .and. interface_preview_revision(studio)==revision)
        call result%delete()
        call args%delete()
        call json%delete()
        json=QJsonDocument_fromJson('{"target":{"kind":"assembly","id":'//integer_text(first)//'},"cells":[50000,50000,50000]}')
        args=json%object()
        result=QJsonObject()
        call preview_mesh(studio,args,result,error)
        row=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, 'Oversized mesh review returns Core index limit without sampling', &
            row%intValue('code')==1501.and.len(error)>0.and.interface_preview_revision(studio)==revision)
        call row%delete()
        call result%delete()
        call args%delete()
        call json%delete()

        target=read_document_mesh_source(studio%document,3,0,first,0)
        counts=reshape([2,2,3,2,5,3],[3,2])
        call generate_document_mesh(studio%document,target,[2,2,3],.true.,0,built,error,counts, &
            synchronize=.false.,diagnostic=issue)
        call check_result(ut, ti, check_group, 'Rejected sizing leaves the assembly and history intact', &
            issue%get_code()==1502.and.error==issue%get_message().and.studio%document%mesh_count()==0.and. &
            interface_preview_revision(studio)==revision)
        call generate_document_mesh(studio%document,target,[2,2,3],.true.,0,built,error,counts, &
            synchronize=.true.,diagnostic=issue)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(mesh=>studio%document%meshes(built%id))
            call check_result(ut, ti, check_group, &
                'Selected counts stitch one shared face and clear diagnostics', &
                issue%ok.and.built%cells==60.and.mesh%synchronize.and.size(mesh%connected_points)==3*120.and. &
                size(mesh%connected_cells)==8*60.and.all(mesh%parts(1)%samples==[3,6,4]))
        end associate
        studio%home_active=.false.
        args=QJsonObject()
        call args%insert('scope','mesh_parts')
        call args%insert('mesh_id',built%id)
        call args%insert('limit',1)
        call execute_operation(studio,'inspect',args,result)
        row=result%objectValue('mesh')
        page=row%arrayValue('patch_cells')
        call check_result(ut, ti, check_group, 'Inspect one mesh part without changing selection', &
            result%boolValue('ok').and.result%boolValue('has_more').and.page%size()==1.and. &
            result%intValue('next_offset')==1.and.row%intValue('patch_cell_count')==2.and.studio%selected_mesh==0)
        call page%delete()
        call row%delete()
        call args%delete()
        call result%delete()
        call undo_document_edit(studio%document,undo)
        call check_result(ut, ti, check_group, &
            'One Undo restores the unmeshed assembly',undo%changed.and.studio%document%mesh_count()==0)
    end subroutine check_assistant_mesh_preview

end module test_studio_assistant_inspection
