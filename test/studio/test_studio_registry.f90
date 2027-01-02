module test_studio_registry
    use test_studio_checks, only: check_result, require_result, fail_case
    use forunittest, only: unit_tests
    use qt, only: QJsonObject
    use forcad_studio_mcp_mailbox, only: mcp_mailbox
    use forcad_studio_commands, only: undo_patch_command, geometry_edges_command
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_ai, only: append_studio_assistant_mcp_event
    use forcad_studio_mcp_bridge, only: studio_bridge
    use forcad_studio_mcp_inspection, only: design_revision
    use forcad_studio_state, only: studio_t, dp
    use forcad_studio_operations, only: activate_command, execute_operation, prepare_operation, requires_approval
    use forcad_studio_edit_history, only: document_undo_stamp
    use test_studio_assistant_requests, only: object, submit, wait_for_review, receive_response, issue, rectangle
    use test_studio_assistant_mailbox, only: check_mailbox_limits, check_project_sessions, check_capture
    use test_studio_assistant_display, only: check_light_sources, check_lens_controls, check_light_requests, &
        check_material_edits
    use test_studio_assistant_parameters, only: check_links
    implicit none(type, external)
    private

    integer, parameter, public :: registry_checks = 254
    public :: run_registry_tests

    character(*), parameter :: check_group = 'studio_registry'

contains

    subroutine check_direct_commands(ut,ti,w)
        use forcad_studio_commands, only: units_command, viewport_layer_base
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target,intent(inout) :: w
        type(QJsonObject) :: result
        integer(int64) :: before,hidden
        logical :: original

        before=document_undo_stamp(w%document)
        original=w%layers(2)
        call activate_command(w,units_command)
        call issue(w,result,'{"command":"display.wire-layer"}')
        call activate_command(w,viewport_layer_base+1)
        call check_result(ut,ti,check_group,'Named and native layer toggles keep the active editor open', &
            result%boolValue('changed').and.w%unit_tool%active.and.(original.eqv.w%layers(2)).and. &
            document_undo_stamp(w%document)==before)
        call result%delete()
        call w%strip%dismiss_editor()

        call issue(w,result,'{"command":"display.hide-selection"}')
        hidden=document_undo_stamp(w%document)
        call check_result(ut,ti,check_group,'A visibility edit reports the committed change', &
            result%boolValue('ok').and.result%boolValue('changed').and.hidden/=before)
        call result%delete()
        call issue(w,result,'{"command":"display.hide-selection"}')
        call check_result(ut,ti,check_group,'Hiding an already hidden selection reports no change', &
            result%boolValue('ok').and..not.result%boolValue('changed',.true.).and.document_undo_stamp(w%document)==hidden)
        call result%delete()
        call issue(w,result,'{"command":"display.isolate"}')
        call check_result(ut,ti,check_group,'Isolating a hidden selection returns the GUI failure', &
            .not.result%boolValue('ok').and.index(result%stringValue('error'),'visible scene item')>0.and. &
            document_undo_stamp(w%document)==hidden)
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut,ti,check_group,'One Undo restores the original visibility',document_undo_stamp(w%document)==before)
    end subroutine check_direct_commands

    subroutine check_view_actions(ut,ti,w)
        use forcad_studio_commands, only: direct_nurbs_command, sampling_command, lighting_output_command
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target,intent(inout) :: w
        type(QJsonObject) :: result,args
        character(:),allocatable :: name,error
        integer(int64) :: before
        logical :: original

        before=document_undo_stamp(w%document)
        original=w%options%nurbs()
        call issue(w,result,'{"command":"view.direct-nurbs"}')
        call check_result(ut,ti,check_group,'Direct NURBS changes the shared view without editing the model', &
            result%boolValue('ok').and.result%boolValue('changed').and.(result%boolValue('enabled').neqv.original).and. &
            (w%options%nurbs().neqv.original).and.document_undo_stamp(w%document)==before)
        call result%delete()
        call activate_command(w,direct_nurbs_command)
        call activate_command(w,sampling_command)
        call issue(w,result,'{"command":"view.sampling","arguments":{"target_fps":42}}')
        call check_result(ut,ti,check_group,'Sampling opens the existing editor and accepts only quality options', &
            w%widgets%ribbon%quality_button%isChecked().and.result%boolValue('ok').and. &
            nint(w%viewport_quality%target_fps)==42.and.(w%options%nurbs().eqv.original))
        call result%delete()
        call issue(w,result,'{"command":"view.sampling","arguments":{"canvas_only":true}}')
        call check_result(ut,ti,check_group,'Named sampling cannot modify the workspace layout', &
            .not.result%boolValue('ok').and..not.w%canvas_only.and.document_undo_stamp(w%document)==before)
        call result%delete()
        call w%widgets%ribbon%quality_button%setChecked(.false.)
        call activate_command(w,lighting_output_command)
        name='execute'
        args=object('{"command":"display.output","arguments":{"hdr":true,"compression":0.5}}')
        call prepare_operation(w,name,args,error)
        call check_result(ut,ti,check_group,'Lighting output selects the Output page and requests a reviewed lighting edit', &
            w%material%lighting.and.w%material%mode%currentIndex()==2.and.len(error)==0.and.name=='set_material'.and. &
            args%stringValue('action')=='lighting'.and.requires_approval(name,args))
        call args%delete()
        call w%strip%dismiss_editor()
    end subroutine check_view_actions

    subroutine check_explicit_target(ut,ti,w)
        use forcad_studio_labels, only: integer_text
        use qt, only: QJsonArray
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target,intent(inout) :: w
        type(QJsonObject) :: args,result,item,schema
        type(QJsonArray) :: matches,required
        integer(int64) :: before
        logical :: needs_target
        integer :: patch,mesh,i
        character(*),parameter :: prefix='{"command":"knots.insert","arguments":{"axis":"U","value":0.5,"target":{"kind":"surface","id":'
        character(:),allocatable :: name,error

        before=document_undo_stamp(w%document)
        patch=w%document%patches%active_id(2)
        mesh=w%document%mesh_count()
        args=object('{"kind":"mesh","id":'//integer_text(mesh)//'}')
        call execute_operation(w,'select',args,result)
        call args%delete()
        call result%delete()
        args=object('{"query":"knots.insert","include_schema":true}')
        call execute_operation(w,'list_commands',args,result)
        matches=result%arrayValue('commands')
        item=matches%objectAt(0)
        schema=item%objectValue('inputSchema')
        required=schema%arrayValue('required')
        needs_target=.false.
        do i=0,required%size()-1
            if(required%stringAt(i)=='target')needs_target=.true.
        end do
        call check_result(ut,ti,check_group,'Discovery reports the explicit target needed with a mesh selected', &
            item%stringValue('name')=='knots.insert'.and.item%boolValue('requires_explicit_target').and. &
            item%stringValue('target_field')=='target'.and.needs_target)
        call required%delete()
        call schema%delete()
        call item%delete()
        call matches%delete()
        call args%delete()
        call result%delete()
        name='execute'
        args=object(prefix//integer_text(patch)//'}}}')
        call prepare_operation(w,name,args,error)
        call check_result(ut,ti,check_group,'An explicit surface is reviewable with a mesh selected', &
            w%selected_mesh==mesh.and.len(error)==0.and.name=='edit_patch'.and.requires_approval(name,args))
        call args%delete()
        call issue(w,result,prefix//'2147483647}}}')
        call check_result(ut,ti,check_group,'An unavailable explicit target cannot fall back to the selection', &
            .not.result%boolValue('ok').and.w%selected_mesh==mesh.and.document_undo_stamp(w%document)==before)
        call result%delete()
        call issue(w,result,'{"command":"knots.insert","arguments":{"axis":"U","value":0.5}}')
        call check_result(ut,ti,check_group,'A knot edit without a target still requires a patch', &
            .not.result%boolValue('ok').and.document_undo_stamp(w%document)==before)
        call result%delete()

        args=object('{"items":[{"kind":"mesh","id":'//integer_text(mesh)//'},{"kind":"surface","id":'//integer_text(patch)//'}]}')
        call execute_operation(w,'set_selection',args,result)
        call args%delete()
        call result%delete()
        call issue(w,result,'{"command":"mesh.generate","arguments":{"cells":[2,2]}}')
        call check_result(ut,ti,check_group,'Implicit meshing refuses an ambiguous selection', &
            w%selection%count()==2.and..not.result%boolValue('ok').and.document_undo_stamp(w%document)==before)
        call result%delete()
        args=object('{"op":"insert_knot","axis":"U","value":0.5}')
        call execute_operation(w,'edit_patch',args,result)
        call check_result(ut,ti,check_group,'Implicit refinement refuses an ambiguous selection', &
            w%selection%count()==2.and..not.result%boolValue('ok').and.document_undo_stamp(w%document)==before)
        call args%delete()
        call result%delete()
    end subroutine check_explicit_target

    subroutine check_sketch_commands(ut,ti,w)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target,intent(inout) :: w
        type(QJsonObject) :: result,item
        character(:),allocatable :: stamp
        integer(int64) :: before
        logical :: ok

        before=document_undo_stamp(w%document)
        stamp=design_revision(w)
        call issue(w,result,'{"command":"design.sketch","arguments":{"design_revision":"'//stamp// &
            '","name":"Track","vertices":[[0,0],[4,2]],"constraints":[{"kind":"fix","a":1},'// &
            '{"kind":"horizontal","a":1,"b":2},{"kind":"dx","a":1,"b":2,"driver":1}],"dimensions":[{"value":6}]}}')
        item=result%objectValue('feature')
        call check_result(ut,ti,check_group,'A sketch command enables segment linking and returns the Core solver report', &
            w%widgets%ribbon%sketch_segment%isEnabled().and. &
            result%boolValue('ok').and.item%contains('free_dof').and.item%intValue('free_dof')==0.and.item%intValue('vertices')==2)
        call item%delete()
        call result%delete()
        call issue(w,result,'{"command":"design.sketch-edge","arguments":{"design_revision":"'//stamp// &
            '","name":"Stale","segment":1}}')
        ok=.not.result%boolValue('ok')
        call result%delete()
        call issue(w,result,'{"command":"design.sketch-edge","arguments":{"design_revision":"'//design_revision(w)// &
            '","name":"Rail","segment":1}}')
        item=result%objectValue('feature')
        call check_result(ut,ti,check_group,'Only the current revision can link the first segment', &
            ok.and.result%boolValue('ok').and.item%intValue('segment')==1.and.item%intValue('sketch')>0.and. &
            .not.w%widgets%ribbon%sketch_segment%isEnabled())
        call item%delete()
        call result%delete()
        if(document_undo_stamp(w%document)/=before)call activate_command(w,undo_patch_command)
        if(document_undo_stamp(w%document)/=before)call activate_command(w,undo_patch_command)
        call check_result(ut,ti,check_group,'Two undos remove the segment and its sketch',document_undo_stamp(w%document)==before)
    end subroutine check_sketch_commands

    subroutine check_independent_move(ut,ti,w,initial)
        use forcad_studio_patch, only: single_patch_controls
        use forcad_studio_labels, only: integer_text
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target,intent(inout) :: w
        integer,intent(in) :: initial
        type(QJsonObject) :: args,result
        type(single_patch_controls) :: source(2),current
        integer :: i
        integer(int64) :: stamp
        logical :: ok

        stamp=document_undo_stamp(w%document)
        do i=1,2
            call w%document%patches%read_controls(2,source(i),initial+i)
        end do
        args=object('{"items":[{"kind":"surface","id":'//integer_text(initial+1)// &
            '},{"kind":"surface","id":'//integer_text(initial+2)//'}]}')
        call execute_operation(w,'set_selection',args,result)
        ok=result%boolValue('ok')
        call args%delete()
        call result%delete()
        call issue(w,result,'{"command":"model.move","arguments":{"offset":[0,0,5]}}')
        ok=ok.and.result%boolValue('ok').and.w%selection%count()==2
        call result%delete()
        do i=1,2
            call w%document%patches%read_controls(2,current,initial+i)
            ok=ok.and.all(abs(current%points(3,:)-source(i)%points(3,:)-5)<1.0e-10_dp)
        end do
        call check_result(ut,ti,check_group,'Independent selected surfaces move together and remain selected',ok)
        if(document_undo_stamp(w%document)/=stamp)call activate_command(w,undo_patch_command)
        ok=document_undo_stamp(w%document)==stamp
        do i=1,2
            call w%document%patches%read_controls(2,current,initial+i)
            ok=ok.and.all(current%points==source(i)%points)
        end do
        call check_result(ut,ti,check_group,'One undo restores all controls of both surfaces',ok)
    end subroutine check_independent_move

    subroutine check_inline_fit(ut,ti,w)
        use forcad_studio_commands, only: fit_bspline_command
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target,intent(inout) :: w
        integer(int64) :: before
        integer :: initial
        logical :: ok

        before=document_undo_stamp(w%document)
        initial=w%document%patches%patch_count(2)
        call activate_command(w,fit_bspline_command)
        associate(r=>w%refinement)
            call r%geometry_input%setText('2 2; 0 0 0 0 0; 1 0 1 0 0; 0 1 0 1 0; 1 1 1 1 x')
            call r%action%click()
            ok=r%active.and.document_undo_stamp(w%document)==before
            call r%geometry_input%setText('2 2; 0 0 0 0 0; 1 0 1 0 0; 0 1 0 1 0; 1 1 1 1 1')
            call r%action%click()
            ok=ok.and..not.r%active.and.w%document%patches%patch_count(2)==initial+1.and. &
                index(w%status%currentMessage(),'4 samples')>0
        end associate
        if(document_undo_stamp(w%document)/=before)call activate_command(w,undo_patch_command)
        call check_result(ut,ti,check_group,'The sample table rejects bad data and reports a single undoable fit', &
            ok.and.document_undo_stamp(w%document)==before)
    end subroutine check_inline_fit

    subroutine check_bezier_bar(ut,ti,w)
        use forcad_studio_commands, only: bezier_command
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target,intent(inout) :: w
        integer(int64) :: before
        integer :: initial
        logical :: ok

        initial=w%document%patches%patch_count(2)
        before=document_undo_stamp(w%document)
        call activate_command(w,bezier_command)
        call w%refinement%steps%setValue(2)
        call w%refinement%action%click()
        ok=w%document%patches%patch_count(2)==initial+1
        if(ok)ok=index(w%document%patches%patch_name(2,initial+1),'Bézier 2')>0
        if(document_undo_stamp(w%document)/=before)call activate_command(w,undo_patch_command)
        call check_result(ut,ti,check_group,'The Bézier strip extracts only the specified second span', &
            ok.and.document_undo_stamp(w%document)==before)
        call activate_command(w,bezier_command)
        call w%refinement%source_action%click()
        ok=w%document%patches%patch_count(2)==initial+2
        if(document_undo_stamp(w%document)/=before)call activate_command(w,undo_patch_command)
        call check_result(ut,ti,check_group,'All spans publish together and one Undo restores the original surface', &
            ok.and.document_undo_stamp(w%document)==before)
    end subroutine check_bezier_bar

    subroutine run_registry_tests(ut,ti,directory)
        use test_studio_widget_fixtures, only: open_test_window
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: w
        type(studio_bridge), target :: bridge
        type(QJsonObject) :: args,result,reason
        type(mcp_mailbox) :: mailbox
        character(:),allocatable :: name,error,session,review,previous_revision
        integer(int64) :: before,created
        integer :: initial

        call open_test_window(w, directory, 1180, 740)
        call check_view_actions(ut,ti,w)
        call check_sketch_commands(ut,ti,w)
        before=document_undo_stamp(w%document)
        initial=w%document%patches%patch_count(2)

        call issue(w, result, '{"command":"display.edges","arguments":{"enabled":false}}')
        call check_result(ut, ti, check_group, &
            'An explicit switch state reaches the viewport',result%boolValue('ok').and..not.w%geometry_edges)
        call result%delete()
        call issue(w, result, '{"command":"display.edges","arguments":{"enabled":false}}')
        call check_result(ut, ti, check_group, &
            'Repeating a switch is idempotent',result%boolValue('ok').and..not.w%geometry_edges.and. &
            .not.result%boolValue('changed',.true.))
        call result%delete()
        args=object('{"enabled":true}')
        call activate_command(w,geometry_edges_command,args,result)
        call check_result(ut, ti, check_group, &
            'A native command can set the same state without a history entry',result%boolValue('ok').and.w%geometry_edges.and. &
            document_undo_stamp(w%document)==before)
        call args%delete()
        call result%delete()
        call issue(w, result, '{"command":"display.edges","arguments":{"enabled":"false"}}')
        call check_result(ut, ti, check_group, &
            'Switch inputs must be booleans',.not.result%boolValue('ok').and.w%geometry_edges.and. &
            index(result%stringValue('error'),'enabled')>0)
        call result%delete()
        call issue(w, result, '{"command":"project.folder"}')
        call check_result(ut, ti, check_group, 'A local dialog cannot be invoked by name',.not.result%boolValue('ok'))
        call result%delete()
        call issue(w, result, &
            '{"command":"model.rectangle","arguments":{"op":"box","name":"Panel","origin":[0,0,0],"values":[20,40,5]}}')
        call check_result(ut, ti, check_group, &
            'A named operation cannot be overridden by another operation',.not.result%boolValue('ok').and. &
            index(result%stringValue('error'),'op')>0.and.document_undo_stamp(w%document)==before)
        call result%delete()

        name='execute'
        args=object(rectangle)
        call prepare_operation(w,name,args,error)
        call check_result(ut, ti, check_group, &
            'Approval receives a validated model step before construction',len(error)==0.and.name=='build_model'.and. &
            args%contains('steps').and.requires_approval(name,args).and.document_undo_stamp(w%document)==before)
        call args%delete()
        call issue(w, result, rectangle)
        created=document_undo_stamp(w%document)
        call check_result(ut, ti, check_group, &
            'Named rectangle creates one surface',result%boolValue('ok').and.created/=before.and. &
            w%document%patches%patch_count(2)==initial+1)
        call result%delete()
        call check_inline_fit(ut,ti,w)
        call issue(w,result,'{"command":"model.fit-bspline","arguments":{"counts":[2,2],"parameters":[[0,0],[1,0],[0,1],[1,1]],'// &
            '"points":[[0,0,0],[1,0,0],[0,1,0],[1,1,1]]}}')
        call check_result(ut,ti,check_group,'Named surface fitting reports a converged, separate patch', &
            result%boolValue('ok').and.result%boolValue('converged').and.result%doubleValue('max_residual')<1.0e-10_dp.and. &
            result%intValue('sample_count')==4.and.len(result%stringValue('unit'))>0.and.w%document%patches%patch_count(2)==initial+2)
        if(result%boolValue('ok'))call check_independent_move(ut,ti,w,initial)
        if(result%boolValue('ok'))call activate_command(w,undo_patch_command)
        call result%delete()
        call issue(w,result,'{"command":"model.bezier","arguments":{"element":1}}')
        call check_result(ut,ti,check_group,'Named Bézier extraction publishes one requested piece', &
            result%boolValue('ok').and.result%intValue('created_count')==1.and.w%document%patches%patch_count(2)==initial+2)
        if(result%boolValue('ok'))call activate_command(w,undo_patch_command)
        call result%delete()
        call check_direct_commands(ut,ti,w)
        name='execute'
        args=object('{"command":"model.mirror","arguments":{"plane":"XY","preview":true}}')
        call prepare_operation(w,name,args,error)
        call check_result(ut, ti, check_group, &
            'A read-only pattern check uses the native approval policy',len(error)==0.and.name=='pattern_selection'.and. &
            .not.requires_approval(name,args))
        call args%delete()
        call issue(w, result, '{"command":"model.move","arguments":{"offset":[0,0,5]}}')
        call check_result(ut, ti, check_group, &
            'Move uses the selected geometry',result%boolValue('ok').and.document_undo_stamp(w%document)/=created)
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Native Undo reverts just the named move',document_undo_stamp(w%document)==created)
        call issue(w, result, '{"command":"knots.insert","arguments":{"axis":"U","value":0.5}}')
        call check_result(ut, ti, check_group, &
            'A named knot edit uses the patch handler',result%boolValue('ok').and.document_undo_stamp(w%document)/=created)
        call result%delete()
        call check_bezier_bar(ut,ti,w)
        call issue(w, result, '{"command":"model.undo"}')
        call check_result(ut, ti, check_group, &
            'One named Undo restores the original surface',result%boolValue('ok').and.document_undo_stamp(w%document)==created)
        call result%delete()
        call issue(w, result, '{"command":"mesh.generate","arguments":{"cells":[3,4]}}')
        call check_result(ut, ti, check_group, &
            'A named mesh operation accepts sizing',result%boolValue('ok').and.document_undo_stamp(w%document)/=created)
        call result%delete()
        call check_explicit_target(ut,ti,w)
        args=QJsonObject()
        call args%insert('kind','surface')
        call args%insert('id',w%document%patches%active_id(2))
        call execute_operation(w,'select',args,result)
        call check_result(ut, ti, check_group, &
            'Select the meshed surface for export',result%boolValue('ok').and.w%selected_mesh==0)
        call args%delete()
        call result%delete()
        call issue(w, result, '{"command":"mesh.export","arguments":{"path":"registered-mesh.vtk"}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, 'Mesh export failed: '//result%stringValue('error'))
            return
        end if
        if (.not. require_result(ut, ti, check_group, 'Mesh export uses the selected source', &
            result%stringValue('source') == 'mesh')) return
        call check_result(ut, ti, check_group, &
            'Export from the source writes the twelve generated quads',exported_quads(directory//'registered-mesh.vtk'))
        call result%delete()
        call issue(w, result, '{"command":"model.undo"}')
        call check_result(ut, ti, check_group, &
            'One Undo removes the mesh',result%boolValue('ok').and.document_undo_stamp(w%document)==created)
        call result%delete()
        call issue(w, result, '{"command":"model.undo"}')
        call check_result(ut, ti, check_group, &
            'One Undo removes the original surface',result%boolValue('ok').and.document_undo_stamp(w%document)==before.and. &
            w%document%patches%patch_count(2)==initial)
        call result%delete()
        call bridge%bind(w,append_studio_assistant_mcp_event)
        session=bridge%start(for_assistant=.true.,require_approval=.true.)
        call check_mailbox_limits(ut, ti, w, bridge, session, before)
        call check_light_requests(ut, ti, w, bridge, session, before)
        call check_light_sources(ut, ti, w, bridge, session, before)
        if (.not. submit(ut, ti, mailbox, session, '{"command":"model.rectangle","arguments":{"name":"Incomplete"}}')) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        reason=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'An invalid command is rejected before approval',reason%intValue('code')==2101.and. &
            .not.result%boolValue('ok').and. &
            len(result%stringValue('error'))>0.and.document_undo_stamp(w%document)==before)
        call reason%delete()
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, rectangle)) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        block
            type(studio_bridge) :: inactive

            call inactive%decide(.true.)
            call check_result(ut, ti, check_group, 'Only the owning bridge can inspect and approve construction', &
                len(inactive%pending_approval()) == 0 .and. bridge%pending_approval() == review .and. &
                bridge%owns(w) .and. index(review, 'Panel') > 0 .and. document_undo_stamp(w%document) == before)
        end block
        call bridge%decide(.false.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        reason=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Denying a named action leaves the document unchanged',reason%intValue('code')==2103.and. &
            result%boolValue('denied').and.document_undo_stamp(w%document)==before)
        call reason%delete()
        call result%delete()
        previous_revision=design_revision(w)
        if (.not. submit(ut, ti, mailbox, session, '{"if_revision":"'//previous_revision//'",'//rectangle(2:))) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, 'The approved operation commits exactly once',result%boolValue('ok').and. &
            result%stringValue('design_revision')==design_revision(w).and. &
            w%document%patches%patch_count(2)==initial+1)
        call result%delete()
        args=QJsonObject()
        call args%insert('if_revision',previous_revision)
        call execute_operation(w,'inspect_view',args,result)
        call check_result(ut, ti, check_group, &
            'A fresh view of the same project reports the intervening edit',result%boolValue('ok').and. &
            result%boolValue('revision_changed').and.result%stringValue('design_revision')==design_revision(w))
        call result%delete()
        call args%insert('light_offset',1)
        call execute_operation(w,'inspect_view',args,result)
        call check_result(ut, ti, check_group, 'An outdated lighting page cannot mix revisions',.not.result%boolValue('ok'))
        call result%delete()
        call args%remove('light_offset')
        call args%insert('zoom',2)
        call execute_operation(w,'set_camera',args,result)
        call check_result(ut, ti, check_group, 'An outdated camera edit is still rejected',.not.result%boolValue('ok'))
        call result%delete()
        call args%delete()
        call check_capture(ut, ti, w, bridge, session, directory, .true.)
        call check_material_edits(ut, ti, w, bridge, session)
        if (.not. submit(ut, ti, mailbox, session, '{"command":"model.move","arguments":{"offset":[0,0,5]}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call activate_command(w,undo_patch_command)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        reason=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Undo invalidates a pending transform approval',reason%intValue('code')==2102.and. &
            result%boolValue('approval_invalidated').and. &
            document_undo_stamp(w%document)==before)
        call reason%delete()
        call result%delete()
        session=bridge%start(for_assistant=.true.,require_approval=.false.)
        if (.not. submit(ut, ti, mailbox, session, rectangle)) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, &
            'Automatic approval performs the same construction',result%boolValue('ok').and. &
            w%document%patches%patch_count(2)==initial+1)
        call result%delete()
        call check_capture(ut, ti, w, bridge, session, directory, .false.)
        if (.not. submit(ut, ti, mailbox, session, '{"command":"model.undo"}')) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, &
            'Automatically approved edits undo as one step',result%boolValue('ok').and.document_undo_stamp(w%document)==before)
        call result%delete()
        call check_links(ut, ti, w, bridge, directory)
        call check_lens_controls(ut, ti, w)
        call check_project_sessions(ut, ti, w, bridge, directory)
        call bridge%finish()
        call w%window%delete()

    end subroutine run_registry_tests

    logical function exported_quads(path) result(valid)
        character(*),intent(in) :: path
        character(96) :: line
        character(16) :: keyword
        integer :: unit,ios,cr,count,entries,cells(5,12),types(12)

        valid = .false.
        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        do
            read(unit, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (index(line, 'CELLS ') == 1) exit
        end do
        if (ios == 0) then
            cr = index(line, achar(13))
            if (cr > 0) line(cr:) = ' '
            read(line, *, iostat=ios) keyword, count, entries
        end if
        if (ios == 0) valid = keyword == 'CELLS' .and. count == 12 .and. entries == 60
        if (valid) then
            read(unit, *, iostat=ios) cells
            if (ios == 0) read(unit, *, iostat=ios) keyword, count
            if (ios == 0) read(unit, *, iostat=ios) types
            valid = ios == 0
            if (valid) valid = keyword == 'CELL_TYPES' .and. count == 12 .and. all(cells(1,:) == 4) .and. all(types == 9)
        end if
        close(unit, status='delete')
    end function exported_quads

end module test_studio_registry
