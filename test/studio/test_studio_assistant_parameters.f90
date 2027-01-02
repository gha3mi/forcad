module test_studio_assistant_parameters
    use test_studio_checks, only: check_result, require_result, setup_failed, fail_case
    use forunittest, only: unit_tests
    use qt, only: QJsonObject, QApplication_processEvents
    use forcad_studio_mcp_mailbox, only: mcp_mailbox
    use forcad_studio_commands, only: inspect_design_command
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk
    use forcad_studio_mcp_bridge, only: studio_bridge
    use forcad_studio_state, only: studio_t
    use forcad_studio_ui, only: invoke_command
    use forcad_studio_operations, only: execute_operation
    use forcad_studio_edit_history, only: document_undo_stamp
    use test_studio_assistant_requests, only: object, submit, wait_for_review, receive_response, issue
    use test_studio_assistant_materials, only: check_shared_materials
    implicit none(type, external)
    private

    public :: check_links

    character(*), parameter :: check_group = 'studio_assistant_parameters'

contains

    subroutine check_parameter_editor(ut, ti, w, directory)
        use forcad_studio_document, only: studio_document_t
        use forcad_studio_project_file, only: save_project_document,open_project_document
        use qt, only: QTableWidgetItem,QHeaderView,QLineEdit,QKeyEvent,QEvent_KeyPress,Qt_Key_Return,Qt_Key_Tab, &
            QCoreApplication_sendEvent
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        character(:), allocatable :: error
        type(QJsonObject) :: result
        type(QLineEdit) :: field
        type(QKeyEvent) :: event
        logical :: delivered
        type(QHeaderView) :: header
        type(studio_document_t) :: loaded
        type(QTableWidgetItem) :: cell
        character(:),allocatable :: revision,path,formula
        character(*),parameter :: start='{"command":"design.edit","arguments":{"design_revision":"'
        real(rk) :: x
        integer(int64) :: stamp,initial_stamp
        integer :: i

        call invoke_command(w,inspect_design_command)
        call QApplication_processEvents()
        stamp=document_undo_stamp(w%document)
        initial_stamp=stamp
        associate(v=>w%parameters,c=>w%document%patches)
            call check_result(ut, ti, check_group, &
                'Model parameters are available before geometry',v%page%isVisible().and.v%creating)
            cell=v%table%item(0,0)
            call cell%setText('Pitch')
            call v%fx%setCurrentIndex(1)
            call QApplication_processEvents()
            call v%table%findChild('studioExpression',field)
            if (.not. require_result(ut, ti, check_group, 'Verify a new expression cell', &
                .not. field%isNull())) return
            call check_result(ut, ti, check_group, 'Function picker inserts a call at the cursor',field%text()=='sin()'.and. &
                field%intProperty('cursorPosition')==4)
            call field%setText('12')
            event=QKeyEvent(QEvent_KeyPress,Qt_Key_Return)
            delivered=QCoreApplication_sendEvent(field,event)
            call event%delete()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'New driving length is a single document edit',delivered.and..not.v%creating.and. &
                v%table%rowCount()==1.and.document_undo_stamp(w%document)/=stamp)
            stamp=document_undo_stamp(w%document)
            call v%add%click()
            call QApplication_processEvents()
            call v%table%findChild('studioParameterName',field)
            if (.not. require_result(ut, ti, check_group, 'Verify an inline name editor', &
                .not. field%isNull())) return
            call field%setText('Pitch')
            event=QKeyEvent(QEvent_KeyPress,Qt_Key_Tab)
            delivered=QCoreApplication_sendEvent(field,event)
            call event%delete()
            call QApplication_processEvents()
            call v%table%findChild('studioExpression',field)
            if (.not. require_result(ut, ti, check_group, 'Tab must open an expression cell', &
                .not. field%isNull())) return
            cell=v%table%item(1,0)
            if(.not.delivered.or.v%table%currentColumn()/=1.or.cell%text()/='Pitch')then
                call fail_case(ut, ti, check_group, 'Tab must transfer the draft name and select its expression')
                return
            end if
            call field%setText('2*')
            event=QKeyEvent(QEvent_KeyPress,ichar('P'),text='P')
            delivered=QCoreApplication_sendEvent(field,event)
            call event%delete()
            call check_result(ut, ti, check_group, &
                'Tab opens the same editor with completion after an operator',delivered.and. &
                v%completion%currentCompletion()=='2*Pitch')
            call field%setText('6')
            call v%save%setFocus()
            call QApplication_processEvents()
            call v%save%click()
            call check_result(ut, ti, check_group, 'A duplicate name keeps the draft intact without changing history', &
                v%creating.and.v%table%rowCount()==2.and.document_undo_stamp(w%document)==stamp)
            call v%table%setCurrentCell(0,0)
            call check_result(ut, ti, check_group, 'Selecting the original row discards the draft without an edit', &
                .not.v%creating.and.v%table%rowCount()==1.and.document_undo_stamp(w%document)==stamp)
            call issue(w, result, '{"command":"design.inspect"}')
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue(w, result, &
                start//revision//'","action":"create","name":"Half","quantity":"length","input":{"expression":"Pitch/2"}}}')
            call check_result(ut, ti, check_group, &
                'Assistant and Parameters use the same project graph',result%boolValue('ok').and.v%table%rowCount()==2)
            call result%delete()
            header=v%table%verticalHeader()
            call v%scope%setCurrentIndex(2)
            call check_result(ut, ti, check_group, &
                'Derived filter shows just the linked expression',v%selected==2.and.header%isSectionHidden(0).and. &
                .not.header%isSectionHidden(1))
            call v%scope%setCurrentIndex(0)
            call v%search%setText('hAlF')
            call check_result(ut, ti, check_group, &
                'Search ignores case',v%selected==2.and.header%isSectionHidden(0).and..not.header%isSectionHidden(1))
            call v%search%clear()
            if (.not. require_result(ut, ti, check_group, 'Verify two project parameters', &
                v%table%rowCount() == 2)) return
            cell=v%table%item(0,0)
            call cell%setText('Spacing')
            call c%design%model%parameter('Half',x,formula)
            call check_result(ut, ti, check_group, &
                'Rename rewrites references without changing values',formula=='Spacing/2'.and.x==6)
            stamp=document_undo_stamp(w%document)
            cell=v%table%item(0,1)
            call cell%setText('Half')
            cell=v%table%item(1,1)
            call cell%setText('3 deg')
            call check_result(ut, ti, check_group, &
                'Cycle and incompatible unit edits leave history untouched',document_undo_stamp(w%document)==stamp)
            call v%table%setCurrentCell(1,0)
            call v%copy%click()
            cell=v%table%item(2,1)
            call check_result(ut, ti, check_group, &
                'Duplicate preserves the original expression',v%table%rowCount()==3.and.cell%text()=='Spacing/2')
            call issue(w, result, '{"command":"design.inspect"}')
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue(w, result, start//revision//'","action":"delete","parameter":"Spacing"}}')
            call check_result(ut, ti, check_group, &
                'A used driver cannot be deleted',.not.result%boolValue('ok').and.c%design%model%id('Spacing')==1)
            call result%delete()
            call issue(w, result, start//revision//'","action":"delete","parameter":"Half"}}')
            call check_result(ut, ti, check_group, &
                'Removing an unused middle parameter preserves later IDs',result%boolValue('ok').and. &
                c%design%local_handle(2)==0.and.c%design%model%id('Half_copy')==3)
            call result%delete()
            call issue(w, result, '{"command":"design.inspect"}')
            call check_result(ut, ti, check_group, 'Retired parameters are excluded from inspection',result%intValue('total')==2)
            call result%delete()
            call issue(w, result, '{"command":"design.inspect"}')
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue(w, result, start//revision//'","action":"create","name":"Slope","quantity":"angle","input":{"value":30}}}')
            if (.not.result%boolValue('ok')) then
                call fail_case(ut, ti, check_group, result%stringValue('error'))
                return
            end if
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue(w, result, &
                start//revision//'","action":"create","name":"Ratio","quantity":"number","input":{"expression":"sin(Slope)"}}}')
            call check_result(ut, ti, check_group, &
                'A unitless parameter can follow an angle in degrees',result%boolValue('ok').and.v%table%rowCount()==4)
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue(w, result, start//revision//'","action":"duplicate","parameter":"Ratio","name":"Factor"}}')
            call check_result(ut, ti, check_group, &
                'Assistant duplicates expressions as project parameters',result%boolValue('ok').and.v%table%rowCount()==5)
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue(w, result, start//revision//'","action":"rename","parameter":"Slope","name":"Inclination"}}')
            call check_result(ut, ti, check_group, &
                'Assistant renames a driver and updates both formulas',result%boolValue('ok').and.v%table%rowCount()==5)
            call result%delete()
            path=directory//'parameters.fcad'
            call save_project_document(w%document,path,error,remember_path=.false.)
            if (setup_failed(ut, ti, check_group, error)) return
            call open_project_document(loaded,path,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call loaded%patches%design%model%parameter('Half_copy',x,formula)
            call check_result(ut, ti, check_group, &
                'An empty geometry project keeps named inputs and sparse IDs',x==6.and.formula=='Spacing/2'.and. &
                loaded%patches%design%local_handle(3)==2)
            call loaded%patches%design%model%parameter('Factor',x,formula)
            call check_result(ut, ti, check_group, &
                'Project file preserves units and renamed dependencies',abs(x-0.5_rk)<100*epsilon(x).and. &
                formula=='sin(Inclination)'.and.loaded%patches%design%links(3)%angle.and.loaded%patches%design%links(5)%number)
            do i=1,4
                call issue(w, result, '{"command":"model.undo"}')
                if (.not.result%boolValue('ok')) then
                    call fail_case(ut, ti, check_group, result%stringValue('error'))
                    return
                end if
                call result%delete()
            end do
            call issue(w, result, '{"command":"model.undo"}')
            call check_result(ut, ti, check_group, &
                'Undo restores a removed parameter to its original handle',c%design%model%id('Half')==2.and.v%table%rowCount()==3)
            call result%delete()
            call issue(w, result, '{"command":"model.redo"}')
            call check_result(ut, ti, check_group, &
                'Redo removes exactly the restored parameter',c%design%model%id('Half')==0.and.v%table%rowCount()==2)
            call result%delete()
            do while(document_undo_stamp(w%document)/=initial_stamp)
                call issue(w, result, '{"command":"model.undo"}')
                if (.not.result%boolValue('ok')) then
                    call fail_case(ut, ti, check_group, result%stringValue('error'))
                    return
                end if
                call result%delete()
            end do
            call check_result(ut, ti, check_group, &
                'Undo of create and rename leaves a clean project',v%creating.and.size(v%ids)==0)
            call v%inspect%click()
        end associate
    end subroutine check_parameter_editor

    subroutine check_links(ut, ti, w, bridge, directory)
        use qt, only: QJsonArray,QTableWidgetItem
        use forcad_studio_parameter_editor, only: parse_parameter_number
        use forcad_core, only: frame_t => frame, model_t => model, volume_t => volume
        use forcad_studio_units, only: unit_mm
        use forcad_studio_labels, only: integer_text
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(:), allocatable :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        character(*), intent(in) :: directory
        type(QJsonObject) :: args, result
        type(QJsonObject) :: item
        type(frame_t) :: frame
        type(model_t) :: design
        type(volume_t) :: reference
        type(QTableWidgetItem) :: cell
        logical :: valid
        real(rk) :: corner(3),volume
        integer :: line_id,i
        type(QJsonArray) :: nodes,row
        character(:),allocatable :: revision,profile_stamp,driver,profile,solid,edit,first,area_name,volume_name,study
        integer(int64) :: original,extruded,updated
        real(rk),parameter :: tol=1.0e-8_rk

        w%document%model_unit=unit_mm
        w%document%display_unit=unit_mm
        call check_parameter_editor(ut, ti, w, directory)
        original=document_undo_stamp(w%document)
        session=bridge%start(for_assistant=.true.,require_approval=.true.)
        if (.not. submit(ut, ti, mailbox, session, '{"command":"design.inspect"}')) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        revision=result%stringValue('design_revision')
        call check_result(ut, ti, check_group, &
            'An empty design can be queried without approval',result%boolValue('ok').and.len(revision)>0.and. &
            result%intValue('total',-1)==0.and.document_undo_stamp(w%document)==original)
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, &
            '{"command":"model.rectangle","arguments":{"name":"Profile","origin":[0,0,0],"design_revision":"'//revision// &
            '","frame":{"origin":[10,20,30],"x_direction":[1,0,0],"z_direction":[0,-1,1]},'// &
            '"dimensions":[{"name":"Width","value":20},{"name":"Length","expression":"2*Width"}]}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Review shows the named driver and the formula before creation',index(review,'Width = 20')>0.and. &
            index(review,'Length = 2*Width')>0.and.document_undo_stamp(w%document)==original)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, 'Linked rectangle: '//result%stringValue('error'))
            return
        end if
        item=result%objectValue('feature')
        call check_result(ut, ti, check_group, &
            'A linked rectangle returns its feature and a new revision',item%stringValue('op')=='rectangle'.and. &
            item%intValue('inputs_count')==2.and.result%stringValue('design_revision')/=revision)
        area_name=item%stringValue('name')
        call item%delete()
        profile=integer_text(w%document%patches%active_id(2))
        profile_stamp=result%stringValue('design_revision')
        call result%delete()
        call issue(w, result, '{"command":"model.extrude","arguments":{"name":"Pad","kind":"surface","profiles":['//profile// &
            '],"distance":{"name":"Depth","value":5},"design_revision":"'//profile_stamp//'"}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, 'Linked extrude: '//result%stringValue('error'))
            return
        end if
        revision=result%stringValue('design_revision')
        solid=integer_text(w%document%patches%active_id(3))
        volume_name=w%document%patches%design%model%name(w%document%patches%linked_feature(3,w%document%patches%active_id(3)))
        extruded=document_undo_stamp(w%document)
        call result%delete()
        call issue(w,result,'{"command":"design.inspect","arguments":{"scope":"sweep","driver":"Depth","samples":[5,7],'// &
            '"target":{"kind":"volume","id":'//solid//'}}}')
        nodes=result%arrayValue('values')
        valid=result%boolValue('ok').and.nodes%size()==2.and.result%intValue('measure_power')==3
        if(valid)valid=all(abs(nodes%toDoubles()-[4000,5600])<tol)
        call nodes%delete()
        call result%delete()
        call issue(w,result,'{"command":"design.inspect","arguments":{"scope":"sensitivity","driver":"Depth","step":0.125,'// &
            '"target":{"kind":"volume","id":'//solid//'}}}')
        nodes=result%arrayValue('values')
        valid=valid.and.result%boolValue('ok').and.nodes%size()==1
        if(valid)valid=all(abs(nodes%toDoubles()-800)<tol)
        call nodes%delete()
        call check_result(ut,ti,check_group,'Assistant studies return ordered volume measures without editing the graph', &
            valid.and.document_undo_stamp(w%document)==extruded)
        call result%delete()
        study='{"command":"design.inspect","arguments":{"drivers":["Depth","Width"],"responses":["'// &
            area_name//'","'//volume_name//'"],'
        call issue(w,result,study//'"scope":"sweep","samples":[[5,20],[7,25]]}}')
        nodes=result%arrayValue('values')
        valid=result%boolValue('ok').and.nodes%size()==2.and.result%stringValue('design_revision')==revision
        if(valid)then
            row=nodes%arrayAt(1)
            valid=row%size()==2
            if(valid)valid=all(abs(row%toDoubles()-[1250,8750])<tol)
            call row%delete()
        end if
        call nodes%delete()
        nodes=result%arrayValue('response_units')
        valid=valid.and.nodes%stringAt(0)=='mm²'.and.nodes%stringAt(1)=='mm³'
        call nodes%delete()
        call result%delete()
        call issue(w,result,study//'"scope":"sensitivity","steps":[0.125,0.125]}}')
        nodes=result%arrayValue('values')
        valid=valid.and.result%boolValue('ok').and.nodes%size()==2
        if(valid)then
            row=nodes%arrayAt(0)
            valid=row%size()==2
            if(valid)valid=all(abs(row%toDoubles()-[0,80])<tol)
            call row%delete()
            row=nodes%arrayAt(1)
            valid=valid.and.row%size()==2
            if(valid)valid=all(abs(row%toDoubles()-[800,400])<tol)
            call row%delete()
        end if
        call nodes%delete()
        call check_result(ut,ti,check_group,'Ordered sweep and Jacobian match the inclined profile and extrusion',valid)
        call result%delete()
        call issue(w,result,study//'"scope":"sweep","samples":[[5,20],[7]]}}')
        valid=.not.result%boolValue('ok')
        call result%delete()
        call issue(w,result,study//'"scope":"sensitivity","steps":[0.125,0]}}')
        valid=valid.and..not.result%boolValue('ok')
        call result%delete()
        call issue(w,result,study//'"scope":"sweep","samples":[[7,25],[7,-3],[6,22]]}}')
        call check_result(ut,ti,check_group,'Invalid rows, steps and failed trials preserve the model and publish no values', &
            valid.and..not.result%boolValue('ok').and..not.result%contains('values').and.abs(solid_volume(w)-4000)<tol &
            .and.document_undo_stamp(w%document)==extruded)
        call w%inspector%edit_parameters%click()
        call check_result(ut, ti, check_group, 'Shared editor shows all three Assistant extrusion inputs', &
            abs(solid_volume(w)-4000)<tol.and.w%parameters%feature>0.and.count(w%parameters%inputs)==3)
        associate(v=>w%parameters)
            i=findloc(v%ids,w%document%patches%design%model%id('Depth'),dim=1)
            if(i>0)call v%table%setCurrentCell(i-1,0)
            call v%samples%setText('5 7')
            call v%sweep%click()
            valid=v%results%isVisible().and.v%results%rowCount()==2
            if(valid)then
                cell=v%results%item(1,1)
                valid=parse_parameter_number(w%widgets%interval_validator,cell%text(),volume)
                if(valid)valid=abs(volume-5600)<tol
            end if
            call v%samples%setText('0.125')
            call v%sensitivity%click()
            valid=valid.and.v%results%isVisible().and.v%results%rowCount()==1
            if(valid)then
                cell=v%results%item(0,1)
                valid=parse_parameter_number(w%widgets%interval_validator,cell%text(),volume)
                if(valid)valid=abs(volume-800)<tol
            end if
            call v%drivers%setText('Depth, Width')
            call v%responses%setText(area_name//', '//volume_name)
            call v%samples%setText('5 20 7 25')
            call v%sweep%click()
            valid=valid.and.v%results%isVisible().and.v%results%columnCount()==4.and.v%results%rowCount()==2
            if(valid)then
                cell=v%results%item(1,3)
                valid=parse_parameter_number(w%widgets%interval_validator,cell%text(),volume)
                if(valid)valid=abs(volume-8750)<tol
            end if
            call v%samples%setText('0.125 0.125')
            call v%sensitivity%click()
            valid=valid.and.v%results%isVisible().and.v%results%columnCount()==3.and.v%results%rowCount()==2
            if(valid)then
                cell=v%results%item(1,2)
                valid=parse_parameter_number(w%widgets%interval_validator,cell%text(),volume)
                if(valid)valid=abs(volume-400)<tol
            end if
        end associate
        call check_result(ut,ti,check_group,'The same feature and driver give identical native studies with no edits', &
            valid.and.document_undo_stamp(w%document)==extruded)
        call w%parameters%inspect%click()
        call result%delete()
        call issue(w, result, &
            '{"command":"design.inspect","arguments":{"target":{"kind":"volume","id":'//solid//'},"scope":"parameters","limit":1}}')
        call check_result(ut, ti, check_group, &
            'Feature parameters include inherited inputs and support paging',result%intValue('total')==3.and. &
            result%intValue('next_offset')==1)
        call result%delete()
        call issue(w, result, '{"command":"design.inspect","arguments":{"node":"Width"}}')
        nodes=result%arrayValue('definitions')
        item=nodes%objectAt(0)
        driver=integer_text(item%intValue('id'))
        call check_result(ut, ti, check_group, &
            'Width is a driving parameter shared by the length and profile',item%boolValue('driving').and. &
            item%intValue('users_count')==2.and.item%stringValue('unit')=='mm')
        call item%delete()
        call nodes%delete()
        call result%delete()
        call issue(w, result, '{"command":"design.inspect","arguments":{"node":'//driver//',"scope":"users","offset":1}}')
        nodes=result%arrayValue('definitions')
        call check_result(ut, ti, check_group, &
            'A numeric design id resolves its direct users',nodes%size()==1.and.result%intValue('total')==2)
        call nodes%delete()
        call result%delete()
        edit='{"command":"design.edit","arguments":{"parameter":'//driver//',"design_revision":"'
        first=edit//revision//'","input":{"value":30}}}'
        call issue(w, result, edit//profile_stamp//'","input":{"value":30}}}')
        call check_result(ut, ti, check_group, &
            'A stale dimension edit is rejected',.not.result%boolValue('ok').and.index(result%stringValue('error'),'stale')>0)
        call result%delete()
        call issue(w, result, edit//revision//'","input":{"expression":"Length"}}}')
        call check_result(ut, ti, check_group, &
            'A cycle is rejected before any feature is changed',.not.result%boolValue('ok').and.abs(solid_volume(w)-4000)<tol)
        call result%delete()
        call issue(w, result, edit//revision//'","input":{"expression":"10 deg"}}}')
        call check_result(ut, ti, check_group, 'An angle cannot replace a length',.not.result%boolValue('ok'))
        call result%delete()
        call issue(w, result, edit//revision//'","input":{"value":20,"parameter":"Length"}}}')
        call check_result(ut, ti, check_group, 'An ambiguous typed input is rejected',.not.result%boolValue('ok'))
        call result%delete()
        call issue(w, result, &
            '{"command":"design.edit","arguments":{"parameter":"Length","design_revision":"'//revision//'","input":{"value":41}}}')
        call check_result(ut, ti, check_group, &
            'Linked formulas cannot be overwritten implicitly',.not.result%boolValue('ok').and. &
            index(result%stringValue('error'),'replace_expression')>0.and.document_undo_stamp(w%document)==extruded)
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, first)) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'The approval names the dimension and holds the original model',index(review,'Width')>0.and. &
            abs(solid_volume(w)-4000)<tol)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        updated=document_undo_stamp(w%document)
        call check_result(ut, ti, check_group, &
            'Approved driver edit reports both changed features',result%boolValue('ok').and.result%boolValue('changed').and. &
            result%intValue('updated_count')==2.and.updated/=extruded.and.abs(solid_volume(w)-9000)<tol)
        call check_result(ut, ti, check_group, &
            'The change summary identifies the driver and units',index(result%stringValue('summary'),'Width = 30 mm')>0)
        call frame%define([10,20,30]*1.0_rk,[1,0,0]*1.0_rk,[0,-1,1]*1.0_rk,valid)
        call design%set_length_unit('mm')
        call design%set_parameter('Width','20 mm')
        call design%set_parameter('Length','2*Width')
        call design%rectangle('Face','Width','Length',frame)
        call design%extrude('Solid','Face',5)
        call design%set_parameter('Width','30 mm')
        call design%volume('Solid',reference)
        volume=solid_volume(w, corner)
        call check_result(ut, ti, check_group, &
            'Fortran and Assistant agree on the tilted corner',valid.and.design%err%ok.and. &
            norm2(corner-reference%evaluate([1,1,1]*1.0_rk))<tol.and.norm2(frame%point_to_local(corner)-[30,60,5])<tol)
        revision=result%stringValue('design_revision')
        call result%delete()
        call issue(w, result, edit//revision//'","input":{"value":30}}}')
        call check_result(ut, ti, check_group, &
            'An identical dimension edit leaves history alone',result%boolValue('ok').and..not.result%boolValue('changed', &
            .true.).and. &
            document_undo_stamp(w%document)==updated)
        call result%delete()
        call issue(w, result, '{"command":"model.undo"}')
        call check_result(ut, ti, check_group, &
            'One Undo restores the profile and extrusion',document_undo_stamp(w%document)==extruded.and. &
            abs(solid_volume(w)-4000)<tol)
        call result%delete()
        call issue(w, result, '{"command":"model.redo"}')
        call check_result(ut, ti, check_group, 'Redo replays the driver change',abs(solid_volume(w)-9000)<tol)
        call result%delete()
        call issue(w, result, '{"command":"design.inspect","arguments":{"node":"Length"}}')
        revision=result%stringValue('design_revision')
        nodes=result%arrayValue('definitions')
        item=nodes%objectAt(0)
        call check_result(ut, ti, check_group, &
            'A dependent formula survives the edit and Redo',item%stringValue('expression')=='2*Width'.and. &
            item%intValue('value')==60)
        call item%delete()
        call nodes%delete()
        call result%delete()
        call issue(w, result, '{"command":"design.edit","arguments":{"parameter":"Length","design_revision":"'//revision// &
            '","replace_expression":true,"input":{"parameter":'//driver//'}}}')
        call check_result(ut, ti, check_group, &
            'Explicit replacement can link to another parameter by id',result%boolValue('ok').and.abs(solid_volume(w)-4500)<tol)
        revision=result%stringValue('design_revision')
        call result%delete()
        call issue(w, result, &
            '{"command":"model.circle","arguments":{"name":"Disk","origin":[0,0,0],"design_revision":"'//revision// &
            '","dimensions":[{"parameter":"Width"}]}}')
        call check_result(ut, ti, check_group, &
            'A new linked primitive can reference an existing driver',result%boolValue('ok').and.w%document%patches%active_id(1)>0)
        revision=result%stringValue('design_revision')
        call result%delete()
        call issue(w, result, &
            '{"command":"model.line","arguments":{"name":"Axis profile","origin":[10,0,0],"design_revision":"'//revision// &
            '","dimensions":[{"value":10},{"value":0},{"parameter":"Depth"}]}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, 'Linked line: '//result%stringValue('error'))
            return
        end if
        line_id=w%document%patches%active_id(1)
        revision=result%stringValue('design_revision')
        call result%delete()
        call issue(w, result, &
            '{"command":"model.revolve","arguments":{"name":"Wall","kind":"curve","profiles":['//integer_text(line_id)// &
            '],"axis_point":[0,0,0],"vector":[0,0,1],"angle_degrees":{"name":"Turn","value":90},"design_revision":"'//revision// &
            '"}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, 'Linked revolution: '//result%stringValue('error'))
            return
        end if
        revision=result%stringValue('design_revision')
        call result%delete()
        call issue(w, result, '{"command":"design.inspect","arguments":{"node":"Turn"}}')
        nodes=result%arrayValue('definitions')
        item=nodes%objectAt(0)
        call check_result(ut, ti, check_group, &
            'Revolution reports its driving angle in degrees',item%stringValue('unit')=='deg'.and. &
            abs(item%doubleValue('value')-90)<tol)
        call item%delete()
        call nodes%delete()
        call result%delete()
        call issue(w, result, '{"command":"design.edit","arguments":{"parameter":"Turn","target":{"kind":"volume","id":'//solid// &
            '},"input":{"value":180},"design_revision":"'//revision//'"}}')
        call check_result(ut, ti, check_group, &
            'Dimension edit rejects a target on another branch',.not.result%boolValue('ok'))
        call result%delete()
        session=bridge%start(for_assistant=.true.,require_approval=.false.)
        if (.not. submit(ut, ti, mailbox, session, &
            '{"command":"design.edit","arguments":{"parameter":"Turn","input":{"value":180},"design_revision":"'//revision// &
            '"}}')) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, &
            'Automatic approval updates only the driven revolution',result%boolValue('ok').and. &
            result%intValue('updated_count')==1.and. &
            abs(solid_volume(w)-4500)<tol)
        call result%delete()
        call issue(w, result, '{"command":"design.inspect","arguments":{"scope":"features","offset":2147483647}}')
        nodes=result%arrayValue('definitions')
        call check_result(ut, ti, check_group, &
            'Paging past the last linked feature returns an empty page',result%intValue('total')==5.and.nodes%size()==0)
        call nodes%delete()
        call result%delete()

        call issue(w, result, '{"command":"design.inspect","arguments":{"node":"Width"}}')
        revision=result%stringValue('design_revision')
        call result%delete()
        do i=1,9
            args=object('{"steps":[{"op":"circle","name":"Rim '//integer_text(i)//'","origin":[0,0,'//integer_text(i)// &
                '],"dimensions":[{"parameter":"Width"}],"design_revision":"'//revision//'"}]}')
            call execute_operation(w,'build_model',args,result)
            call args%delete()
            if (.not.result%boolValue('ok')) then
                call fail_case(ut, ti, check_group, result%stringValue('error'))
                return
            end if
            revision=result%stringValue('design_revision')
            call result%delete()
        end do
        call issue(w, result, '{"command":"design.inspect","arguments":{"node":"Width"}}')
        nodes=result%arrayValue('definitions')
        item=nodes%objectAt(0)
        call nodes%delete()
        nodes=item%arrayValue('users')
        call check_result(ut, ti, check_group, &
            'A widely shared dimension returns a bounded dependency summary',nodes%size()==8.and.item%intValue('users_count')==12)
        call nodes%delete()
        call item%delete()
        call result%delete()
        call issue(w, result, '{"command":"design.inspect","arguments":{"node":"Width","scope":"users","offset":8}}')
        nodes=result%arrayValue('definitions')
        call check_result(ut, ti, check_group, &
            'The remaining dependencies are available without geometry',nodes%size()==4.and..not.result%boolValue('has_more'))
        call nodes%delete()
        call result%delete()
        call issue(w, result, edit//revision//'","input":{"value":25}}}')
        nodes=result%arrayValue('updated')
        call check_result(ut, ti, check_group, &
            'Shared edits count every changed feature and bound the list',result%intValue('updated_count')==12.and. &
            result%boolValue('updated_truncated').and.nodes%size()==8.and.abs(solid_volume(w)-3125)<tol)
        call nodes%delete()
        call result%delete()
        call issue(w, result, '{"command":"model.undo"}')
        call check_result(ut, ti, check_group, &
            'One Undo restores all branches of a widely shared dimension',result%boolValue('ok').and.abs(solid_volume(w)-4500)<tol)
        call result%delete()
        call invoke_command(w,inspect_design_command)
        associate(tree=>w%widgets%project_browser)
            valid=.false.
            do i=1,tree%row_count
                if(tree%rows(i)%key/='features')cycle
                valid=tree%rows(i)%item%childCount()==14
            end do
            call check_result(ut, ti, check_group, 'Scene lists all linked features in the design',valid)
        end associate
        cell=w%parameters%table%item(0,1)
        call cell%setText('25')
        call check_result(ut, ti, check_group, &
            'Table edit rebuilds dependent volume from the same driver',abs(solid_volume(w)-3125)<tol)
        call issue(w, result, '{"command":"model.undo"}')
        call check_result(ut, ti, check_group, &
            'One Undo restores geometry changed in the parameter table',abs(solid_volume(w)-4500)<tol)
        call result%delete()
        call w%parameters%table%setCurrentCell(0,0)
        call w%parameters%highlight%click()
        call check_result(ut, ti, check_group, 'Select dependents follows all branches once',w%selection%count()==12)
        call w%parameters%inspect%click()
        call check_shared_materials(ut, ti, w, bridge, session, solid)
    end subroutine check_links

    real(rk) function solid_volume(w, corner) result(value)
        use forcad_core, only: volume_t => volume
        type(studio_t), target, intent(inout) :: w
        real(rk),optional,intent(out) :: corner(3)
        class(*),allocatable :: geometry
        call w%document%patches%copy_geometry(3,w%document%patches%active_id(3),geometry)
        value=-1
        select type(geometry)
        type is(volume_t)
            call geometry%volume(value)
            if(present(corner))corner=geometry%evaluate([1,1,1]*1.0_rk)
        end select
    end function solid_volume

end module test_studio_assistant_parameters
