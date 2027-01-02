module test_studio_assistant_materials
    use test_studio_checks, only: check_result, require_result, setup_failed, fail_case
    use forunittest, only: unit_tests
    use qt, only: QJsonObject
    use forcad_studio_mcp_mailbox, only: mcp_mailbox
    use forcad_studio_commands, only: undo_patch_command
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk
    use forcad_studio_mcp_bridge, only: studio_bridge
    use forcad_studio_state, only: studio_t
    use forcad_studio_operations, only: activate_command, execute_operation
    use forcad_studio_edit_history, only: document_undo_stamp
    use test_studio_assistant_requests, only: object, submit, wait_for_review, receive_response, issue
    implicit none(type, external)
    private

    public :: check_shared_materials

    character(*), parameter :: check_group = 'studio_assistant_materials'

contains

    subroutine check_shared_materials(ut, ti, w, bridge, session, solid)
        use forcad_render, only: texture_t => texture
        use forcad_studio_ui, only: set_workspace_texture
        use qt, only: QJsonArray
        use forcad_studio_labels, only: integer_text
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(:), allocatable, intent(inout) :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        type(QJsonObject) :: args, result
        type(texture_t) :: image
        character(:),allocatable :: problem
        logical :: updated
        character(*),intent(in) :: solid
        character(*),parameter :: start='{"command":"display.color","arguments":{'
        character(:),allocatable :: revision
        type(QJsonObject) :: item,links,inputs
        type(QJsonArray) :: entries
        integer,allocatable :: faces(:)
        integer :: id,driver,cap,volume_id,path_length
        integer(int64) :: stamp,volume_stamp

        call issue(w, result, '{"command":"design.inspect"}')
        revision=result%stringValue('design_revision')
        call result%delete()
        call issue(w, result, '{"command":"design.edit","arguments":{"design_revision":"'//revision// &
            '","action":"create","name":"Finish","quantity":"number","input":{"value":75}}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, result%stringValue('error'))
            return
        end if
        item=result%objectValue('parameter')
        driver=item%intValue('id')
        call item%delete()
        revision=result%stringValue('design_revision')
        call result%delete()
        call issue(w, result, '{"command":"design.edit","arguments":{"design_revision":"'//revision// &
            '","action":"create","name":"GlassPath","quantity":"length","input":{"value":30}}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, result%stringValue('error'))
            return
        end if
        item=result%objectValue('parameter')
        path_length=item%intValue('id')
        call item%delete()
        call result%delete()
        args=object('{"kind":"volume","id":'//solid//'}')
        call execute_operation(w,'select',args,result)
        call args%delete()
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, result%stringValue('error'))
            return
        end if
        call result%delete()
        call issue(w, result, start//'"action":"create","name":"Base","metallic":35}}')
        item=result%objectValue('selection')
        id=item%intValue('material_id')
        call check_result(ut, ti, check_group, &
            'A new named material is assigned to the selected volume',result%boolValue('ok').and.id>0.and. &
            item%intValue('metallic')==35)
        call item%delete()
        call result%delete()
        stamp=document_undo_stamp(w%document)
        call issue(w, result, start//'"metallic":15}}')
        call check_result(ut, ti, check_group, &
            'A local edit cannot silently change a shared material',.not.result%boolValue('ok').and. &
            document_undo_stamp(w%document)==stamp)
        call result%delete()
        session=bridge%start(for_assistant=.true.,require_approval=.true.)
        if (.not. submit(ut, ti, mailbox, session, start//'"action":"edit","name":"Base","metallic":50}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Shared material approval describes all affected patches',index(review,'Base')>0.and. &
            index(review,'1 patch')>0.and.index(review,'50%')>0.and.document_undo_stamp(w%document)==stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        item=result%objectValue('material')
        call check_result(ut, ti, check_group, &
            'Approval updates the named definition',result%boolValue('ok').and.item%intValue('metallic')==50)
        call item%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'One Undo reverts a shared material edit',document_undo_stamp(w%document)==stamp)
        call check_optical_inputs(ut, ti, w, bridge, session, start,id,path_length)
        call issue(w, result, start//'"action":"create","name":"Cap","face":6,"roughness":10}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, result%stringValue('error'))
            return
        end if
        call result%delete()
        call issue(w, result, start//'"action":"bind","name":"Cap","channel":"roughness","parameter":'//integer_text(driver)//'}}')
        item=result%objectValue('material')
        call check_result(ut, ti, check_group, &
            'Binding uses a persistent Number ID to resolve the finish',result%boolValue('ok').and. &
            driver>0.and.item%intValue('roughness')==75)
        call item%delete()
        call result%delete()
        args=object('{"scope":"materials","offset":1,"limit":1}')
        call execute_operation(w,'inspect',args,result)
        call args%delete()
        entries=result%arrayValue('materials')
        item=entries%objectAt(0)
        links=item%objectValue('bindings')
        cap=item%intValue('id')
        call check_result(ut, ti, check_group, &
            'Material inspection pages definitions with their bindings',result%intValue('material_count')==2.and. &
            entries%size()==1.and.item%stringValue('name')=='Cap'.and.links%intValue('roughness')==driver)
        call links%delete()
        call item%delete()
        call entries%delete()
        call result%delete()
        allocate(image%pixels(2,3),source=127)
        call set_workspace_texture(w,updated,problem,'Base',image=image)
        if (setup_failed(ut, ti, check_group, problem, updated)) return
        stamp=document_undo_stamp(w%document)
        call issue(w, result, start//'"action":"edit","name":"Cap","boundary":"closed","transmission":80}}')
        call check_result(ut, ti, check_group, &
            'Closed transmission on one face rejects both inputs with no Undo',.not.result%boolValue('ok').and. &
            w%document%scene%library%items(cap)%detail%boundary==0.and.document_undo_stamp(w%document)==stamp)
        call result%delete()
        call issue(w, result, start//'"action":"edit","name":"Cap","height_channel":"red","specular":40}}')
        call check_result(ut, ti, check_group, &
            'A missing texture rejects the entire detail edit',.not.result%boolValue('ok').and. &
            w%document%scene%library%items(cap)%detail%specular==1.and.document_undo_stamp(w%document)==stamp)
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Cap","path":"arbitrary.png"}}')
        call check_result(ut, ti, check_group, &
            'Texture edits cannot open paths',.not.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Cap","projection":"uv","frame":"World"}}')
        call check_result(ut, ti, check_group, &
            'UV projection rejects conflicting frame arguments',.not.result%boolValue('ok'))
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, &
            start//'"action":"texture","name":"Cap","texture_id":1,"scale":[2,4],"projection":"planar",'// &
            '"frame":"World","rotation":25,"offset":[0.5,0],"repeat":false}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Texture review names the shared definition and projection', &
            index(review,'Cap')>0.and.index(review,'planar')>0.and.document_undo_stamp(w%document)==stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        item=result%objectValue('material')
        links=item%objectValue('texture')
        call check_result(ut, ti, check_group, &
            'Texture metadata reports image dimensions and mapped values only',result%boolValue('ok').and. &
            links%intValue('width')==2.and.links%intValue('height')==3.and.links%intValue('id')==1.and. &
            links%intValue('rotation')==25.and..not.links%boolValue('repeat').and.links%stringValue('projection')=='planar'.and. &
            .not.links%contains('path').and..not.links%contains('pixels'))
        call links%delete()
        call item%delete()
        call result%delete()
        call check_texture_details(ut, ti, w, bridge, session, start,cap,driver)
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'One Undo restores the prior shared texture assignment',document_undo_stamp(w%document)==stamp.and. &
            w%document%scene%library%items(cap)%texture==0)
        call issue(w, result, start//'"action":"texture","name":"Base","projection":"cylindrical","scale":[0.5,2],'// &
            '"frame":{"origin":[10,20,30],"x_direction":[1,0,0],"z_direction":[0,-1,1]}}}')
        call check_result(ut, ti, check_group, 'Assistant accepts a tilted cylindrical mapping',result%boolValue('ok'))
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Base","projection":"spherical"}}')
        item=result%objectValue('material')
        links=item%objectValue('texture')
        call check_result(ut, ti, check_group, &
            'Switching projection keeps the original tilted frame',links%stringValue('projection')=='spherical'.and. &
            all(abs(w%document%scene%library%items(1)%mapping%origin-[10,20,30])<1.0d-10))
        call links%delete()
        call item%delete()
        call result%delete()
        stamp=document_undo_stamp(w%document)
        if (.not. submit(ut, ti, mailbox, session, start// &
            '"action":"texture","name":"Base","projection":"box","patch_local":true}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Patch attachment is visible before approval',index(review,'Patch local')>0.and. &
            document_undo_stamp(w%document)==stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        item=result%objectValue('material')
        links=item%objectValue('texture')
        call check_result(ut, ti, check_group, &
            'Per-patch projection inspection omits the former world placement',result%boolValue('ok').and. &
            links%boolValue('patch_local').and..not.links%contains('origin').and..not.links%contains('x_direction'))
        call links%delete()
        call item%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Undo recovers the captured frame before per-patch mapping',document_undo_stamp(w%document)==stamp.and. &
            .not.w%document%scene%library%items(1)%mapping%patch_local.and. &
            all(abs(w%document%scene%library%items(1)%mapping%origin-[10,20,30])<1.0d-10))
        call issue(w, result, start//'"action":"texture","name":"Base","projection":"box","frame":"World"}}')
        call check_result(ut, ti, check_group, &
            'The Assistant can replace a captured frame on a box map',result%boolValue('ok').and. &
            all(abs(w%document%scene%library%items(1)%mapping%origin)<=0))
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Base","projection":"triplanar","working_frame":true}}')
        call check_result(ut, ti, check_group, 'Triplanar accepts the Studio working frame',result%boolValue('ok'))
        call result%delete()
        stamp=document_undo_stamp(w%document)
        call issue(w, result, start//'"action":"texture","name":"Base","projection":"unknown"}}')
        call check_result(ut, ti, check_group, &
            'Unknown projections do not write history',.not.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, start// &
            '"action":"texture","name":"Base","field":"mix(u,v,0.5)","projection":"box"}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'A generated texture shows its expression before approval',index(review,'mix(u,v,0.5)')>0.and. &
            document_undo_stamp(w%document)==stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        item=result%objectValue('material')
        links=item%objectValue('texture')
        call check_result(ut, ti, check_group, &
            'A field and projection update together',result%boolValue('ok').and.links%intValue('width')==256.and. &
            links%stringValue('field')=='mix(u,v,0.5)'.and.links%stringValue('projection')=='box')
        call links%delete()
        call item%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Undo restores both the imported image and projection',document_undo_stamp(w%document)==stamp.and. &
            w%document%scene%library%items(1)%texture==1.and.len_trim(w%document%scene%library%items(1)%field)==0)
        call issue(w, result, start//'"action":"texture","name":"Base","projection":"uvw"}}')
        call check_result(ut, ti, check_group, &
            'UVW needs a field instead of an imported image',.not.result%boolValue('ok').and. &
            document_undo_stamp(w%document)==stamp)
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, &
            start//'"action":"texture","name":"Base","field":"w*Finish/100","field_resolution":64,"projection":"uvw"}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Volume field approval shows its expression and projection',index(review,'w*Finish/100')>0.and. &
            index(review,'uvw')>0.and.index(review,'64')>0.and.document_undo_stamp(w%document)==stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        item=result%objectValue('material')
        links=item%objectValue('texture')
        inputs=links%objectValue('parameters')
        volume_id=links%intValue('id')
        volume_stamp=document_undo_stamp(w%document)
        call check_result(ut, ti, check_group, &
            'UVW reports its Number driver and omits tile and frame settings', &
            result%boolValue('ok').and.links%stringValue('projection')=='uvw'.and.inputs%intValue('Finish')==driver.and. &
            links%intValue('field_resolution')==64.and.links%intValue('width')==384.and. &
            .not.links%contains('scale').and..not.links%contains('repeat').and..not.links%contains('origin'))
        call inputs%delete()
        call links%delete()
        call item%delete()
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Base","texture_id":'//integer_text(volume_id)//'}}')
        call check_result(ut, ti, check_group, &
            'Reapplying a volume texture ID preserves W and creates no Undo',result%boolValue('ok').and. &
            .not.result%boolValue('changed').and.document_undo_stamp(w%document)==volume_stamp.and. &
            w%document%scene%library%items(1)%texture==volume_id)
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Base","offset":[1,0]}}')
        call check_result(ut, ti, check_group, &
            'No projection means no tile transform on a volume field',.not.result%boolValue('ok'))
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'One Undo restores the image and frame after a volume field',document_undo_stamp(w%document)==stamp.and. &
            w%document%scene%library%items(1)%texture==1.and.w%document%scene%library%items(1)%field=='')
        call issue(w, result, start//'"action":"texture","name":"Base","field":"u+2"}}')
        call check_result(ut, ti, check_group, &
            'Invalid fields do not write history',.not.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Base","field":"mix(u,v,Finish/100)"}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, result%stringValue('error'))
            return
        end if
        call result%delete()
        args=object('{"scope":"materials","limit":1}')
        call execute_operation(w,'inspect',args,result)
        call args%delete()
        entries=result%arrayValue('materials')
        item=entries%objectAt(0)
        links=item%objectValue('texture')
        inputs=links%objectValue('parameters')
        call check_result(ut, ti, check_group, &
            'Material inspection returns just field inputs by persistent ID',result%boolValue('ok').and. &
            inputs%size()==1.and.inputs%intValue('Finish')==driver.and..not.links%contains('pixels'))
        call inputs%delete()
        call links%delete()
        call item%delete()
        call entries%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call issue(w, result, start//'"action":"texture","name":"Base","field":"UnknownNumber*u"}}')
        call check_result(ut, ti, check_group, &
            'Unknown field input keeps imported image and Undo history',.not.result%boolValue('ok').and. &
            document_undo_stamp(w%document)==stamp.and.w%document%scene%library%items(1)%texture==1)
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Base","texture_id":0}}')
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, result%stringValue('error'))
            return
        end if
        call result%delete()
        call issue(w, result, start//'"action":"texture","name":"Cap","texture_id":1}}')
        call check_result(ut, ti, check_group, &
            'An Assistant cannot reattach a texture retained only for Undo',.not.result%boolValue('ok'))
        call result%delete()
        stamp=document_undo_stamp(w%document)
        call issue(w, result, start//'"action":"rename","name":"Cap","new_name":"Base"}}')
        call check_result(ut, ti, check_group, &
            'An Assistant rename cannot replace an existing material',.not.result%boolValue('ok').and. &
            document_undo_stamp(w%document)==stamp)
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, start//'"action":"rename","name":"Cap","new_name":"Rim"}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'A material rename shows both names before approval',index(review,'Cap')>0.and. &
            index(review,'Rim')>0.and.document_undo_stamp(w%document)==stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        item=result%objectValue('material')
        links=item%objectValue('bindings')
        call check_result(ut, ti, check_group, &
            'A material rename keeps its ID and driver',result%boolValue('ok').and.cap>0.and. &
            item%intValue('id')==cap.and.item%stringValue('name')=='Rim'.and.links%intValue('roughness')==driver)
        call links%delete()
        call item%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call issue(w, result, start//'"action":"edit","name":"Cap","roughness":30}}')
        item=result%objectValue('material')
        call check_result(ut, ti, check_group, 'Setting a literal removes the channel binding',result%boolValue('ok').and. &
            item%intValue('roughness')==30.and..not.item%contains('bindings'))
        call item%delete()
        call result%delete()
        call issue(w, result, start//'"action":"assign","name":"Cap","face":1}}')
        item=result%objectValue('selection')
        entries=item%arrayValue('face_material_ids')
        faces=entries%toInts()
        if (.not. require_result(ut, ti, check_group, 'Verify six volume face IDs', &
            size(faces) == 6)) return
        call check_result(ut, ti, check_group, &
            'Face assignment preserves the base material and other overrides',item%intValue('material_id')==id.and. &
            faces(1)>0.and.faces(1)==faces(6).and.all(faces(2:5)==0))
        call entries%delete()
        call item%delete()
        call result%delete()
        stamp=document_undo_stamp(w%document)
        args=object('{"kind":"volume","id":'//solid//',"name":"Panel copy"}')
        call execute_operation(w,'copy_patch',args,result)
        call args%delete()
        item=result%objectValue('created')
        entries=item%arrayValue('face_material_ids')
        call check_result(ut, ti, check_group, &
            'An Assistant copy shares the source finish and its face links',item%intValue('material_id')==id.and. &
            entries%size()==6.and.all(entries%toInts()==faces))
        call entries%delete()
        call item%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Copying an assigned patch records a single edit',document_undo_stamp(w%document)==stamp)
        args=object('{"kind":"volume","id":'//solid//'}')
        call execute_operation(w,'select',args,result)
        call args%delete()
        call result%delete()
        call issue(w, result, start//'"action":"remove","name":"Cap"}}')
        call check_result(ut, ti, check_group, 'Face references prevent deletion of a material',.not.result%boolValue('ok'))
        call result%delete()
        call issue(w, result, start//'"reset":true,"face":1}}')
        call result%delete()
        call issue(w, result, start//'"reset":true,"face":6}}')
        item=result%objectValue('selection')
        call check_result(ut, ti, check_group, &
            'Face reset restores inheritance without unlinking the volume',result%boolValue('ok').and. &
            .not.item%contains('face_material_ids').and.item%intValue('material_id')==id)
        call item%delete()
        call result%delete()
        call issue(w, result, start//'"action":"remove","name":"Cap"}}')
        call check_result(ut, ti, check_group, &
            'A released material can be removed',result%boolValue('ok').and.result%boolValue('changed'))
        call result%delete()
        call issue(w, result, start//'"action":"detach"}}')
        item=result%objectValue('selection')
        call check_result(ut, ti, check_group, &
            'Detach keeps the resolved finish as a local value',result%boolValue('ok').and. &
            .not.item%contains('material_id').and.item%intValue('metallic')==35)
        call item%delete()
        call result%delete()
    end subroutine check_shared_materials

    subroutine check_optical_inputs(ut, ti, w, bridge, session, start,id,path_length)
        use forcad_studio_labels, only: integer_text
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(*), intent(in) :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        type(QJsonObject) :: result
        character(*),intent(in) :: start
        integer,intent(in) :: id,path_length
        type(QJsonObject) :: item,links
        integer(int64) :: stamp,edited

        stamp=document_undo_stamp(w%document)
        if (.not. submit(ut, ti, mailbox, session, &
            start//'"action":"edit","name":"Base","reflection":12.5,"transmission":75,"ior":1.25,'// &
            '"absorption_distance":8,"tint_red":50,"tint_green":75,"tint_blue":25,"boundary":"closed","ray_depth":3}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Review shows mirror and glass percentages, IOR and ray options', &
            index(review,'12.5%')>0.and.index(review,'75%')>0.and.index(review,'IOR')>0.and.index(review,'1.25')>0.and. &
            index(review,'8 mm')>0.and.index(review,'closed')>0.and.index(review,'Ray depth')>0.and. &
            document_undo_stamp(w%document)==stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, result%stringValue('error'))
            return
        end if
        item=result%objectValue('material')
        call check_result(ut, ti, check_group, &
            'Optics round trip through the named material command',result%boolValue('ok').and. &
            item%doubleValue('reflection')==12.5_rk.and.item%doubleValue('transmission')==75.and. &
            item%doubleValue('ior')==1.25_rk.and.item%doubleValue('absorption_distance')==8.and. &
            item%doubleValue('tint_red')==50.and.item%doubleValue('tint_green')==75.and.item%doubleValue('tint_blue')==25.and. &
            item%stringValue('boundary')=='closed'.and.item%intValue('ray_depth')==3)
        call item%delete()
        call result%delete()
        edited=document_undo_stamp(w%document)
        if (.not. submit(ut, ti, mailbox, session, &
            start//'"action":"bind","name":"Base","channel":"absorption_distance","parameter":'// &
            integer_text(path_length)//'}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'A length binding names the driver and its model unit',index(review,'GlassPath')>0.and.index(review,'mm')>0)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        if (.not.result%boolValue('ok')) then
            call fail_case(ut, ti, check_group, result%stringValue('error'))
            return
        end if
        item=result%objectValue('material')
        links=item%objectValue('bindings')
        call check_result(ut, ti, check_group, &
            'A length binding updates the distance and keeps transmission',result%boolValue('ok').and. &
            links%intValue('absorption_distance')==path_length.and.item%doubleValue('absorption_distance')==30.and. &
            item%doubleValue('transmission')==75)
        call links%delete()
        call item%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        if (.not. require_result(ut, ti, check_group, 'Undo restores the optical edit', &
            document_undo_stamp(w%document) == edited)) return
        call activate_command(w,undo_patch_command)
        if (.not. require_result(ut, ti, check_group, 'Undo restores the base material', &
            document_undo_stamp(w%document) == stamp)) return
        call check_result(ut, ti, check_group, &
            'One Undo per optical edit restores the original material',document_undo_stamp(w%document)==stamp.and. &
            .not.w%document%scene%library%items(id)%detail%is_active())
    end subroutine check_optical_inputs

    subroutine check_texture_details(ut, ti, w, bridge, session, start,cap,driver)
        use forcad_studio_labels, only: integer_text
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(*), intent(in) :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        type(QJsonObject) :: result
        character(*),intent(in) :: start
        integer,intent(in) :: cap,driver
        type(QJsonObject) :: item,links
        integer(int64) :: stamp
        character(*),parameter :: edit='"action":"edit","name":"Cap",'

        stamp=document_undo_stamp(w%document)
        if (.not. submit(ut, ti, mailbox, session, start//edit//'"specular":62.5,"anisotropy":25,"clearcoat":50,"albedo":false,'// &
            '"roughness_channel":"green","metallic_channel":"blue","opacity_channel":"red","height_channel":"luminance",'// &
            '"normal_channel":"rgb","emission_channel":"rgb","emission_scale":1.5}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Map review shows channels, multipliers and percentages', &
            index(review,'Roughness channel')>0.and.index(review,'green')>0.and.index(review,'62.5%')>0.and. &
            index(review,'Emission scale')>0.and.index(review,'1.5')>0.and.document_undo_stamp(w%document)==stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        item=result%objectValue('material')
        links=item%objectValue('bindings')
        call check_result(ut, ti, check_group, &
            'Inspection returns packed channels and keeps the base driver',result%boolValue('ok').and. &
            all(w%document%scene%library%items(cap)%detail%channel==[2,3,1,5,4,5]).and.links%intValue('roughness')==driver.and. &
            item%stringValue('normal_channel')=='rgb'.and.item%stringValue('height_channel')=='luminance'.and. &
            item%doubleValue('specular')==62.5_rk.and.item%doubleValue('anisotropy')==25.and. &
            item%doubleValue('clearcoat')==50.and. &
            item%doubleValue('emission_scale')==1.5_rk.and..not.item%boolValue('albedo',.true.))
        call links%delete()
        call item%delete()
        call result%delete()
        call issue(w, result, &
            start//'"action":"bind","name":"Cap","channel":"emission_scale","parameter":'//integer_text(driver)//'}}')
        item=result%objectValue('material')
        links=item%objectValue('bindings')
        call check_result(ut, ti, check_group, &
            'Scale links use a Number directly as a multiplier',result%boolValue('ok').and. &
            links%intValue('emission_scale')==driver.and.item%doubleValue('emission_scale')==75)
        call links%delete()
        call item%delete()
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, start//edit//'"emission_scale":0.5}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Review warns when a map literal will remove its link',index(review,'Unbind emission_scale')>0)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        item=result%objectValue('material')
        links=item%objectValue('bindings')
        call check_result(ut, ti, check_group, &
            'A literal removes only the requested scale link',result%boolValue('ok').and. &
            .not.links%contains('emission_scale').and.links%intValue('roughness')==driver.and. &
            item%doubleValue('emission_scale')==0.5_rk.and.item%stringValue('emission_channel')=='rgb')
        call links%delete()
        call item%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call activate_command(w,undo_patch_command)
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Each material edit keeps the shared image and adds one Undo', &
            document_undo_stamp(w%document)==stamp.and..not.w%document%scene%library%items(cap)%detail%is_active().and. &
            w%document%scene%library%items(cap)%texture==1)
    end subroutine check_texture_details

end module test_studio_assistant_materials
