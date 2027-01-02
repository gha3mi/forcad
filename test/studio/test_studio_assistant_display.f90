module test_studio_assistant_display
    use test_studio_checks, only: check_result
    use forunittest, only: unit_tests
    use qt, only: QJsonObject
    use forcad_studio_mcp_mailbox, only: mcp_mailbox
    use forcad_studio_commands, only: undo_patch_command
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk
    use forcad_studio_mcp_bridge, only: studio_bridge
    use forcad_studio_state, only: studio_t
    use forcad_studio_operations, only: activate_command, execute_operation, prepare_operation
    use forcad_studio_edit_history, only: document_undo_stamp
    use test_studio_assistant_requests, only: object, submit, wait_for_review, receive_response, issue
    implicit none(type, external)
    private

    public :: check_light_sources, check_lens_controls, check_light_requests, check_material_edits

    character(*), parameter :: check_group = 'studio_assistant_display'

contains

    subroutine check_light_sources(ut, ti, w, bridge, session, before)
        use qt,only: QJsonArray
        use forcad_studio_lights,only: light_count
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(*), intent(in) :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        integer(int64), intent(in) :: before
        type(QJsonObject) :: args, result
        character(*),parameter :: prefix='{"command":"display.lighting","arguments":'
        type(QJsonArray) :: page
        type(QJsonObject) :: report,source,expressions
        integer(int64) :: stamp
        logical :: valid

        if (.not. submit(ut, ti, mailbox, session, prefix// &
            '{"action":"create","name":"Panel","kind":"spot","inner":40,"outer":10}}')) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, &
            'An invalid spot cone is rejected before approval',.not.result%boolValue('ok').and. &
            len(result%stringValue('error'))>0.and.document_undo_stamp(w%document)==before)
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, &
            prefix//'{"action":"create","name":"Panel","kind":"rectangle","camera_relative":true,'// &
            '"shadows":true,"samples":9,"casters":"surfaces+meshes","receivers":"volumes","tolerance":"1 / 100",'// &
            '"intensity":"2 * 5","temperature":3200,"width":20,"height":40,"z":5}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, 'Review names the emitter and expression before the edit', &
            index(review,'Panel')>0.and.index(review,'2 * 5')>0.and.light_count(w%document%scene%lights)==0)
        call check_result(ut, ti, check_group, &
            'Review shows shadow controls before applying them',index(review,'Samples 9')>0.and. &
            index(review,'surfaces+meshes')>0.and.index(review,'Tolerance')>0)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        stamp=document_undo_stamp(w%document)
        source=result%objectValue('source')
        expressions=source%objectValue('expressions')
        call check_result(ut, ti, check_group, &
            'Assistant reports shadow budget, masks and tolerance formula',source%boolValue('shadows').and. &
            source%intValue('samples')==9.and.source%stringValue('casters')=='surfaces+meshes'.and. &
            source%stringValue('receivers')=='volumes'.and.expressions%stringValue('tolerance')=='1 / 100'.and. &
            abs(source%doubleValue('tolerance')-0.01_rk)<1e-10_rk)
        call check_result(ut, ti, check_group, &
            'Source edits return expression and evaluated intensity',result%boolValue('ok').and. &
            result%boolValue('changed').and.result%intValue('id')==1.and.stamp/=before.and.source%boolValue('camera_relative') &
            .and.expressions%stringValue('intensity')=='2 * 5'.and.abs(source%doubleValue('intensity')-10)<1e-10_rk)
        call expressions%delete()
        call source%delete()
        call result%delete()
        call issue(w, result, prefix//'{"action":"edit","id":1,"temperature":400}}')
        call check_result(ut, ti, check_group, 'Invalid Kelvin leaves the previous lighting and history intact', &
            .not.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, prefix//'{"action":"edit","id":1,"samples":257}}')) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, &
            'A shadow budget beyond 256 is rejected before approval',.not.result%boolValue('ok').and. &
            len(result%stringValue('error'))>0.and.document_undo_stamp(w%document)==stamp)
        call result%delete()
        call issue(w, result, prefix//'{"action":"edit","id":1,"r":0.2,"intensity":6,"visible":false,"tolerance":0}}')
        source=result%objectValue('source')
        call check_result(ut, ti, check_group, &
            'Literal inputs replace linked sources and RGB clears temperature', &
            result%boolValue('ok').and..not.source%boolValue('visible').and..not.source%contains('expressions') &
            .and.source%doubleValue('temperature')==0.and.source%doubleValue('intensity')==6)
        call source%delete()
        call result%delete()
        call issue(w, result, prefix//'{"action":"create","name":"Beam","kind":"spot","outer":55}}')
        valid=result%boolValue('ok')
        call result%delete()
        args=object('{"light_offset":1,"light_limit":1}')
        call execute_operation(w,'inspect_view',args,result)
        report=result%objectValue('lighting')
        page=report%arrayValue('sources')
        source=page%objectAt(0)
        call check_result(ut, ti, check_group, &
            'Inspect view pages through the project light sources',valid.and.result%boolValue('ok').and. &
            page%size()==1.and.source%stringValue('name')=='Beam'.and.report%intValue('source_count')==2)
        call source%delete()
        call page%delete()
        call report%delete()
        call result%delete()
        call args%delete()
        call issue(w, result, prefix//'{"action":"remove","id":1}}')
        call check_result(ut, ti, check_group, &
            'Removing an emitter preserves other project lights',result%boolValue('ok').and. &
            light_count(w%document%scene%lights)==1)
        call result%delete()
        call activate_command(w,undo_patch_command)
        valid=light_count(w%document%scene%lights)==2
        call activate_command(w,undo_patch_command)
        call activate_command(w,undo_patch_command)
        valid=valid.and.document_undo_stamp(w%document)==stamp
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, 'One Undo per source edit restores the exact starting state',valid.and. &
            document_undo_stamp(w%document)==before.and.light_count(w%document%scene%lights)==0)
        if (.not. submit(ut, ti, mailbox, session, prefix//'{"action":"environment","image":42}}')) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, &
            'An unavailable panorama is rejected before approval',.not.result%boolValue('ok').and. &
            document_undo_stamp(w%document)==before)
        call result%delete()
        if (.not. submit(ut, ti, mailbox, session, &
            prefix//'{"action":"environment","enabled":true,"background":true,"specular":true,"image":0,'// &
            '"sun":true,"external_sun":true,"diameter":0.5,"sun_intensity":100,"zenith_b":"1/2","rotation":25}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Review shows sky parameters before approval',index(review,'environment')>0.and. &
            index(review,'1/2')>0.and.document_undo_stamp(w%document)==before)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        source=result%objectValue('environment')
        expressions=source%objectValue('expressions')
        call check_result(ut, ti, check_group, &
            'Assistant returns evaluated sky settings and links',result%boolValue('ok').and. &
            result%boolValue('changed').and.expressions%stringValue('zenith_b')=='1/2'.and. &
            abs(source%doubleValue('zenith_b')-0.5_rk)<1e-10_rk.and.source%boolValue('external_sun'))
        call expressions%delete()
        call source%delete()
        call result%delete()
        args=object('{}')
        call execute_operation(w,'inspect_view',args,result)
        report=result%objectValue('lighting')
        source=report%objectValue('environment')
        call check_result(ut, ti, check_group, &
            'Environment separates background and lighting without file data', &
            source%boolValue('background').and.source%boolValue('specular').and..not.source%boolValue('diffuse').and. &
            source%contains('available_image').and..not.source%contains('path').and..not.source%contains('pixels'))
        call source%delete()
        call report%delete()
        call result%delete()
        call args%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'One Undo restores all environment controls',document_undo_stamp(w%document)==before.and. &
            .not.w%document%scene%lights%environment%value%enabled)
    end subroutine check_light_sources

    subroutine check_lens_controls(ut, ti, w)
        use forcad_studio_progressive, only: output_active
        use forcad_studio_mcp_arguments, only: vector_arg
        use forcad_studio_state, only: dp
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(QJsonObject) :: args, result
        character(76),parameter :: invalid(*)=[character(76)::'{"focal_length_mm":24,"fov_degrees":60}', &
            '{"eye":[1,2,3]}','{"sensor_width_mm":0}','{"fov_degrees":180}', &
            '{"samples":9,"projection":"perspective"}','{"bounces":1,"occlusion_radius":1}', &
            '{"trace":"start","samples":0}','{"trace":"start","bounces":1,"occlusion_radius":1}', &
            '{"trace":"start","projection":"orthographic"}','{"trace":"stop","seed":1}', &
            '{"pilot":4,"samples":8,"tolerance":0}','{"area_budget":257}','{"stratified":1}', &
            '{"eye":[0,0,3],"target":[0,0,1],"up":[0,0,2]}']
        type(QJsonObject) :: camera
        real(dp) :: eye(3),target(3),up(3)
        integer(int64) :: stamp
        integer :: i
        logical :: valid,render

        stamp=document_undo_stamp(w%document)
        call issue(w, result, '{"command":"camera.lens","arguments":{"projection":"perspective","sensor_width_mm":36,'// &
            '"fov_degrees":90,"eye":[10,20,60],"target":[10,20,0],"up":[0,1,0]}}')
        camera=result%objectValue('camera')
        call check_result(ut, ti, check_group, &
            'Camera sets projection and derives lens from horizontal angle', &
            result%boolValue('ok').and.camera%stringValue('projection')=='perspective'.and. &
            abs(camera%doubleValue('focal_length_mm')-18)<1e-10_dp)
        call camera%delete()
        call result%delete()
        args=QJsonObject()
        call execute_operation(w,'inspect_view',args,result)
        call args%delete()
        camera=result%objectValue('camera')
        valid=vector_arg(camera,'eye',eye)
        valid=vector_arg(camera,'target',target).and.valid
        valid=vector_arg(camera,'up',up).and.valid
        call check_result(ut, ti, check_group, &
            'Inspect view returns world eye, target and normalized up',valid.and. &
            norm2(eye-[10,20,60])<1e-10_dp.and.norm2(target-[10,20,0])<1e-10_dp.and.norm2(up-[0,1,0])<1e-10_dp)
        call camera%delete()
        call result%delete()
        valid=.true.
        do i=1,size(invalid)
            call issue(w, result, '{"command":"camera.lens","arguments":'//trim(invalid(i))//'}')
            valid=valid.and..not.result%boolValue('ok')
            call result%delete()
        end do
        call check_result(ut, ti, check_group, &
            'Invalid poses and lens conflicts leave the viewport intact', &
            valid.and.w%lens%perspective.and.abs(w%lens%focal-18)<1e-10_dp.and.norm2(w%lens%target-[10,20,0])<1e-10_dp)
        call issue(w, result, '{"command":"camera.lens","arguments":{"focal_length_mm":36}}')
        camera=result%objectValue('camera')
        call check_result(ut, ti, check_group, &
            'New focal length preserves sensor width and updates view angle', &
            result%boolValue('ok').and.abs(camera%doubleValue('sensor_width_mm')-36)<1e-10_dp.and. &
            abs(camera%doubleValue('fov_degrees')-53.130102354156_dp)<1e-10_dp)
        call camera%delete()
        call result%delete()
        render=w%display%render
        w%display%render=.false.
        call issue(w, result, '{"command":"camera.lens","arguments":{"trace":"start"}}')
        call check_result(ut, ti, check_group, &
            'Assistant tracing respects the Render toggle',.not.result%boolValue('ok').and..not.output_active(w))
        call result%delete()
        w%display%render=.true.
        call issue(w, result, '{"command":"camera.lens","arguments":{"samples":3,"seed":51}}')
        camera=result%objectValue('camera')
        call check_result(ut, ti, check_group, &
            'Still image settings can change without starting a render',result%boolValue('ok').and. &
            .not.output_active(w).and.camera%intValue('samples')==3.and.camera%intValue('seed')==51)
        call camera%delete()
        call result%delete()
        call issue(w, result, '{"command":"camera.lens","arguments":{"trace":"start","bounces":2,'// &
            '"samples":8,"tolerance":0.1,"area_budget":3,"pilot":4,"stratified":true}}')
        camera=result%objectValue('camera')
        call check_result(ut, ti, check_group, &
            'Assistant schedules the same still image as Camera lens',result%boolValue('ok').and. &
            camera%stringValue('trace_state')=='preparing'.and.camera%intValue('seed')==51.and. &
            w%output_settings%bounces==2.and.camera%intValue('area_budget')==3.and. &
            camera%intValue('pilot')==4.and.camera%boolValue('stratified'))
        call camera%delete()
        call result%delete()
        call issue(w, result, '{"command":"camera.lens","arguments":{"trace":"stop"}}')
        camera=result%objectValue('camera')
        call check_result(ut, ti, check_group, &
            'Assistant stop cancels pending output',result%boolValue('ok').and.camera%stringValue('trace_state')=='idle')
        call camera%delete()
        call result%delete()
        w%display%render=render
        call issue(w, result, '{"command":"camera.lens","arguments":{"projection":"orthographic"}}')
        call check_result(ut, ti, check_group, 'Camera edits and projection changes stay out of Undo', &
            result%boolValue('ok').and..not.w%lens%perspective.and.document_undo_stamp(w%document)==stamp)
        call result%delete()
    end subroutine check_lens_controls

    subroutine check_light_requests(ut, ti, w, bridge, session, before)
        use forcad_studio_mcp_arguments, only: vector_arg
        use forcad_studio_state, only: dp
        use forcad_studio_display_cache, only: viewport_light_cache
        use forcad_render, only: render_settings
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(*), intent(in) :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        integer(int64), intent(in) :: before
        character(:), allocatable :: name
        character(:), allocatable :: error
        type(QJsonObject) :: args, result
        character(*),parameter :: update='{"command":"display.color","arguments":'// &
            '{"action":"lighting","direction":[0,3,4],"intensity":0.5,"exposure":-1.25,'// &
            '"hdr":true,"transfer":"linear","white_balance":[1.25,1,0.5],"compression":0.4}}'
        character(96),parameter :: invalid(*)=[character(96)::'{"action":"lighting"}','{"direction":[0,1,0]}', &
            '{"action":"lighting","light_type":"camera","range":1}','{"action":"lighting","unit":"mm","exposure":1}', &
            '{"action":"lighting","light_type":"point","direction":[1,0,0]}','{"action":"lighting","range":0}', &
            '{"action":"lighting","direction":[1,0,0],"range":1}','{"action":"lighting","position":[1,2]}', &
            '{"action":"lighting","direction":[0,1]}','{"action":"lighting","exposure":9}', &
            '{"action":"lighting","compression":1.1}','{"action":"lighting","hdr":false,"transfer":"linear"}', &
            '{"action":"lighting","transfer":"off"}','{"action":"lighting","white_balance":[1,-1,1]}', &
            '{"action":"lighting","hdr":true,"reset":true}','{"action":"lighting","white_balance":[1,1]}', &
            '{"action":"lighting","intensity":-0.1}','{"action":"lighting","reset":true,"intensity":1}', &
            '{"action":"lighting","exposure":1,"name":"Body"}','{"action":"lighting","face":2,"reset":true}', &
            '{"action":"lighting","intensity":1,"opacity":0}','{"action":"assign","name":"Panel","reset":true}']
        type(QJsonObject) :: lighting,warnings
        type(viewport_light_cache),allocatable :: previous
        type(render_settings) :: defaults
        integer(int64) :: stamp
        real(dp) :: direction(3)
        integer :: i
        logical :: refused,valid

        refused=.true.
        do i=1,size(invalid)
            name='set_material'
            args=object(trim(invalid(i)))
            call prepare_operation(w,name,args,error)
            refused=refused.and.len(error)>0
            call args%delete()
        end do
        call check_result(ut, ti, check_group, 'Mixed or out-of-range lighting inputs fail before approval',refused)
        if (.not. submit(ut, ti, mailbox, session, update)) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Lighting needs approval even without selected geometry',index(review,'Project lighting')>0.and. &
            index(review,'-1.25')>0.and.index(review,'HDR')>0.and.document_undo_stamp(w%document)==before)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        stamp=document_undo_stamp(w%document)
        lighting=result%objectValue('lighting')
        valid=vector_arg(lighting,'direction',direction)
        call check_result(ut, ti, check_group, &
            'One lighting edit resolves the camera-space direction',result%boolValue('ok').and.stamp/=before.and. &
            valid.and.maxval(abs(direction-[0.0_dp,0.6_dp,0.8_dp]))<1e-10_dp)
        call lighting%delete()
        call result%delete()
        args=QJsonObject()
        call move_alloc(w%display_cache%lights,previous)
        allocate(w%display_cache%lights)
        w%display_cache%lights%unsupported_boundary=.true.
        call execute_operation(w,'inspect_view',args,result)
        call move_alloc(previous,w%display_cache%lights)
        warnings=result%objectValue('last_frame_warnings')
        lighting=result%objectValue('lighting')
        call check_result(ut, ti, check_group, &
            'Inspect view reports exposure, intensity and frame warnings', &
            result%boolValue('ok').and.warnings%contains('boundary').and..not.warnings%contains('visibility').and. &
            abs(lighting%doubleValue('exposure')+1.25_dp)<1e-10_dp.and.abs(lighting%doubleValue('intensity')-0.5_dp)<1e-10_dp)
        call warnings%delete()
        valid=vector_arg(lighting,'white_balance',direction)
        call check_result(ut, ti, check_group, &
            'Inspect view reports project HDR output',valid.and.lighting%boolValue('hdr').and. &
            lighting%stringValue('transfer')=='linear'.and.abs(lighting%doubleValue('compression')-0.4_dp)<1e-10_dp.and. &
            maxval(abs(direction-[1.25_dp,1.0_dp,0.5_dp]))<1e-10_dp)
        call args%delete()
        call lighting%delete()
        call result%delete()
        call issue(w, result, '{"command":"display.color","arguments":{"action":"lighting","direction":[0,0,0]}}')
        call check_result(ut, ti, check_group, &
            'A zero light direction leaves the project unchanged',.not.result%boolValue('ok').and. &
            document_undo_stamp(w%document)==stamp)
        call result%delete()
        args=object('{"action":"lighting","reset":true}')
        call execute_operation(w,'set_material',args,result)
        lighting=result%objectValue('lighting')
        valid=vector_arg(lighting,'direction',direction)
        call check_result(ut, ti, check_group, &
            'Lighting reset is independent of material overrides',result%boolValue('ok').and.valid.and. &
            maxval(abs(direction-defaults%direction))<1e-10_dp.and.abs(lighting%doubleValue('exposure')-defaults%exposure)<1e-10_dp)
        call lighting%delete()
        call args%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        valid=document_undo_stamp(w%document)==stamp.and.abs(w%document%scene%light%exposure+1.25_dp)<1e-10_dp.and. &
            w%document%scene%light%hdr.and.abs(w%document%scene%light%compression-0.4_dp)<1e-10_dp
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Lighting and its reset each take one Undo',valid.and.document_undo_stamp(w%document)==before)
        call issue(w, result, '{"command":"display.color","arguments":{"action":"lighting","position":[1,2,3],"range":5,'// &
            '"frame":{"origin":[10,20,30],"x_direction":[1,0,0],"z_direction":[0,-1,0]}}}')
        lighting=result%objectValue('lighting')
        valid=vector_arg(lighting,'position',direction)
        call check_result(ut, ti, check_group, &
            'A point light resolves the supplied frame into world coordinates',result%boolValue('ok').and.valid.and. &
            lighting%stringValue('light_type')=='point'.and.abs(lighting%doubleValue('range')-5)<1e-10_dp.and. &
            maxval(abs(direction-[11,17,32]))<1e-10_dp)
        call lighting%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Undo restores camera lighting',document_undo_stamp(w%document)==before.and..not.w%document%scene%light%point)
    end subroutine check_light_requests

    subroutine check_material_edits(ut, ti, w, bridge, session)
        use forcad_studio_scene,only: get_studio_material
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(*), intent(in) :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        character(:), allocatable :: name
        character(:), allocatable :: error
        type(QJsonObject) :: args, result
        character(*),parameter :: finish='{"command":"display.color","arguments":'// &
            '{"rgb":[45,92,107],"opacity":192,"metallic":100,"roughness":25}}'
        character(90),parameter :: invalid(*)=[character(90)::'{}','{"metallic":-1}','{"roughness":101}', &
            '{"metallic":2.5}','{"reset":false}','{"reset":true,"roughness":20}','{"reset":true,"face":7}', &
            '{"action":"create"}','{"action":"edit","name":"Panel"}','{"action":"detach","opacity":0}', &
            '{"action":"assign","name":"Panel","roughness":15}','{"face":1,"opacity":255}', &
            '{"specular":80}','{"action":"assign","name":"Panel","albedo":false}', &
            '{"action":"edit","name":"Panel","anisotropy":-1}','{"action":"create","name":"Panel","clearcoat":101}', &
            '{"reflection":100}','{"action":"assign","name":"Panel","transmission":1}', &
            '{"action":"edit","name":"Panel","reflection":101}','{"action":"edit","name":"Panel","transmission":-1}', &
            '{"action":"edit","name":"Panel","ior":0.99}','{"action":"create","name":"Panel","ior":4.1}', &
            '{"action":"edit","name":"Panel","absorption_distance":-1}','{"action":"edit","name":"P","tint_red":101}', &
            '{"action":"edit","name":"Panel","absorption_distance":1e13}','{"action":"edit","name":"P","tint_blue":-1}', &
            '{"action":"edit","name":"Panel","boundary":"open"}','{"action":"edit","name":"Panel","ray_depth":1.5}', &
            '{"action":"edit","name":"Panel","ray_depth":0}','{"action":"edit","name":"Panel","ray_depth":9}', &
            '{"action":"bind","name":"Panel","channel":"ray_depth","parameter":1}', &
            '{"action":"edit","name":"Panel","height_scale":-1}','{"action":"edit","name":"Panel","opacity_scale":100.1}', &
            '{"action":"edit","name":"Panel","normal_channel":"red"}','{"action":"edit","name":"P","roughness_channel":"rgb"}', &
            '{"action":"edit","name":"Panel","emission_channel":"alpha"}','{"action":"edit","name":"P","albedo":1}', &
            '{"action":"bind","name":"Panel","channel":"normal_channel","parameter":1}', &
            '{"action":"rename","name":"Panel"}','{"action":"rename","name":"Panel","new_name":""}', &
            '{"action":"rename","name":"Panel","new_name":"Body","face":4}','{"action":"create","name":"A","new_name":"B"}', &
            '{"action":"texture","name":"Panel","field":"u","texture_id":1}', &
            '{"action":"texture","name":"Panel","texture_id":0,"repeat":false}', &
            '{"action":"texture","name":"Panel","projection":"uv","frame":"World"}', &
            '{"action":"texture","name":"Panel","projection":"uvw","field":"w","repeat":false}', &
            '{"action":"texture","name":"Panel","projection":"uvw","scale":[1,1]}', &
            '{"action":"texture","name":"Panel","projection":"uvw","texture_id":1}', &
            '{"action":"texture","name":"Panel","projection":"uvw","working_frame":true}', &
            '{"action":"texture","name":"A","projection":"uv","patch_local":true}', &
            '{"action":"texture","name":"A","projection":"uvw","patch_local":false}', &
            '{"action":"texture","name":"A","projection":"box","patch_local":true,"frame":"World"}', &
            '{"action":"texture","name":"A","projection":"box","patch_local":true,"working_frame":true}', &
            '{"action":"texture","name":"A","projection":"box","anchor_patch":3}', &
            '{"action":"texture","name":"A","projection":"uv","multipatch_id":1}', &
            '{"action":"texture","name":"A","projection":"box","multipatch_id":1,"patch_local":true}', &
            '{"action":"texture","name":"A","projection":"box","multipatch_id":1,"frame":"World"}', &
            '{"action":"bind","name":"Panel","channel":"roughness"}', &
            '{"action":"bind","name":"Panel","channel":"rgb","parameter":1}']
        type(QJsonObject) :: selection
        integer(int64) :: initial_stamp,finish_stamp,partial_stamp
        integer :: i,id,rgb(3),opacity,metallic,roughness
        logical :: refused

        id=w%document%patches%active_id(2)
        initial_stamp=document_undo_stamp(w%document)
        refused=.true.
        do i=1,size(invalid)
            name='set_material'
            args=object(trim(invalid(i)))
            call prepare_operation(w,name,args,error)
            refused=refused.and.len(error)>0
            call args%delete()
        end do
        call check_result(ut, ti, check_group, 'An invalid material action or field fails before review',refused)
        name='set_material'
        args=object('{"retry_of":0,"opacity":192}')
        call prepare_operation(w,name,args,error)
        call check_result(ut, ti, check_group, &
            'A correction requires a positive result reference',len(error)>0.and.index(error,'retry_of')>0)
        call args%delete()
        if (.not. submit(ut, ti, mailbox, session, '{"retry_of":1,'//finish(2:))) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call check_result(ut, ti, check_group, &
            'Review shows finish percentages before the edit',index(review,'100%')>0.and.index(review,'25%')>0.and. &
            document_undo_stamp(w%document)==initial_stamp)
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        finish_stamp=document_undo_stamp(w%document)
        selection=result%objectValue('selection')
        call check_result(ut, ti, check_group, &
            'Approved edits expose finish percentages',result%boolValue('ok').and.result%boolValue('changed').and. &
            finish_stamp/=initial_stamp.and.selection%intValue('metallic')==100.and.selection%intValue('roughness')==25)
        call selection%delete()
        call result%delete()
        call issue(w, result, finish)
        call check_result(ut, ti, check_group, &
            'Repeating a finish adds no Undo',result%boolValue('ok').and..not.result%boolValue('changed',.true.).and. &
            document_undo_stamp(w%document)==finish_stamp)
        call result%delete()
        args=object('{"roughness":0}')
        call execute_operation(w,'set_material',args,result)
        call args%delete()
        partial_stamp=document_undo_stamp(w%document)
        call get_studio_material(w%document%scene,2,id,rgb,opacity,metallic,roughness)
        call check_result(ut, ti, check_group, &
            'Roughness preserves omitted fields',result%boolValue('ok').and.partial_stamp/=finish_stamp.and. &
            roughness==0.and.metallic==100.and.opacity==192.and.all(rgb==[45,92,107]))
        call result%delete()
        call issue(w, result, '{"command":"display.color","arguments":{"reset":true}}')
        selection=result%objectValue('selection')
        call check_result(ut, ti, check_group, &
            'Reset removes finish overrides',result%boolValue('ok').and.result%boolValue('changed').and. &
            selection%intValue('opacity')==255.and..not.selection%contains('metallic').and..not.selection%contains('roughness'))
        call selection%delete()
        call result%delete()
        call activate_command(w,undo_patch_command)
        call get_studio_material(w%document%scene,2,id,rgb,opacity,metallic,roughness)
        call check_result(ut, ti, check_group, &
            'Undo restores color, opacity and finish',document_undo_stamp(w%document)==partial_stamp.and. &
            roughness==0.and.metallic==100.and.opacity==192.and.all(rgb==[45,92,107]))
        call activate_command(w,undo_patch_command)
        call activate_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Undo of both edits returns to the original surface',document_undo_stamp(w%document)==initial_stamp)
    end subroutine check_material_edits

end module test_studio_assistant_display
