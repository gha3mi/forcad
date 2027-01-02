module test_studio_transform_widgets
    use test_studio_checks, only: check_result, require_result, setup_failed
    use forcad_studio_commands, only: translate_geometry_command, transform_exact_base, transform_apply_command, &
        transform_done_command, transform_command, affine_geometry_command, frame_align_command
    use forcad_studio_state, only: studio_t
    use qt, only: QEvent_MouseButtonPress, QEvent_MouseMove, QEvent_MouseButtonRelease, Qt_LeftButton, Qt_NoButton, &
        QJsonObject, QJsonDocument, QJsonDocument_fromJson, QJsonArray
    use forcad_studio_edit_history, only: document_undo_stamp, undo_document_edit, document_undo_result_t
    use forcad_studio_patch, only: single_patch_controls
    use forcad_studio_ui, only: invoke_command, select_multipatch_group, apply_workspace_selection_batch
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_viewport_camera, only: frame_workspace_scene, prepare_camera, set_viewport_orientation, &
        set_camera_reference, gizmo_screen_axes, zoom_live_viewport
    use forcad_studio_operations, only: execute_operation
    use forcad_render, only: camera_t => camera
    use forcad_core, only: rk, frame_t => frame, volume_t => volume
    use forcad_studio_scene, only: refresh_studio_scene, geometry_center
    use forcad_studio_selection, only: selection_patch, selection_target_t, selection_replace
    use forcad_studio_mcp_view, only: inspect_view
    use forcad_studio_mcp_transforms, only: transform_selection
    use forcad_studio_viewport_transform, only: transform_gizmo_point, transform_gizmo_pivot
    use test_studio_widget_fixtures, only: send_mouse
    implicit none(type, external)
    private

    public :: check_transform_coordinates, check_affine_alignment

    character(*), parameter :: check_group = 'studio_transform_widgets'

contains

    subroutine check_transform_coordinates(ut,ti,s,group,frame,ids)
        type(volume_t) :: solid
        logical :: matched
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: group,ids(2)
        type(frame_t),intent(in) :: frame
        type(single_patch_controls) :: before(2),current
        type(document_undo_result_t) :: undone
        type(camera_t) :: camera
        real(rk) :: center(3),expected(3),delta(3),axes(2,3),start(2),finish(2),values(3)
        real(rk) :: anchor(3),moved(3)
        integer :: op,route,member,i,axis
        integer(int64) :: stamp
        logical :: ok,pass
        character(:),allocatable :: error
        character(6),parameter :: names(3)=[character(6)::'Move','Rotate','Scale']
        real(rk),parameter :: tolerance=1.0e-9_rk

        call s%surface%resize(960,720)
        call set_camera_reference(s,.true.)
        s%snap_enabled=.true.
        s%grid_spacing=0.5_rk
        do member=1,2
            call s%document%patches%read_controls(3,before(member),ids(member))
        end do
        center=geometry_center(s%document%scene,s%document%patches,[3,3],ids)
        stamp=document_undo_stamp(s%document)
        do op=1,3
            pass=.true.
            do route=1,merge(5,4,op==1)
                s%lens%perspective=route==5
                call select_multipatch_group(s,group,reveal=.false.)
                if(route==5)then
                    ! An oblique view gives the local Z handle both depth and a visible screen direction.
                    call set_viewport_orientation(s,1)
                else
                    call set_viewport_orientation(s,merge(2,6,op==1))
                end if
                call frame_workspace_scene(s)
                if(s%transform_mode/=op)call invoke_command(s,translate_geometry_command+op-1)
                if (.not. require_result(ut, ti, check_group, 'Find camera for transform test', &
                    prepare_camera(s,camera))) return
                axis=merge(1,3,op==3)
                select case(route)
                case(1,5)
                    if(op==1)then
                        anchor=camera%project(before(1)%points(:,1))
                        call zoom_live_viewport(s,1.0_rk,anchor(1),anchor(2))
                        ok=prepare_camera(s,camera)
                        moved=camera%project(before(1)%points(:,1))
                        call check_result(ut, ti, check_group, 'Cursor zoom holds a tilted control at the pointer in '// &
                            merge('perspective ','orthographic',route==5),ok.and.norm2(moved-anchor)<tolerance)
                        call zoom_live_viewport(s,-1.0_rk,anchor(1),anchor(2))
                        if (.not. require_result(ut, ti, check_group, 'Find camera after cursor zoom', &
                            prepare_camera(s,camera))) return
                    end if
                    ok=transform_gizmo_point(s,axis,0.15_rk,start(1),start(2))
                    if(op/=2)ok=transform_gizmo_point(s,axis,0.8_rk,start(1),start(2))
                    if (.not. require_result(ut, ti, check_group, 'Tilted transform handle lies inside the viewport', &
                        ok)) return
                    axes=gizmo_screen_axes(camera,frame)
                    select case(op)
                    case(1)
                        anchor=camera%project(center)
                        moved=camera%project(center+0.5_rk*frame%axes(:,axis))
                        finish=start+(moved(:2)-anchor(:2))
                    case(2); ok=transform_gizmo_point(s,axis,0.4_rk,finish(1),finish(2))
                    case default; finish=start+67.0_rk*axes(:,axis)/norm2(axes(:,axis))
                    end select
                    call send_mouse(s%surface, QEvent_MouseButtonPress,start,Qt_LeftButton,Qt_LeftButton)
                    if (.not. require_result(ut, ti, check_group, 'Mouse acquires the tilted transform handle', &
                        s%transform_drag%axis == axis)) return
                    call send_mouse(s%surface, QEvent_MouseMove,finish,Qt_NoButton,Qt_LeftButton)
                    if (.not. require_result(ut, ti, check_group, 'Dragging a handle does not add an extra Undo', &
                        document_undo_stamp(s%document) == stamp)) return
                    call send_mouse(s%surface, QEvent_MouseButtonRelease,finish,Qt_LeftButton,Qt_NoButton)
                case(2,3)
                    ! The numeric command and Ctrl+T must focus the same bar.
                    call invoke_command(s,merge(transform_exact_base+op,transform_command,route==2))
                    if (.not. require_result(ut, ti, check_group, 'Exact input keeps the live transform open', &
                        s%transform_mode == op)) return
                    values=0.0_rk
                    if(op==1.and.route==2)then
                        call s%widgets%transform_inputs(3)%setValue(5.123456789_rk)
                        call ut%test(ti)%check(name='Compact transform inputs retain nine decimal places',group=check_group, &
                            res=abs(s%widgets%transform_inputs(3)%value()-5.123456789_rk)<1.0e-11_rk,expected=.true.)
                        ti=ti+1
                    end if
                    if(op==1)values(3)=5.0_rk
                    if(op==2)values(3)=90.0_rk
                    if(op==3)values=[2,1,1]
                    do i=1,3
                        call s%widgets%transform_inputs(i)%setValue(values(i))
                    end do
                    if (.not. require_result(ut, ti, check_group, 'Exact transform updates live', &
                        s%transform_drag%numeric .and. document_undo_stamp(s%document) == stamp)) return
                    call invoke_command(s,transform_apply_command)
                case default
                    select case(op)
                    case(1); call request('{"op":"move","offset":[0,0,5],"unit":"mm","working_frame":true}')
                    case(2); call request('{"op":"rotate","angles":[0,0,90],"pivot":"selection_center","working_frame":true}')
                    case default; call request('{"op":"scale","factors":[2,1,1],"pivot":"selection_center","working_frame":true}')
                    end select
                    if (setup_failed(ut, ti, check_group, error)) return
                end select
                do member=1,2
                    call s%document%patches%read_controls(3,current,ids(member))
                    pass=pass.and.all(current%weights==before(member)%weights)
                    do i=1,size(current%weights)
                        expected=before(member)%points(:,i)
                        delta=frame%vector_to_local(expected-center)
                        select case(op)
                        case(1); expected=expected+0.5_rk*frame%axes(:,3)
                        case(2); expected=center+frame%vector_to_world([-delta(2),delta(1),delta(3)])
                        case default; expected=expected+delta(1)*frame%axes(:,1)
                        end select
                        pass=pass.and.norm2(expected-current%points(:,i))<tolerance
                    end do
                end do
                call undo_document_edit(s%document,undone)
                pass=pass.and.undone%changed.and.document_undo_stamp(s%document)==stamp
                do member=1,2
                    call s%document%patches%read_controls(3,current,ids(member))
                    pass=pass.and.all(current%points==before(member)%points)
                end do
                call refresh_studio_scene(s%document%scene,s%document%patches)
            end do
            call check_result(ut, ti, check_group, &
                trim(names(op))//' agrees for Qt drag, live inputs, Ctrl+T and Assistant with one assembly Undo',pass)
        end do
        call request('{"op":"rotate","angles":[0,0,360],"working_frame":true}')
        call check_result(ut, ti, check_group, &
            'A full turn in a tilted frame preserves the Undo history',len(error)==0.and.document_undo_stamp(s%document)==stamp)
        call select_multipatch_group(s,group,reveal=.false.)
        call set_viewport_orientation(s,6)
        call frame_workspace_scene(s)
        if(s%transform_mode/=3)call invoke_command(s,translate_geometry_command+2)
        ok=transform_gizmo_point(s,1,0.8_rk,start(1),start(2))
        if (.not. require_result(ut, ti, check_group, 'Find scale handle for canceled drag', &
            ok)) return
        call send_mouse(s%surface, QEvent_MouseButtonPress,start,Qt_LeftButton,Qt_LeftButton)
        s%document%frames%active=0
        call send_mouse(s%surface, QEvent_MouseButtonRelease,start+[65,0],Qt_LeftButton,Qt_NoButton)
        call check_result(ut, ti, check_group, &
            'Changing the frame during a drag cancels the edit',s%transform_drag%axis==0.and.document_undo_stamp(s%document)==stamp)
        s%document%frames%active=s%document%frames%index_of('Flange')
        call s%widgets%transform_pivot%setCurrentIndex(2)
        do i=1,3
            call s%widgets%transform_pivot_inputs(i)%setValue(10.0_rk*i)
        end do
        pass=norm2(transform_gizmo_pivot(s)-frame%point_to_world([1,2,3]*1.0_rk))<tolerance
        s%transform_custom_pivot(1)=1.0_rk+1.0e-12_rk
        call s%widgets%transform_pivot_inputs(2)%setValue(12.5_rk)
        pass=pass.and.s%transform_custom_pivot(1)==1.0_rk+1.0e-12_rk.and.s%transform_custom_pivot(2)==1.25_rk
        call s%widgets%transform_pivot%setCurrentIndex(1)
        pass=pass.and.norm2(transform_gizmo_pivot(s)-frame%origin)<tolerance
        call check_result(ut, ti, check_group, &
            'Handles use the custom display pivot or frame origin',pass)
        call s%widgets%transform_pivot%setCurrentIndex(0)
        call solid%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call solid%transform(reshape(real([1,0,0,0,0,0,0,0,1],rk),[3,3]),invertible=.true.)
        if (.not. require_result(ut, ti, check_group, 'Find camera for scale rejection', &
            prepare_camera(s,camera))) return
        axes=gizmo_screen_axes(camera,frame)
        ok=transform_gizmo_point(s,1,0.8_rk,start(1),start(2))
        if (.not. require_result(ut, ti, check_group, 'Find tilted scale handle', &
            ok)) return
        finish=start-67.0_rk*axes(:,1)/norm2(axes(:,1))
        call send_mouse(s%surface, QEvent_MouseButtonPress,start,Qt_LeftButton,Qt_LeftButton)
        call send_mouse(s%surface, QEvent_MouseMove,finish,Qt_NoButton,Qt_LeftButton)
        call send_mouse(s%surface, QEvent_MouseButtonRelease,finish,Qt_LeftButton,Qt_NoButton)
        call check_result(ut, ti, check_group, 'A snapped zero scale reports the core cause on mouse release', &
            s%diagnostic%cause%get_code()==1024.and.document_undo_stamp(s%document)==stamp)
        call s%diagnostic%cause%reset()
        call s%widgets%transform_inputs(2)%setValue(0.0_rk)
        call invoke_command(s,transform_apply_command)
        call check_result(ut, ti, check_group, &
            'An exact zero scale reports the core cause and keeps Undo',solid%err%get_code()==1024.and. &
            s%diagnostic%cause%get_code()==solid%err%get_code().and.s%diagnostic%cause%get_message()==solid%err%get_message().and. &
            document_undo_stamp(s%document)==stamp)
        call s%widgets%transform_inputs(2)%setValue(1.0_rk)
        call request('{"op":"scale","factors":[1,0,1]}',same_cause=matched)
        call check_result(ut, ti, check_group, &
            'Singular scale returns six Core fields and keeps Undo',matched.and. &
            error==solid%err%get_message().and.document_undo_stamp(s%document)==stamp)
        call request('{"steps":[{"op":"move","axis":"Z","value":5},{"op":"scale","axis":"X","value":0}],'// &
            '"unit":"mm","working_frame":true}',scene=.true.,same_cause=matched)
        pass=matched.and.index(error,'Step 2')==1.and.document_undo_stamp(s%document)==stamp.and.s%diagnostic%cause%get_code()==1024
        do member=1,2
            call s%document%patches%read_controls(3,current,ids(member))
            pass=pass.and.all(current%points==before(member)%points)
        end do
        call check_result(ut, ti, check_group, &
            'Second step failure keeps both members and the Core cause',pass)
        call request('{"steps":[{"op":"scale","axis":"X","value":2},{"op":"move","axis":"Z","value":5}],'// &
            '"unit":"mm","working_frame":true,"pivot":[10,-20,30]}',scene=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        center=frame%point_to_world([1,-2,3]*1.0_rk)
        pass=s%diagnostic%cause%ok
        do member=1,2
            call s%document%patches%read_controls(3,current,ids(member))
            do i=1,size(current%weights)
                expected=before(member)%points(:,i)
                delta=frame%vector_to_local(expected-center)
                expected=expected+delta(1)*frame%axes(:,1)+0.5_rk*frame%axes(:,3)
                pass=pass.and.norm2(current%points(:,i)-expected)<tolerance
            end do
        end do
        call undo_document_edit(s%document,undone)
        call check_result(ut, ti, check_group, 'Scene scale and move share a custom pivot and one Undo', &
            pass.and.undone%changed.and.document_undo_stamp(s%document)==stamp)
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call invoke_command(s,transform_done_command)
        call select_multipatch_group(s,group,reveal=.false.)
        call set_camera_reference(s,.false.)
        call set_viewport_orientation(s,1)
        s%snap_enabled=.false.
        s%grid_spacing=1.0_rk
    contains
        subroutine request(json,scene,same_cause)
            character(*),intent(in) :: json
            logical,optional,intent(in) :: scene
            logical,optional,intent(out) :: same_cause
            type(QJsonDocument) :: doc
            type(QJsonObject) :: args,result,reported
            doc=QJsonDocument_fromJson(json)
            args=doc%object()
            if(present(scene))then
                call execute_operation(s,'transform_scene',args,result)
            else
                call execute_operation(s,'transform_selection',args,result)
            end if
            error=result%stringValue('error')
            if(present(same_cause))then
                reported=result%objectValue('diagnostic')
                same_cause=.not.result%boolValue('ok').and.reported%intValue('code')==solid%err%get_code().and. &
                    reported%stringValue('category')==solid%err%get_category().and. &
                    reported%stringValue('location')==solid%err%get_location().and. &
                    reported%stringValue('message')==solid%err%get_message().and. &
                    reported%stringValue('suggestion')==solid%err%get_suggestion().and. &
                    reported%stringValue('severity')=='error'
                call reported%delete()
            end if
            call args%delete()
            call result%delete()
            call doc%delete()
        end subroutine request
    end subroutine check_transform_coordinates

    subroutine check_affine_alignment(ut,ti,s,group,frame,ids)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: group,ids(2)
        type(frame_t),intent(in) :: frame
        type(single_patch_controls) :: before(2),current
        type(document_undo_result_t) :: undone
        type(QJsonDocument) :: doc
        type(QJsonObject) :: args,result,item
        type(QJsonArray) :: values
        integer(int64) :: stamp
        real(rk) :: expected(3),local(3)
        integer :: member,i,route,mode
        logical :: ok
        character(:),allocatable :: error
        character(*),parameter :: requests(*)=[character(150):: &
            '{"op":"affine","matrix":[[1,0.5,0],[0,1,0],[0,0,1]],"offset":[0,0,5],'// &
                '"pivot":[10,-20,30],"working_frame":true,"unit":"mm"}', &
            '{"op":"align","destination":"World"}','{"op":"align","destination":"Flange"}', &
            '{"op":"align","source":"World","destination":"Flange"}']
        character(*),parameter :: labels(*)=[character(78):: &
            'Shear and move 5 mm about a local pivot in the bar and Assistant', &
            'Align the tilted multipatch to World in the bar and Assistant', &
            'Self-alignment preserves all controls and records no Undo in either route', &
            'Explicit source overrides the working frame in both routes']
        do member=1,2
            call s%document%patches%read_controls(3,before(member),ids(member))
        end do
        stamp=document_undo_stamp(s%document)
        do mode=1,size(requests)
            ok=.true.
            do route=1,2
                call select_multipatch_group(s,group,reveal=.false.)
                if(route==1)then
                    if(mode==1)then
                        call invoke_command(s,affine_geometry_command)
                        associate(c=>s%coordinates)
                            ok=ok.and.c%active
                            call c%field(2,1)%setText('0.5')
                            call c%selector%setCurrentIndex(3)
                            call c%field(3,4)%setText('5')
                            call c%pivot%setCurrentIndex(2)
                            call c%field(1,5)%setText('10')
                            call c%field(2,5)%setText('-20')
                            call c%field(3,5)%setText('30')
                            call c%selector%setCurrentIndex(0)
                            ok=ok.and.c%field(2,1)%text()=='0.5'
                            call c%apply%click()
                            ok=ok.and..not.c%active
                        end associate
                        args=QJsonObject()
                        result=QJsonObject()
                        call inspect_view(s,args,result,error)
                        if (setup_failed(ut, ti, check_group, error)) return
                        item=result%objectValue('transform_pivot')
                        values=item%arrayValue('custom_point')
                        ok=ok.and.item%stringValue('mode')=='custom'.and.item%stringValue('frame')=='Flange'.and. &
                            item%stringValue('unit')=='mm'.and.values%size()==3.and.all([(values%doubleAt(i),i=0,2)]==[10,-20,30])
                        call values%delete()
                        call item%delete()
                        call result%delete()
                        call args%delete()
                    else
                        call invoke_command(s,frame_align_command)
                        associate(a=>s%alignment)
                            ok=ok.and.a%active.and.a%source%currentText()=='Flange'.and.a%destination%currentText()=='World'
                            if(mode==4)call a%source%setCurrentIndex(0)
                            if(mode/=2)call a%destination%setCurrentIndex(1)
                            ok=ok.and.document_undo_stamp(s%document)==stamp
                            call a%align%click()
                            ok=ok.and..not.a%active
                        end associate
                    end if
                else
                    doc=QJsonDocument_fromJson(trim(requests(mode)))
                    args=doc%object()
                    result=QJsonObject()
                    call transform_selection(s,args,result,error)
                    if (setup_failed(ut, ti, check_group, error)) return
                    ok=ok.and.(result%boolValue('changed').eqv.(mode/=3))
                    if(mode/=1)then
                        item=result%objectValue('source')
                        ok=ok.and.item%stringValue('name')==trim(merge('World ','Flange',mode==4))
                        call item%delete()
                        item=result%objectValue('destination')
                        ok=ok.and.item%stringValue('name')==trim(merge('World ','Flange',mode==2))
                        call item%delete()
                    end if
                    call result%delete()
                    call args%delete()
                    call doc%delete()
                end if
                do member=1,2
                    call s%document%patches%read_controls(3,current,ids(member))
                    ok=ok.and.all(current%weights==before(member)%weights)
                    do i=1,size(current%weights)
                        expected=before(member)%points(:,i)
                        local=frame%point_to_local(expected)
                        select case(mode)
                        case(1); expected=expected+0.5_rk*(local(2)+2)*frame%axes(:,1)+0.5_rk*frame%axes(:,3)
                        case(2); expected=local
                        case(4); expected=frame%point_to_world(expected)
                        case default; ok=ok.and.all(current%points(:,i)==expected)
                        end select
                        ok=ok.and.norm2(current%points(:,i)-expected)<1.0e-10_rk
                    end do
                end do
                if(mode/=3)then
                    call undo_document_edit(s%document,undone)
                    ok=ok.and.undone%changed
                    do member=1,2
                        call s%document%patches%read_controls(3,current,ids(member))
                        ok=ok.and.all(current%points==before(member)%points).and.all(current%weights==before(member)%weights)
                    end do
                    call refresh_studio_scene(s%document%scene,s%document%patches)
                end if
                ok=ok.and.document_undo_stamp(s%document)==stamp.and.s%document%frames%name_at(s%document%frames%active)=='Flange'
            end do
            call ut%test(ti)%check(name=trim(labels(mode)),group=check_group,res=ok,expected=.true.)
            ti=ti+1
        end do
        call select_multipatch_group(s,group,reveal=.false.)
        call invoke_command(s,frame_align_command)
        call s%alignment%source%setCurrentIndex(0)
        call s%alignment%destination%setCurrentIndex(1)
        s%document%frames%entries(1)%placement%origin(1)=s%document%frames%entries(1)%placement%origin(1)+1
        call s%alignment%align%click()
        s%document%frames%entries(1)%placement=frame
        ok=.not.s%alignment%active.and.document_undo_stamp(s%document)==stamp
        do member=1,2
            call s%document%patches%read_controls(3,current,ids(member))
            ok=ok.and.all(current%points==before(member)%points)
        end do
        call ut%test(ti)%check(name='Redefining an active alignment frame cancels the edit', &
            group=check_group,res=ok,expected=.true.)
        ti=ti+1
        call apply_workspace_selection_batch(s,[selection_target_t(selection_patch,ids(1),3), &
            selection_target_t(selection_patch,ids(2),3)],selection_replace)
        doc=QJsonDocument_fromJson(trim(requests(1)))
        args=doc%object()
        result=QJsonObject()
        call transform_selection(s,args,result,error)
        ok=len(error)>0.and.document_undo_stamp(s%document)==stamp.and..not.s%widgets%ribbon%align_frames%isEnabled()
        call ut%test(ti)%check(name='A multiple selection cannot transform just its last member',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        call result%delete()
        call args%delete()
        call doc%delete()
        call select_multipatch_group(s,group,reveal=.false.)
    end subroutine check_affine_alignment

end module test_studio_transform_widgets
