module forcad_test_studio_canvas_entry
    use forunittest, only: unit_tests
    use qt, only: QWidget, QTimer_singleShot, QApplication_activeModalWidget
    use studio_state, only: studio_t
    implicit none
    private
    public :: check_normal_canvas_entry

contains

    subroutine check_normal_canvas_entry(ut,ti)
        use forcad, only: nurbs_curve
        use qt, only: QApplication_processEvents, QPushButton, QMouseEvent, QEvent_MouseButtonPress, QEvent_MouseButtonRelease, &
            QCoreApplication_sendEvent,Qt_LeftButton,Qt_NoButton
        use studio_state, only: dp,sync_canvas_actions
        use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex
        use studio_single_patch, only: single_patch_count,read_single_patch_controls,single_patch_controls, &
            copy_single_patch_geometry,single_patch_available
        use studio_ui, only: build_ui,show_home,new_studio_project,apply_workspace_selection,invoke_command,active_length_unit
        use studio_units, only: model_length
        use studio_commands, only: transform_done_command
        use studio_scene, only: get_studio_material
        use studio_viewport_transform, only: transform_gizmo_pivot
        use studio_selection, only: selection_target_t,selection_control,selection_patch,selection_replace
        use studio_viewport_mesh_sizing, only: mesh_ruler_geometry,cancel_canvas_mesh,refresh_live_mesh_estimate
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: s
        type(QPushButton) :: create,undo,circle,apply_control
        type(single_patch_controls) :: controls
        type(viewport_camera) :: camera
        logical :: ready,navigable
        integer :: before,patch_id
        real(dp) :: start_x,start_weight

        call build_ui(s,empty_document=.true.)
        s%start_canvas_pending=.true.
        call show_home(s)
        call new_studio_project(s,'')
        call s%window%show()
        call QApplication_processEvents()
        ready=s%canvas_only.and..not.s%home_active.and..not.s%start_canvas_pending
        ready=ready.and.s%canvas_direct_view%isVisible().and.s%canvas_sketch%isVisible()
        ready=ready.and..not.s%command_ribbon%isVisible().and..not.s%canvas_expert_view%isVisible()
        call s%window%findChild('studioCanvasNew',create)
        ready=ready.and..not.create%isNull()
        if(ready)then
            call QTimer_singleShot(0, reject_unexpected_canvas_dialog,s)
            call create%click()
            call QApplication_processEvents()
            ready=s%project_tabs%active==2.and..not.allocated(s%document%project_directory).and.s%canvas_only
        end if
        if(ready)then
            before=single_patch_count(1,catalog=s%document%patches)
            call s%canvas_sketch%click()
            navigable=prepare_camera(s,camera)
            ready=s%curve_sketch%active.and.navigable
        end if
        if(ready)then
            call click_world([-1.0_dp,0.0_dp,0.0_dp])
            call click_world([0.0_dp,0.6_dp,0.0_dp])
            call click_world([1.0_dp,0.0_dp,0.0_dp])
            ready=s%canvas_review%isVisible().and.s%canvas_review%isEnabled()
        end if
        if(ready)then

            call s%canvas_review%click()
            ready=single_patch_count(1,catalog=s%document%patches)==before+1.and..not.allocated(s%construction)
        end if
        if(ready)then
            call s%window%findChild('studioCanvasUndo',undo)
            ready=.not.undo%isNull()
            patch_id=s%live_scene%variant
            if(ready)call check_inline_control()
            if(ready)call check_canvas_object_tools()
            if(ready)call undo%click()
            ready=ready.and.single_patch_count(1,catalog=s%document%patches)==before
        end if
        if(ready)call check_exact_drawing_plane()
        if(ready)then
            call s%canvas_primitive_open%click()
            call s%drawing_frame_button(1)%click()
            call s%window%findChild('studioCanvasPrimitiveCircle',circle)
            ready=s%canvas_primitive_panel%isVisible().and..not.circle%isNull()
        end if
        if(ready)then
            call circle%click()
            ready=prepare_camera(s,camera)
        end if
        if(ready)then
            call click_world([0.0_dp,0.0_dp,0.0_dp])
            call click_world([1.0_dp,0.0_dp,0.0_dp])

            ready=single_patch_count(1,catalog=s%document%patches)==before+1.and..not.allocated(s%construction)
        end if
        if(ready)then
            call check_live_mesh_ruler()
            if(ready)call undo%click()
            ready=ready.and.single_patch_count(1,catalog=s%document%patches)==before
        end if
        ready=ready.and.s%canvas_only.and..not.s%command_ribbon%isVisible().and..not.s%canvas_expert_view%isVisible()
        call ut%test(ti)%check(name='Live canvas commits shapes directly and automatically estimates cells on the model', &
            res=ready,expected=.true.,group='studio_widgets')
        ti=ti+1
        call s%window%delete()
    contains
        subroutine check_exact_drawing_plane()
            class(*),allocatable :: native
            real(dp),allocatable :: first(:),last(:)

            call s%canvas_sketch%click()
            call s%drawing_frame_button(2)%click()
            ready=s%drawing_panel%isVisible().and.trim(s%drawing_frame%caption)=='World XZ'
            if(.not.ready)return
            call s%drawing_origin(1)%setText('1')
            call s%drawing_origin(2)%setText('2')
            call s%drawing_origin(3)%setText('3')
            call s%drawing_set_origin%click()
            call s%drawing_coordinate(1)%setText('0')
            call s%drawing_coordinate(2)%setText('0')
            call s%drawing_add_point%click()
            call s%drawing_coordinate(1)%setText('2')
            call s%drawing_coordinate(2)%setText('1')
            call s%drawing_add_point%click()
            ready=s%canvas_review%isEnabled().and..not.s%drawing_frame_button(1)%isEnabled()
            if(.not.ready)return
            call s%canvas_review%click()
            patch_id=s%live_scene%variant
            call copy_single_patch_geometry(1,patch_id,native,catalog=s%document%patches)
            ready=.false.
            if(.not.allocated(native))return
            select type(curve=>native)
            type is(nurbs_curve)
                first=curve%cmp_Xg(0.0_dp)
                last=curve%cmp_Xg(1.0_dp)
                if(size(first)==3.and.size(last)==3)then
                    ready=maxval(abs(first-[1.0_dp,2.0_dp,3.0_dp]))<1.0e-10_dp.and. &
                        maxval(abs(last-[3.0_dp,2.0_dp,4.0_dp]))<1.0e-10_dp
                end if
            end select
            if(.not.ready)return
            call undo%click()
            ready=single_patch_count(1,catalog=s%document%patches)==before
        end subroutine check_exact_drawing_plane

        subroutine check_inline_control()
            call apply_workspace_selection(s,selection_target_t(selection_control,patch_id,1,item=1),selection_replace)
            call sync_canvas_actions(s)
            ready=s%canvas_control_edit%isVisible()
            if(.not.ready)return
            call read_single_patch_controls(1,controls,variant=patch_id,catalog=s%document%patches)
            ready=controls%valid
            if(.not.ready)return
            start_x=controls%points(1,1)
            start_weight=controls%weights(1)
            call QTimer_singleShot(0,reject_unexpected_canvas_dialog,s)
            call s%canvas_control_edit%click()
            call s%window%findChild('studioCanvasControlApply',apply_control)
            ready=s%canvas_control_active.and.s%canvas_control_panel%isVisible().and..not.apply_control%isNull()
            if(.not.ready)return
            call s%canvas_control_field(1)%setText('0.25')
            call s%canvas_control_field(4)%setText('2')
            call apply_control%click()
            call read_single_patch_controls(1,controls,variant=patch_id,catalog=s%document%patches)
            ready=controls%valid.and..not.s%canvas_control_active
            if(.not.ready)return
            ready=abs(controls%points(1,1)-0.25_dp)<1.0e-12_dp.and.abs(controls%weights(1)-2.0_dp)<1.0e-12_dp
            if(.not.ready)return
            call undo%click()
            call read_single_patch_controls(1,controls,variant=patch_id,catalog=s%document%patches)
            ready=controls%valid
            if(.not.ready)return
            ready=abs(controls%points(1,1)-start_x)<1.0e-12_dp.and.abs(controls%weights(1)-start_weight)<1.0e-12_dp
        end subroutine check_inline_control

        subroutine check_canvas_object_tools()
            type(QPushButton) :: apply_color,place
            integer :: old(3),rgb(3),opacity
            real(dp) :: pivot(3)

            call apply_workspace_selection(s,selection_target_t(selection_control,patch_id,1,item=1),selection_replace)
            call sync_canvas_actions(s)
            ready=s%canvas_whole%isVisible().and..not.s%canvas_delete%isVisible()
            if(.not.ready)return
            call s%canvas_whole%click()
            ready=s%canvas_color%isVisible().and.s%canvas_delete%isVisible().and.s%canvas_delete%isEnabled()
            if(.not.ready)return

            call get_studio_material(s%document%scene,1,patch_id,old,opacity)
            call s%canvas_color%click()
            call s%window%findChild('studioCanvasSetHexColor',apply_color)
            ready=s%canvas_color_row%isVisible().and..not.apply_color%isNull()
            if(.not.ready)return
            call s%canvas_color_hex%setText('#123abc')
            call apply_color%click()
            call get_studio_material(s%document%scene,1,patch_id,rgb,opacity)
            ready=all(rgb==[18,58,188])
            if(.not.ready)return
            call undo%click()
            call get_studio_material(s%document%scene,1,patch_id,rgb,opacity)
            ready=all(rgb==old)
            if(.not.ready)return

            call apply_workspace_selection(s,selection_target_t(selection_patch,patch_id,1),selection_replace)
            call s%canvas_move%click()
            ready=s%canvas_place_toggle%isVisible()
            if(.not.ready)return
            call s%canvas_place_toggle%click()
            call s%window%findChild('studioCanvasConfirmXYZ',place)
            ready=s%canvas_place_row%isVisible().and..not.place%isNull()
            if(.not.ready)return
            call s%canvas_place_xyz(1)%setText('0.12500001')
            call s%canvas_place_xyz(2)%setText('-0.25')
            call s%canvas_place_xyz(3)%setText('0.5')
            call place%click()
            pivot=transform_gizmo_pivot(s)
            ready=maxval(abs(pivot-model_length([0.12500001_dp,-0.25_dp,0.5_dp], &
                s%document%model_unit,active_length_unit(s))))<1.0e-10_dp
            if(.not.ready)return
            call invoke_command(s,transform_done_command)
            call undo%click()
            call apply_workspace_selection(s,selection_target_t(selection_patch,patch_id,1),selection_replace)
            call sync_canvas_actions(s)
            ready=s%canvas_delete%isVisible().and.s%canvas_delete%isEnabled()
            if(.not.ready)return
            call s%canvas_delete%click()
            ready=.not.single_patch_available(1,patch_id,s%document%patches)
            if(.not.ready)return
            call undo%click()
            ready=single_patch_available(1,patch_id,s%document%patches)
        end subroutine check_canvas_object_tools

        subroutine check_live_mesh_ruler()
            real(dp) :: origin(2),anchor(2)
            logical :: fits,linked
            integer(int64) :: first_count
            integer :: first_step

            patch_id=s%live_scene%variant
            call apply_workspace_selection(s,selection_target_t(selection_patch,patch_id,1),selection_replace)
            call sync_canvas_actions(s)
            ready=s%canvas_mesh%isVisible()
            if(.not.ready)return
            call s%canvas_mesh%click()
            call QApplication_processEvents()
            if(.not.allocated(s%mesh_plan))then
                ready=.false.
                return
            end if
            call mesh_ruler_geometry(s,origin,anchor,fits,linked)
            ready=fits.and.linked
            if(ready)then
                call click_screen(origin+[195.0_dp,64.0_dp])
                ready=s%mesh_plan%step>0
                call mesh_ruler_geometry(s,origin,anchor,fits,linked)
                ready=ready.and.fits.and.linked
            end if

            if(ready)then
                call refresh_live_mesh_estimate(s%callback)
                ready=allocated(s%mesh_plan%cells)
                if(ready)then
                    ready=s%mesh_plan%total>0.and..not.s%canvas_action_strip%isVisible()
                    first_count=s%mesh_plan%total
                    first_step=s%mesh_plan%step
                    call click_screen(origin+[53.0_dp,64.0_dp])
                    ready=ready.and.s%mesh_plan%step/=first_step.and..not.allocated(s%mesh_plan%cells)
                    call click_screen(origin+[195.0_dp,64.0_dp])
                    ready=ready.and.s%mesh_plan%step==first_step.and.allocated(s%mesh_plan%cells).and. &
                        s%mesh_plan%total==first_count
                end if
            end if
            call cancel_canvas_mesh(s)
        end subroutine check_live_mesh_ruler

        subroutine click_world(point)
            real(dp),intent(in) :: point(3)
            real(dp) :: projected(3)

            projected=project_vertex(camera,point)
            call click_screen(projected(:2))
        end subroutine click_world

        subroutine click_screen(screen)
            real(dp),intent(in) :: screen(2)
            type(QMouseEvent) :: event
            logical :: delivered

            event=QMouseEvent(QEvent_MouseButtonPress,screen(1),screen(2),Qt_LeftButton,Qt_LeftButton)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            call event%delete()
            event=QMouseEvent(QEvent_MouseButtonRelease,screen(1),screen(2),Qt_LeftButton,Qt_NoButton)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            call event%delete()
        end subroutine click_screen
    end subroutine check_normal_canvas_entry

    subroutine reject_unexpected_canvas_dialog(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: modal

        if(.not.present(data))return
        modal=QApplication_activeModalWidget()
        if(modal%isNull())return
        call modal%close()
    end subroutine reject_unexpected_canvas_dialog
end module forcad_test_studio_canvas_entry
