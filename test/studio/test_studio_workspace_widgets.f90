module test_studio_workspace_widgets
    use test_studio_checks, only: check_result, require_result, setup_failed, fail_case
    use forcad_studio_view_controls, only: set_view_options
    use forcad_studio_commands, only: interaction_options_command, snap_options_command, appearance_options_command, &
        undo_patch_command, canvas_command, primitive_command, units_command, select_tool_command, &
        clear_selection_command, fit_scene_command, fit_around_panels_command, project_show_all_command, grid_snap, &
        home_command, resume_project_command, grid_spacing_command, view_ribbon_tab, project_ribbon_tab, &
        frame_choice_command, reset_controls_command, control_net_layer_command
    use forcad_studio_view_options, only: view_options_t, opt_labels, opt_zoom, opt_scale, opt_rotate, &
        opt_mesh_color, opt_edge_alpha, opt_top, opt_grid_count, opt_minimum
    use forcad_studio_state, only: studio_t, area_box
    use qt, only: QScrollBar, QToolButton, QLabel, QApplication_processEvents, Qt_Key_Return, Qt_Key_Escape, &
        QProgressBar, QJsonObject, QThread_msleep, QAction, QPlainTextEdit
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_patch, only: studio_native_patch
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_ui, only: invoke_command, open_project_tab, set_workspace_grid_spacing
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_viewport_camera, only: prepare_camera, viewport_sample_count
    use, intrinsic :: iso_c_binding, only: c_ptr, c_associated
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_quality_controls, only: set_viewport_quality
    use forcad_studio_labels, only: integer_text
    use forcad_studio_units, only: unit_mm, unit_cm, unitless
    use forcad_render, only: camera_t => camera, render_settings
    use forcad_core, only: rk
    use forcad_studio_core_primitives, only: line_shape, rectangle_shape, box_shape, stage_studio_primitive
    use forcad_studio_scene, only: studio_scene_set_visible
    use forcad_studio_status_hints, only: status_hint_text
    use forcad_studio_status_bar, only: studio_status_log, progress_project, progress_frame, progress_trace, &
        progress_delay_ms
    use forcad_studio_project_file, only: reset_project_document, save_project_document
    use forcad_studio_tool_style, only: exit_construction
    use forcad_studio_mcp_view, only: set_workspace
    use test_studio_widget_fixtures, only: send_key
    implicit none(type, external)
    private

    public :: check_reset_controls, check_inline_units, check_viewport_actions, check_compact_status, &
        check_project_loading, check_compact_tools, check_inline_grid, check_quality_controls, &
        check_camera_controls

    character(*), parameter :: check_group = 'studio_workspace_widgets'
    real(rk), parameter :: tol = 1.0e-8_rk

contains

    subroutine check_reset_controls(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(c_ptr) :: ribbon,header

        ribbon=w%widgets%ribbon_tabs%ptr
        header=w%inspector%headers(1)%ptr
        w%zoom=2.0_rk
        w%viewport_quality%target_fps=48.0_rk
        call invoke_command(w,reset_controls_command)
        call check_result(ut, ti, check_group, &
            'Reset restores the view and retains preferences and widgets', &
            abs(w%zoom-1.0_rk)<tol.and.w%viewport_quality%target_fps==48.0_rk.and. &
            c_associated(ribbon,w%widgets%ribbon_tabs%ptr).and.c_associated(header,w%inspector%headers(1)%ptr))
        w%viewport_quality%target_fps=60.0_rk
    end subroutine check_reset_controls

    subroutine check_inline_units(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer(int64) :: before
        logical :: ok

        before=document_undo_stamp(w%document)
        call w%status%unit_button%click()
        associate(u=>w%unit_tool,d=>w%document)
            ok=u%bar%isVisible().and.u%model%currentIndex()==unit_cm.and.u%display%currentIndex()==unit_mm
            call u%model%setCurrentIndex(unitless)
            ok=ok.and..not.u%display%isEnabled().and.u%display%currentIndex()==unitless
            call u%set%click()
            ok=ok.and..not.u%active.and.d%model_unit==unitless.and.d%display_unit==unitless.and.document_undo_stamp(d)/=before
            call invoke_command(w,undo_patch_command)
            ok=ok.and.d%model_unit==unit_cm.and.d%display_unit==unit_mm.and.document_undo_stamp(d)==before
            call invoke_command(w,units_command)
            ok=ok.and.u%active.and.u%display%isEnabled()
            call w%strip%dismiss_editor()
            call check_result(ut, ti, check_group, &
                'Status and ribbon share one unit edit and one Undo',ok.and..not.u%active.and.document_undo_stamp(d)==before)
        end associate
    end subroutine check_inline_units

    subroutine check_viewport_actions(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer,parameter :: shared(*)=[select_tool_command,clear_selection_command,fit_scene_command, &
            fit_around_panels_command,project_show_all_command]
        integer :: i
        type(QAction) :: fit,other
        type(QToolButton) :: ribbon_fit
        logical :: ok

        ok=.true.
        do i=1,size(shared)
            if(count(w%action_bindings(:w%action_count)%command==shared(i))/=1)ok=.false.
        end do
        call check_result(ut, ti, check_group, 'Viewport, ribbon and Scene register each shared action once',ok)
        call w%command_ribbon%findChild('studioViewFitSceneButton',ribbon_fit)
        fit=w%widgets%viewport_fit%defaultAction()
        other=ribbon_fit%defaultAction()
        call check_result(ut, ti, check_group, &
            'Both Fit all buttons use the same shortcut and action',fit%serial==other%serial.and. &
            fit%shortcut()=='F'.and.w%widgets%ribbon%view_fit_action%shortcut()=='Shift+F')
        call w%widgets%area_selection_actions(1)%trigger()
        ok=w%area_selection_tool==area_box.and..not.w%widgets%ribbon%select_action%isChecked()
        ok=ok.and.index(status_hint_text(w%widgets%viewport_pick),'Box')>0
        call w%widgets%ribbon%select_action%trigger()
        call check_result(ut, ti, check_group, &
            'Selection mode and viewport hint follow the ribbon',ok.and.w%widgets%ribbon%select_action%isChecked().and. &
            .not.w%widgets%area_selection_actions(1)%isChecked().and.index(status_hint_text(w%widgets%viewport_pick),'Click')>0)
        call w%widgets%snap_mode_actions(grid_snap)%trigger()
        call w%widgets%control_drag_actions(3)%trigger()
        ok=w%widgets%viewport_snap%isChecked().and.w%widgets%snap_mode_actions(grid_snap)%isChecked().and. &
            w%widgets%control_drag_actions(3)%isChecked().and..not.w%widgets%control_drag_actions(0)%isChecked()
        call w%widgets%viewport_snap%click()
        ok=ok.and..not.w%snap_enabled.and.w%widgets%snap_mode_actions(1)%isChecked()
        call w%widgets%viewport_snap%click()
        call check_result(ut, ti, check_group, &
            'Snap restores the target and preserves drag constraints',ok.and.w%snap_enabled.and. &
            w%snap_target==grid_snap.and.w%control_constraint==3.and.w%widgets%snap_mode_actions(grid_snap)%isChecked())
    end subroutine check_viewport_actions

    subroutine check_compact_status(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(QLabel) :: guidance,summary,value
        integer :: job,height
        integer(int64) :: now,rate
        type(QPlainTextEdit) :: history
        type(QScrollBar) :: scroll
        type(studio_status_log) :: saved
        integer :: i,anchor
        logical :: ok
        character(*),parameter :: warning='Choose two matching faces before creating a join.'

        call w%window%resize(640,620)
        call QApplication_processEvents()
        call QApplication_processEvents()
        call w%window%findChild('studioStatusGuidance',guidance)
        call w%window%findChild('studioStatusScene',summary)
        call w%window%findChild('studioMessagesList',history)
        associate(s=>w%status)
            call s%takeLog(saved)
            call s%setHint('')
            call s%setContext('','mm','Ready')
            call s%setSceneSummary('3 patches visible')
            if(.not.summary%isVisible())write(*,*) 'Status widths (bar, guidance, scene, units, metrics, messages):', &
                s%widget%width(),guidance%width(),summary%textWidth(summary%text()),s%unit_button%width(), &
                s%performance%width(),s%messages%width()
            call check_result(ut, ti, check_group, &
                'Scene counts are read-only when nothing is selected',summary%isVisible().and..not.s%context%isVisible())
            call s%setSelection('Control point 12 · XYZ (0, 1, 2) · Weight 0.75 · Upper housing','Control point 12')
            call s%setAssistantActivity('Assistant · Editing the project','1:32',.false.)
            call check_result(ut, ti, check_group, &
                'Compact activity and selection both keep useful captions',s%context%isVisible().and. &
                index(s%context%text(),'12')>0.and.s%assistant%isVisible().and.index(s%assistant%text(),'1:32')>0)
            call s%setAssistantActivity('Assistant · Waiting for approval','1:32',.true.)
            call s%showMessage(warning,warning=.true.)
            call QApplication_processEvents()
            anchor=s%performance%x()
            ok=index(guidance%text(),'Choose two matching')==1.and.guidance%accessibleDescription()==warning
            ok=ok.and.guidance%textWidth(guidance%text())<=guidance%width()
            ok=ok.and.s%assistant%isVisible().and.index(s%assistant%text(),'Review')>0
            if(s%context%isVisible())ok=ok.and.len_trim(s%context%text())>0.and.s%context%text()/='…'
            call check_result(ut, ti, check_group, &
                'Warnings take priority without a blank selection button',ok.and. &
                s%messages%x()+s%messages%width()<=s%widget%width())
            call w%window%findChild('studioProgressValue',value)
            height=w%surface%height()
            call system_clock(now,rate)
            call s%beginProgress(progress_project,'Reading project geometry and connected meshes',job,started=now-rate)
            call s%updateProgress(job,42)
            call s%refreshProgress()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Compact progress keeps warnings, viewport and timing in place', &
                value%isVisible().and.value%text()=='42%'.and.guidance%accessibleDescription()==warning.and. &
                len(guidance%text())>0.and.guidance%textWidth(guidance%text())<=guidance%width().and. &
                s%performance%x()==anchor.and.height==w%surface%height().and.s%assistant%isVisible())
            call s%endProgress(job)
            call s%setAssistantActivity('','',.false.)
            do i=1,36
                call s%showMessage('Completed step '//integer_text(i))
            end do
            call s%messages%click()
            call QApplication_processEvents()
            scroll=history%verticalScrollBar()
            call check_result(ut, ti, check_group, &
                'Messages opens on the latest entry and marks warnings read',history%isVisible().and. &
                scroll%maximum()>0.and.scroll%value()==scroll%maximum().and.index(history%toPlainText(), &
                'Completed step 36')>0.and. &
                index(s%messages%text(),'1')==0)
            call scroll%setValue(2)
            call s%showMessage('Another entry')
            call QApplication_processEvents()
            ok=scroll%value()==2
            call s%close_drawer%click()
            call s%messages%click()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Updates preserve scroll and reopening shows the latest message', &
                ok.and.scroll%value()==scroll%maximum().and.index(history%toPlainText(),'Another entry')>0)
            call s%close_drawer%click()
            call s%restoreLog(saved)
        end associate
    end subroutine check_compact_status

    subroutine check_project_loading(ut, ti, w, directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        integer,parameter :: n=143
        type(QProgressBar) :: progress
        type(QLabel) :: performance
        type(QToolButton) :: messages
        type(studio_document_t) :: source
        type(studio_native_patch) :: patches(n)
        character(16) :: names(n)
        character(:),allocatable :: path,error
        integer :: i,kind,last,tab,unit,anchor,job,frame,old
        integer(int64) :: before,now,rate
        character(:),allocatable :: guidance

        call w%window%findChild('studioStatusProgress',progress)
        call w%window%findChild('studioStatusMessages',messages)
        call w%window%findChild('studioViewportPerformance',performance)
        call w%surface%update()
        call QApplication_processEvents()
        call w%performance_timer%start(0)
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, &
            'Redraw reports timing and cache size by default',performance%isVisible().and. &
            index(performance%text(),' fps')>0.and.index(performance%text(),' ms · Cache ')>0.and.index(performance%text(), &
            ' MiB')>0)
        anchor=performance%x()
        guidance=w%status%currentMessage()
        ! Finish progress from prior viewport work before testing the delay in isolation.
        call w%status%clearProgress()
        ! Use the same clock origin for the two sides of the delay, even on a busy machine.
        call system_clock(now,rate)
        call w%status%beginProgress(progress_frame,'Drawing view',frame,started=now)
        call w%status%refreshProgress(now+rate*progress_delay_ms/1000-1)
        call check_result(ut, ti, check_group, 'A short frame does not flash progress',.not.progress%isVisible())
        call w%status%refreshProgress(now+rate*progress_delay_ms/1000)
        call check_result(ut, ti, check_group, 'Drawing progress appears at the delay boundary',progress%isVisible().and. &
            w%status%activeProgress()==progress_frame)
        call w%status%endProgress(frame)
        call w%status%beginProgress(progress_project,'Opening project',job,started=now-rate)
        call w%status%updateProgress(job,37)
        call w%status%refreshProgress()
        call check_result(ut, ti, check_group, &
            'Opening progress occupies the status bar alongside guidance',progress%isVisible().and.progress%value()==37.and. &
            w%status%currentMessage()==guidance.and.progress%accessibleName()=='Opening project')
        call w%status%setAssistantActivity('Assistant · Editing the project',elapsed='1:32')
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, 'Progress and Assistant keep performance aligned right', &
            performance%isVisible().and.performance%x()==anchor.and.performance%x()>w%status%assistant%x())
        call w%status%setAssistantActivity('',elapsed='')
        call w%status%updateProgress(job,label='Reading meshes')
        call w%status%refreshProgress()
        call check_result(ut, ti, check_group, &
            'Unknown work has no estimated percentage',progress%maximum()==0.and.progress%accessibleName()=='Reading meshes')
        old=frame
        call w%status%beginProgress(progress_frame,'Drawing view',frame,started=now-rate)
        call w%status%updateProgress(frame,62)
        call w%status%updateProgress(old,98)
        call w%status%endProgress(old)
        call w%status%refreshProgress()
        call check_result(ut, ti, check_group, &
            'The foreground task keeps priority',w%status%activeProgress()==progress_project)
        call w%status%endProgress(job)
        call check_result(ut, ti, check_group, 'Finishing defers range changes and disables stale cancellation', &
            progress%maximum()==0.and.w%status%activeProgress()==0)
        call w%status%refreshProgress()
        call check_result(ut, ti, check_group, &
            'A new frame survives stale progress and completion',progress%value()==62.and.w%status%activeProgress()==progress_frame)
        call w%status%beginProgress(progress_trace,'Tracing',job,cancellable=.true.,started=now-rate)
        call w%status%updateProgress(job,25,detail='4 / 16 samples')
        call w%status%refreshProgress()
        call check_result(ut, ti, check_group, &
            'A cancellable trace exposes sample counts',w%status%cancel_progress%isVisible().and. &
            index(progress%accessibleDescription(),'4 / 16 samples')>0)
        call w%status%clearProgress()
        call w%status%updateProgress(frame,83)
        call w%status%refreshProgress()
        call check_result(ut, ti, check_group, &
            'Old jobs cannot reappear in another tab',.not.progress%isVisible().and..not.w%status%cancel_progress%isVisible())

        call reset_project_document(source,.false.)
        do i=1,n
            write(names(i),'(a,i0)') 'Panel ',i
            call stage_studio_primitive(rectangle_shape,[i,0,0]*1.0_rk,[1,1,0]*1.0_rk,patches(i),error)
            if (setup_failed(ut, ti, check_group, error)) return
        end do
        call source%patches%publish(patches,names,kind,last,error,record=.false.)
        if (setup_failed(ut, ti, check_group, error)) return
        call studio_scene_set_visible(source%scene,kind,last-1,.false.,source%patches)
        path=directory//'batch.fcad'
        call save_project_document(source,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_tab(w,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(rows=>w%document%scene%catalog(kind)%entries)
            call check_result(ut, ti, check_group, &
                'Batched project reads preserve order and visibility',size(rows)==last.and.rows(last)%patch%valid.and. &
                .not.rows(last-1)%visible.and.w%document%patches%patch_name(kind,last)==names(n).and. &
                all(rows(last)%patch%points==source%scene%catalog(kind)%entries(last)%patch%points))
        end associate
        tab=w%project_tabs%active
        before=w%document%document_revision
        path=directory//'bad-trailer.fcad'
        call save_project_document(source,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        open(newunit=unit,file=path,access='stream',form='unformatted',position='append',action='write')
        write(unit) 'x'
        close(unit)
        call open_project_tab(w,path,error)
        call check_result(ut, ti, check_group, &
            'Late read failure keeps the project and frees the window',len(error)>0.and. &
            w%project_tabs%active==tab.and.w%document%document_revision==before.and.w%window%isEnabled().and. &
            .not.w%project_io_busy.and..not.progress%isVisible())
        call invoke_command(w,home_command)
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, 'Home keeps Messages and hides viewport performance',w%home_active.and. &
            messages%isVisible().and..not.performance%isVisible())
        call invoke_command(w,resume_project_command)
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, &
            'Resume restores performance directly before Messages',.not.w%home_active.and.performance%isVisible().and. &
            performance%x()>w%status%unit_button%x().and.performance%x()+performance%width()<=messages%x())
    end subroutine check_project_loading

    subroutine check_compact_tools(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer :: top,edge
        integer(int64) :: before
        logical :: ok

        before=document_undo_stamp(w%document)
        call w%window%resize(960,740)
        call QApplication_processEvents()
        call QApplication_processEvents()
        top=w%columns%y()
        call invoke_command(w,primitive_command+line_shape)
        associate(t=>w%tool,close_tool=>w%strip%dismiss(exit_construction),scroll=>w%strip%scroll)
            call QApplication_processEvents()
            call QApplication_processEvents()
            ok=close_tool%isVisible().and.scroll%maximum()==0.and.w%columns%y()==top
            if(.not.ok)write(*,*) 'Tool strip width, scroll range and vertical shift:', &
                w%tool_strip%width(),scroll%maximum(),w%columns%y()-top
            edge=close_tool%x()
            ! Exercise overflow even when compact fields fit the platform font.
            call t%bar%setMinimumWidth(1320)
            call QApplication_processEvents()
            call QApplication_processEvents()
            call scroll%setValue(scroll%maximum())
            ok=ok.and.scroll%value()>0.and.close_tool%x()==edge.and.edge+close_tool%width()<=w%tool_strip%width()
            call t%shape%setCurrentIndex(box_shape-1)
            call QApplication_processEvents()
            ok=ok.and.scroll%value()==0.and.t%command==primitive_command+box_shape
            call scroll%setValue(scroll%maximum())
            call invoke_command(w,primitive_command+rectangle_shape)
            call QApplication_processEvents()
            ok=ok.and.scroll%value()==0.and.w%columns%y()==top
            call t%bar%setMinimumWidth(0)
            call close_tool%click()
            call QApplication_processEvents()
            ok=ok.and.w%frame_row%isVisible().and..not.close_tool%isVisible().and.w%columns%y()==top
        end associate
        call check_result(ut, ti, check_group, &
            'Shape changes reset scroll and keep the compact exit in place', &
            ok.and.document_undo_stamp(w%document)==before)
        call w%window%resize(1200,800)
        call QApplication_processEvents()
        call QApplication_processEvents()
    end subroutine check_compact_tools

    subroutine check_inline_grid(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        real(rk) :: initial
        integer(int64) :: before
        integer :: top
        logical :: ok

        initial=w%grid_spacing
        before=document_undo_stamp(w%document)
        top=w%columns%y()
        call invoke_command(w,grid_spacing_command)
        associate(field=>w%widgets%grid_input)
            call QApplication_processEvents()
            ok=field%isVisible().and.w%columns%y()==top
            call field%setText('0')
            call send_key(field,Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Spacing rejects zero without dismissing the inline editor',ok.and.field%isVisible().and.w%grid_spacing==initial)
            call field%setText('1.25')
            call send_key(field,Qt_Key_Return)
            ok=.not.field%isVisible().and.abs(w%grid_spacing-0.125_rk)<tol
            call invoke_command(w,grid_spacing_command)
            call field%setText('20')
            call send_key(field,Qt_Key_Escape)
            call check_result(ut, ti, check_group, &
                'Grid spacing uses display units and Esc preserves prior spacing',ok.and..not.field%isVisible().and. &
                abs(w%grid_spacing-0.125_rk)<tol.and.document_undo_stamp(w%document)==before.and.w%columns%y()==top)
        end associate
        call set_workspace_grid_spacing(w,initial)
    end subroutine check_inline_grid

    subroutine check_quality_controls(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(view_options_t) :: previous_options
        type(QJsonObject) :: settings
        type(quality_settings_t) :: previous
        logical :: render
        type(QJsonObject) :: args,result,workspace
        character(:),allocatable :: error
        integer(int64) :: before
        integer :: top,height
        logical :: ok

        previous=w%viewport_quality
        previous_options=w%options
        render=w%display%render
        w%display%render=.false.
        before=document_undo_stamp(w%document)
        call w%widgets%ribbon_tabs%setCurrentIndex(view_ribbon_tab)
        call QApplication_processEvents()
        top=w%columns%y()
        height=w%columns%height()
        associate(c=>w%widgets%ribbon)
            call c%quality_button%click()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'Viewport settings use the existing row without shifting panels', &
                c%quality_bar%isVisible().and..not.w%frame_row%isVisible().and.w%columns%y()==top.and.w%columns%height()==height)
            call c%spacing%setText('2.25')
            call c%tolerance%setText('0.075')
            call c%antialiasing%setCurrentIndex(3)
            call check_result(ut, ti, check_group, 'Numeric sampling settings apply to the viewport', &
                w%viewport_quality%spacing==2.25_rk.and.w%viewport_quality%tolerance==0.075_rk.and.viewport_sample_count(w)==8)
            call c%adaptive%click()
            call c%render_aa%setCurrentIndex(4)
            w%display%render=.true.
            ok=viewport_sample_count(w)==16
            w%display%render=.false.
            call check_result(ut, ti, check_group, &
                'Model and Render keep independent AA and disabled tolerance', &
                ok.and..not.c%adaptive%isChecked().and..not.c%tolerance%isEnabled().and.viewport_sample_count(w)==8.and. &
                c%tolerance%text()=='0.075')
            call c%spacing%setText('0')
            call check_result(ut, ti, check_group, &
                'Invalid spacing leaves the previous quality intact',w%viewport_quality%spacing==2.25_rk)
            args=QJsonObject()
            result=QJsonObject()
            call args%insert('spacing_px',3.5_rk)
            call args%insert('refinement_mib',128)
            call args%insert('samples_per_pixel',3)
            call set_workspace(w,args,result,error)
            call check_result(ut, ti, check_group, 'Unsupported antialiasing rejects the entire workspace edit', &
                len(error)>0.and.w%viewport_quality%spacing==2.25_rk.and.viewport_sample_count(w)==8)
            call args%insert('samples_per_pixel',64)
            call args%insert('target_fps',0.0_rk)
            call set_workspace(w,args,result,error)
            call check_result(ut, ti, check_group, &
                'Invalid FPS rejects the entire edit',len(error)>0.and.viewport_sample_count(w)==8)
            call args%insert('target_fps',48.0_rk)
            call args%insert('auto_fps',.true.)
            call args%insert('adaptive',.true.)
            call set_workspace(w,args,result,error)
            workspace=result%objectValue('workspace')
            call check_result(ut, ti, check_group, 'Assistant and ribbon share numeric settings',len(error)==0.and. &
                workspace%boolValue('auto_fps').and.c%auto_fps%isChecked().and. &
                w%viewport_quality%refinement_mib==128.and.c%refinement_mib%text()=='128'.and. &
                w%viewport_quality%target_fps==48.0_rk.and.workspace%intValue('samples_per_pixel')==64.and. &
                c%tolerance%isEnabled().and.c%spacing%text()=='3.5'.and.viewport_sample_count(w)==64)
            call workspace%delete()
            call result%delete()
            call args%delete()
            call w%zoom_quality_timer%start(60000)
            w%navigation_scale=2.0_rk
            ok=viewport_sample_count(w)==1
            call w%zoom_quality_timer%stop()
            w%control_dragging=.true.
            call check_result(ut, ti, check_group, &
                'Auto FPS affects only navigation and restores exact editing',ok.and.viewport_sample_count(w)==64)
            w%control_dragging=.false.
            call c%auto_fps%click()
            call check_result(ut, ti, check_group, &
                'Disabling Auto FPS clears feedback',.not.w%viewport_quality%auto_fps.and.w%navigation_scale==1.0_rk)
            w%display%render=render
            call set_viewport_quality(w,previous)
            call w%widgets%ribbon_tabs%setCurrentIndex(project_ribbon_tab)
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'Leaving View restores the working frame without an Undo step', &
                w%frame_row%isVisible().and..not.c%quality_bar%isVisible().and.document_undo_stamp(w%document)==before)
            call invoke_command(w,interaction_options_command)
            call QApplication_processEvents()
            call c%option_input(2)%setText('1.25')
            call c%option_input(4)%setText('55')
            call check_result(ut, ti, check_group, 'Navigation options share the contextual row',c%options_bar%isVisible().and. &
                w%options%value(opt_zoom)==1.25_rk.and.w%options%value(opt_minimum)==55.and. &
                w%columns%y()==top.and.w%columns%height()==height)
            call c%option_input(2)%setText('0')
            call check_result(ut, ti, check_group, &
                'Invalid zoom retains the last valid value',w%options%value(opt_zoom)==1.25_rk.and. &
                c%options_bar%boolProperty('invalidInput'))
            call invoke_command(w,snap_options_command)
            call c%option_input(1)%setText('7.5')
            call c%option_input(2)%setText('0.025')
            call check_result(ut, ti, check_group, &
                'Snap settings edit both transform increments',w%options%value(opt_rotate)==7.5_rk.and. &
                w%options%value(opt_scale)==0.025_rk.and..not.c%option_input(4)%isVisible())
            call invoke_command(w,appearance_options_command)
            call c%option_input(3)%setText('35')
            call c%options_group%setCurrentIndex(4)
            call c%option_input(1)%setText('#A0C0D0')
            call check_result(ut, ti, check_group, &
                'Edge controls change independently',w%options%value(opt_edge_alpha)==35.and. &
                w%options%value(opt_mesh_color)==int(z'A0C0D0'))
            call c%option_input(1)%setText('auto')
            args=QJsonObject()
            result=QJsonObject()
            settings=QJsonObject()
            call settings%insert('background_top','#112233')
            call settings%insert('grid_divisions',0)
            call args%insert('view_options',settings)
            call set_workspace(w,args,result,error)
            call check_result(ut, ti, check_group, &
                'Invalid viewport edits are atomic',len(error)>0.and.w%options%value(opt_top)==previous_options%value(opt_top))
            call settings%insert('grid_divisions',9)
            call settings%insert('direct_nurbs',1)
            call args%insert('view_options',settings)
            call settings%delete()
            call set_workspace(w,args,result,error)
            workspace=result%objectValue('workspace')
            settings=workspace%objectValue('view_options')
            call check_result(ut, ti, check_group, 'Assistant returns the active viewport style',len(error)==0.and. &
                settings%stringValue('background_top')=='#112233'.and.settings%stringValue('mesh_color')=='auto'.and. &
                w%options%value(opt_grid_count)==9.and.document_undo_stamp(w%document)==before.and. &
                settings%intValue('direct_nurbs')==1.and.w%options%nurbs())
            call settings%delete()
            call workspace%delete()
            call result%delete()
            call args%delete()
            call c%options_group%setCurrentIndex(c%options_group%count()-1)
            ok=c%direct_nurbs%isVisible().and.c%direct_nurbs%isChecked()
            call c%direct_nurbs%click()
            ok=ok.and..not.w%options%nurbs()
            call c%options_group%setCurrentIndex(c%options_group%count()-2)
            call c%axis_labels%click()
            call check_result(ut, ti, check_group, &
                'Direct NURBS and axes labels toggle independently of the model',ok.and.c%axis_labels%isVisible().and. &
                w%options%value(opt_labels)==0.and.document_undo_stamp(w%document)==before)
            call set_view_options(w,previous_options)
            call w%widgets%ribbon_tabs%setCurrentIndex(view_ribbon_tab)
            call c%quality_button%click()
            call invoke_command(w,canvas_command)
            call invoke_command(w,frame_choice_command)
            call QApplication_processEvents()
            associate(selector=>w%widgets%viewport_frame)
                ok=.not.w%canvas_only.and.selector%isVisible().and..not.c%quality_bar%isVisible()
                call selector%setCurrentIndex(0)
                ok=ok.and.w%document%frames%active==0.and.selector%currentText()=='World'
                call selector%setCurrentIndex(1)
                call check_result(ut, ti, check_group, &
                    'Frame command restores the hidden selector from canvas mode', &
                    ok.and.w%document%frames%active==1.and.selector%currentText()=='Tilted')
            end associate
            call w%widgets%ribbon_tabs%setCurrentIndex(project_ribbon_tab)
        end associate
    end subroutine check_quality_controls

    subroutine check_camera_controls(ut, ti, w, directory)
        use forcad_studio_viewport, only: viewport, bind_viewport
        use forcad_studio_progressive, only: output_active,output_state,save_output,start_output,stop_output
        use qt, only: QTemporaryDir
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        type(viewport) :: view
        type(render_settings) :: ongoing
        type(QTemporaryDir) :: sequence
        character(:),allocatable :: error
        type(camera_t) :: fitted,expected,played
        logical :: ready,valid
        type(QToolButton) :: button
        integer(int64) :: stamp
        integer :: top,attempt
        logical :: render
        stamp=document_undo_stamp(w%document)
        call w%widgets%ribbon_tabs%setCurrentIndex(view_ribbon_tab)
        call w%window%resize(800,620)
        call QApplication_processEvents()
        top=w%columns%y()
        call w%command_ribbon%findChild('studioLensButton',button)
        call button%click()
        call QApplication_processEvents()
        associate(c=>w%widgets%ribbon)
            call check_result(ut, ti, check_group, 'Compact camera controls open in orthographic mode', &
                c%lens_bar%isVisible().and.w%columns%y()==top.and.c%projection%currentText()=='Orthographic'.and. &
                .not.c%lens_field(1)%isEnabled().and.c%lens_field(3)%x()+c%lens_field(3)%width()<=c%lens_bar%width())
            call c%projection%setCurrentText('Perspective')
            call c%lens_field(1)%setText('36')
            call send_key(c%lens_field(1),Qt_Key_Return)
            call c%lens_field(3)%setText('90')
            call send_key(c%lens_field(3),Qt_Key_Return)
            call check_result(ut, ti, check_group, 'A 90 degree horizontal field of view updates the focal length', &
                w%lens%perspective.and.abs(w%lens%focal-18)<tol.and.c%lens_field(2)%text()=='18')
            call c%lens_field(3)%setText('180')
            call send_key(c%lens_field(3),Qt_Key_Return)
            call check_result(ut, ti, check_group, 'Invalid camera angles restore the last valid lens', &
                abs(w%lens%focal-18)<tol.and.c%lens_field(3)%text()=='90')
            call c%lens_page%setCurrentText('Target')
            call c%lens_field(1)%setText('12')
            call send_key(c%lens_field(1),Qt_Key_Return)
            call check_result(ut, ti, check_group, 'Tilted camera target input uses world coordinates', &
                c%lens_unit%isVisible().and.c%lens_label(1)%text()=='X'.and.abs(w%lens%target(1)-12)<tol)
            call invoke_command(w,fit_scene_command)
            ready=prepare_camera(w,fitted)
            call check_result(ut, ti, check_group, &
                'Fit all restores the target and preserves the perspective lens',ready.and.fitted%distance>0.and. &
                norm2(fitted%center-w%document%scene%center)<tol.and.abs(w%lens%focal-18)<tol)
            call c%projection%setCurrentText('Orthographic')
            render=w%display%render
            w%display%render=.true.
            call c%lens_page%setCurrentText('Output')
            call c%lens_field(1)%setText('1')
            call send_key(c%lens_field(1),Qt_Key_Return)
            call c%lens_field(2)%setText('0')
            call send_key(c%lens_field(2),Qt_Key_Return)
            call c%lens_field(3)%setText('0')
            call send_key(c%lens_field(3),Qt_Key_Return)
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Compact output settings reject invalid scale',w%output_settings%samples==1.and. &
                w%output_settings%bounces==0.and.w%output_settings%scale==1.and. &
                c%trace_button%x()+c%trace_button%width()<=c%lens_bar%width())
            ! A background refinement can queue another paint after the first
            ! frame. Starting the trace before that paint invalidates the job.
            call bind_viewport(view, w)
            do attempt = 1, 2000
                call QApplication_processEvents()
                if (view%settled()) exit
                call QThread_msleep(5)
            end do
            if (.not. view%settled()) then
                call fail_case(ut, ti, check_group, 'Camera did not settle before tracing')
                w%display%render = render
                return
            end if
            call c%trace_button%click()
            do attempt=1,2000
                call QApplication_processEvents()
                if(.not.output_active(w).or.output_state(w)=='finished')exit
                call QThread_msleep(5)
            end do
            ready=output_state(w)=='finished'
            if(ready)ready=save_output(w,directory//'still.png',128)
            if(ready)ready=save_output(w,directory//'still.hdr',linear=.true.)
            call check_result(ut, ti, check_group, &
                'Trace produces a still without editing the model',ready.and.document_undo_stamp(w%document)==stamp)
            call w%surface%update_display()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Display changes retain the accumulated linear output',output_state(w)=='finished')
            call w%surface%update()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'A scene repaint discards stale output',.not.output_active(w))
            ! Cancel during active work, not only while waiting for the
            ! preparation timer. The reusable index must be returned intact.
            ongoing=w%output_settings
            ongoing%samples=4096
            call start_output(w,ongoing,error)
            do attempt=1,2000
                call QApplication_processEvents()
                if(output_state(w)/='preparing')exit
                call QThread_msleep(5)
            end do
            ready=output_state(w)=='sampling'
            !$ if(ready)ready=associated(w%display_cache%lights%output%sampler%work)
            call check_result(ut, ti, check_group, 'A long trace samples independently of GUI events',ready)
            call stop_output(w,redraw=.false.)
            if(ready)ready=allocated(w%display_cache%lights%shadows)
            if(ready)ready=w%display_cache%lights%shadows%index%count()>0
            call check_result(ut, ti, check_group, &
                'Cancellation rejoins sampling and preserves the world index',ready.and..not.output_active(w).and. &
                .not.w%output_timer%isActive().and.document_undo_stamp(w%document)==stamp)
            w%output_settings%samples=1
            call c%trace_button%click()
            ready=output_active(w)
            call c%trace_button%click()
            call check_result(ut, ti, check_group, &
                'Stop releases a pending render and its timer',ready.and..not.output_active(w).and..not.w%output_timer%isActive())
            call c%trace_button%click()
            call QThread_msleep(280)
            call w%status%refreshProgress()
            ready=w%status%cancel_progress%isVisible().and.w%status%activeProgress()==progress_trace
            call w%status%cancel_progress%click()
            call check_result(ut, ti, check_group, &
                'The status bar stops the active trace without an edit',ready.and..not.output_active(w).and. &
                .not.w%output_timer%isActive().and.document_undo_stamp(w%document)==stamp.and. &
                w%status%activeProgress()/=progress_trace)
            call c%lens_page%setCurrentText('Timing')
            call c%lens_field(1)%setText('1001')
            call send_key(c%lens_field(1),Qt_Key_Return)
            call c%lens_field(2)%setText('0')
            call send_key(c%lens_field(2),Qt_Key_Return)
            call c%lens_page%setCurrentText('Axis')
            call c%lens_field(1)%setText('2')
            call send_key(c%lens_field(1),Qt_Key_Return)
            call c%lens_page%setCurrentText('Pivot')
            call c%lens_field(2)%setText('5')
            call send_key(c%lens_field(2),Qt_Key_Return)
            call c%lens_page%setCurrentText('Shift')
            call c%lens_field(3)%setText('7')
            call send_key(c%lens_field(3),Qt_Key_Return)
            call c%lens_page%setCurrentText('Orbit')
            call c%lens_field(2)%setText('30000')
            call send_key(c%lens_field(2),Qt_Key_Return)
            call c%lens_field(3)%setText('-45')
            call send_key(c%lens_field(3),Qt_Key_Return)
            call QApplication_processEvents()
            ready=prepare_camera(w,fitted)
            call w%orbit%camera_at(fitted,1,expected,valid)
            call c%orbit_play%click()
            ready=ready.and.valid.and.w%playhead>=0
            w%playhead=1
            valid=prepare_camera(w,played)
            call check_result(ut, ti, check_group, &
                'Playback matches Render for fractional rate, endpoint, axis, pivot and shift',ready.and.valid.and. &
                w%orbit%numerator==30000.and.w%orbit%denominator==1001.and..not.w%orbit%include_endpoint.and. &
                w%orbit%axis(1)==2.and.w%orbit%pivot(2)==5.and.w%orbit%translation(3)==7.and. &
                maxval(abs(expected%basis-played%basis))<tol.and.norm2(expected%center-played%center)<tol.and. &
                abs(w%orbit%rotation+acos(-1.0_rk)/4)<1.0e-12_rk.and. &
                c%trace_button%x()+c%trace_button%width()<=c%lens_bar%width().and.document_undo_stamp(w%document)==stamp)
            call c%orbit_play%click()
            sequence=QTemporaryDir()
            call start_output(w,w%output_settings,error,w%orbit,sequence%path())
            call c%trace_pause%click()
            call invoke_command(w,control_net_layer_command)
            call QApplication_processEvents()
            call invoke_command(w,control_net_layer_command)
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Toggling the control net keeps orbit output paused with its timer stopped',len(error)==0.and.output_state(w)=='paused'.and. &
                w%playhead==-1.and..not.w%output_timer%isActive())
            call c%trace_pause%click()
            ready=w%output_timer%isActive()
            call stop_output(w)
            call check_result(ut, ti, check_group, &
                'Resume and stop restore the orbit controls',ready.and..not.output_active(w).and. &
                c%trace_button%text()=='Export'.and.document_undo_stamp(w%document)==stamp)
            call check_frame_publication(ut,ti,sequence%path())
            call sequence%delete()
            w%display%render=render
            call c%lens_page%setCurrentIndex(0)
            call c%quality_button%click()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'Quality replaces the camera strip without a document edit', &
                .not.w%lens%perspective.and..not.c%lens_bar%isVisible().and.c%quality_bar%isVisible().and. &
                document_undo_stamp(w%document)==stamp)
            call c%quality_button%click()
        end associate
    end subroutine check_camera_controls

    subroutine check_frame_publication(ut,ti,directory)
        use, intrinsic :: iso_fortran_env, only: real32
        use forcad_render, only: renderer, image
        use forcad_studio_frame_output, only: frame_queue, commit_frame
        use, intrinsic :: iso_c_binding, only: c_int
        use forcad_studio_platform_files, only: current_directory, open_directory, remove_child
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(renderer) :: session
        type(image) :: previous
        type(frame_queue) :: queue
        real(real32),allocatable :: filtered(:,:,:)
        character(:),allocatable :: folder,base
        character(24) :: line
        integer :: unit,stat,attempt
        logical :: ready,saved,raw,spatial,record

        ! A complete, uniform 2 x 2 frame isolates the real Qt worker, filter
        ! and filesystem transaction from sampling and viewport timing.
        folder=directory
        queue%destination=open_directory(current_directory,folder)
        call session%image%initialize(render_settings(samples=1,guides=.true.),2,2,1048576_int64,ready)
        if(.not.ready.or.queue%destination<0)then
            call fail_case(ut,ti,check_group,'Prepare a guided frame and a private destination')
            return
        end if
        session%image%rgb=0.25_real32
        session%image%passes=1
        session%image%finished=.true.
        base=folder//'/frame-0000000000'
        do attempt=1,2
            call queue%submit(session%image,session%camera,previous,session%base,folder,.true.,1,ready)
            if(ready)call queue%collect(session%image,filtered,ready)
            saved=.false.
            if(attempt==1)then
                open(newunit=unit,file=base//'.csv',status='new',action='write')
                write(unit,'(a)')'prior record'
                close(unit)
            end if
            if(ready)call commit_frame(session,queue,saved)
            inquire(file=base//'.hdr',exist=raw)
            inquire(file=base//'-filtered.hdr',exist=spatial)
            inquire(file=base//'.csv',exist=record)
            if(attempt==1)then
                open(newunit=unit,file=base//'.csv',status='old',action='read')
                read(unit,'(a)',iostat=stat)line
                close(unit)
                call check_result(ut,ti,check_group,'A late record collision preserves the prior file and rolls back both HDRs', &
                    ready.and..not.saved.and..not.raw.and..not.spatial.and.record.and.stat==0.and.line=='prior record')
                ! Release the read handle before removing the collision on Windows.
                if(.not.require_result(ut,ti,check_group,'Remove the conflicting record before retrying', &
                    remove_child(current_directory,base//'.csv',0_c_int)==0))return
            else
                ! Starting the next worker must not change the mode of the displayed frame.
                if(allocated(filtered))deallocate(filtered)
                if(ready)call queue%submit(session%image,session%camera,previous,session%base,folder,.true.,1,ready)
                call check_result(ut,ti,check_group,'Retry publishes a spatial first frame until the next image arrives', &
                    ready.and.saved.and.raw.and.spatial.and.record.and.queue%applied_filter=='spatial')
                if(ready)call queue%collect(session%image,filtered,ready)
            end if
        end do
    end subroutine check_frame_publication

end module test_studio_workspace_widgets
