module test_studio_model_widgets
    use test_studio_checks, only: check_result, require_result
    use forcad_studio_commands, only: undo_patch_command, deform_command, primitive_command, extract_patch_command, &
        extract_section_command, mirror_command, linear_pattern_command, circular_pattern_command, fillet_command, &
        chamfer_command, project_rename_command, model_ribbon_tab, measure_geometry_command, apply_interval_command, &
        mesh_sizing_command, toggle_patch_inspection_command, mesh_ribbon_tab, show_knots_command, &
        domain_probe_command, domain_split_command, edit_interval_axis_base, insert_knot_command, &
        remove_knot_command, split_patch_command, refine_command, elevate_degree_command, reduce_degree_command
    use forcad_studio_state, only: studio_t
    use qt, only: QWidget, QToolButton, QLabel, QTimer_singleShot, qt_string, QApplication_processEvents, &
        QEvent_MouseButtonPress, QEvent_MouseMove, QEvent_MouseButtonRelease, Qt_LeftButton, Qt_NoButton, &
        Qt_Key_Return, Qt_Key_Escape, QJsonObject, QPoint, QPushButton, QEvent_MouseButtonDblClick, QTabBar, QRect, &
        QSize, QObject
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_patch, only: single_patch_controls
    use forcad_studio_ui, only: invoke_command, rebuild_project_tree, apply_workspace_selection, &
        set_panel_visibility, set_workspace_material
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_viewport_camera, only: frame_workspace_scene, workspace_view_hit, prepare_camera, &
        set_viewport_orientation, clear_fit_bounds, fit_around_panels
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_studio_canvas_create, only: finish_canvas_construction, construction_click, construction_move, &
        construction_release
    use forcad_studio_units, only: unit_mm, unit_cm
    use forcad_studio_operations, only: execute_operation
    use forcad_render, only: camera_t => camera
    use forcad_core, only: rk, frame_t => frame
    use forcad_studio_core_primitives, only: circle_shape
    use forcad_studio_scene, only: get_studio_material
    use forcad_studio_viewport_deform, only: press_lattice, drag_lattice, finish_lattice_drag, cancel_lattice_drag
    use forcad_studio_selection, only: selection_patch, selection_control, selection_target_t, selection_replace
    use forcad_studio_canvas_input, only: clear_viewport_hover
    use forcad_studio_canvas_controls, only: display_control_fields
    use forcad_studio_knot_interaction, only: domain_knot_anchor
    use forcad_studio_tool_style, only: exit_control
    use forcad_studio_multipatch_refine, only: edit_document_knots
    use test_studio_widget_fixtures, only: send_key, select_patch, send_mouse, add_corner_profile, read_measurement
    implicit none(type, external)
    private

    public :: check_inline_rename, ribbon_copies, measure_and_isolate, check_compact_workspace, exact_patch_inputs, &
        patch_refinement, ruler_sections, lattice_drags, circle_weight, pattern_copies, profile_corners

    character(*), parameter :: check_group = 'studio_model_widgets'
    real(rk), parameter :: tol = 1.0e-8_rk

contains

    subroutine check_inline_rename(ut, ti, w, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer, intent(in) :: box
        character(:),allocatable :: original
        integer(int64) :: before
        logical :: ok

        call select_patch(w, box,3)
        original=w%document%patches%patch_name(3,box)
        before=document_undo_stamp(w%document)
        associate(view=>w%widgets%project_browser)
            call view%search%setText(original)
            call invoke_command(w,project_rename_command)
            ok=view%rename%isVisible().and.view%rename%text()==original.and..not.view%search%isVisible()
            call view%rename%setText(' ')
            call send_key(view%rename,Qt_Key_Return)
            ok=ok.and.view%rename%isVisible().and.document_undo_stamp(w%document)==before
            call send_key(view%rename,Qt_Key_Escape)
            ok=ok.and.view%search%isVisible().and.view%search%text()==original
            call invoke_command(w,project_rename_command)
            call view%rename%setText('Outdated')
            call rebuild_project_tree(w)
            call send_key(view%rename,Qt_Key_Return)
            call check_result(ut, ti, check_group, 'Inline rename rejects empty or stale edits and retains filters', &
                ok.and.view%search%isVisible().and.view%search%text()==original.and.document_undo_stamp(w%document)==before)
            call invoke_command(w,project_rename_command)
            call view%rename%setText(original//' edited')
            call send_key(view%rename,Qt_Key_Return)
            ok=view%search%isVisible().and.view%search%text()==original.and. &
                w%document%patches%patch_name(3,box)==original//' edited'
            if(document_undo_stamp(w%document)/=before)call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Renaming a filtered Scene row takes one Undo',ok.and.document_undo_stamp(w%document)==before.and. &
                w%document%patches%patch_name(3,box)==original)
            call view%search%clear()
        end associate
    end subroutine check_inline_rename

    subroutine ribbon_copies(ut, ti, w, f, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        type(QToolButton) :: duplicate,offset
        type(single_patch_controls) :: source,placed
        real(rk),parameter :: dz=3.012345678901_rk
        real(rk) :: delta(3)
        integer :: panel_top
        integer :: copy,rgb(3),opacity,metallic,roughness
        character(:),allocatable :: problem
        integer(int64) :: before
        logical :: ok

        call w%widgets%ribbon_tabs%setCurrentIndex(model_ribbon_tab)
        call w%command_ribbon%findChild('studioModelDuplicateButton',duplicate)
        call w%command_ribbon%findChild('studioCopyPatchButton',offset)
        call select_patch(w, box,3)
        call set_workspace_material(w,ok,problem,[10,20,30],140,metallic=100,roughness=28)
        before=document_undo_stamp(w%document)
        call duplicate%click()
        copy=w%document%patches%active_id(3)
        call get_studio_material(w%document%scene,3,copy,rgb,opacity,metallic,roughness)
        ok=copy/=box.and.all(rgb==[10,20,30]).and.opacity==140.and.metallic==100.and.roughness==28
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Duplicate preserves the source appearance in one edit',ok.and.document_undo_stamp(w%document)==before)
        call select_patch(w, box,3)
        if (.not. require_result(ut, ti, check_group, 'Find offset copy for the selected box', &
            offset%isEnabled())) return
        call w%window%resize(800,620)
        call QApplication_processEvents()
        panel_top=w%columns%y()
        call offset%click()
        call QApplication_processEvents()
        associate(t=>w%copy_tool)
            ok=t%active.and.t%bar%isVisible().and.t%kind==3.and.t%source%currentText()==w%document%patches%patch_name(3,box)
            ok=ok.and.w%columns%y()==panel_top.and.t%bar%height()<=w%tool_strip%height()
            call t%name%setText(' ')
            ok=ok.and..not.t%copy%isEnabled()
            call t%name%setText(t%source%currentText())
            call t%copy%click()
            ok=ok.and.t%active.and.document_undo_stamp(w%document)==before
            call send_key(t%name,Qt_Key_Escape)
            call check_result(ut, ti, check_group, 'Compact offset copy rejects invalid names without editing', &
                ok.and..not.t%active.and.document_undo_stamp(w%document)==before)
            call offset%click()
            call w%document%patches%read_controls(3,source,box)
            call t%name%setText('Offset box')
            call t%offset(3)%setValue(dz)
            call send_key(t%name,Qt_Key_Return)
            copy=w%document%patches%active_id(3)
            call w%document%patches%read_controls(3,placed,copy)
            delta=f%vector_to_local(placed%points(:,1)-source%points(:,1))
            call check_result(ut, ti, check_group, 'Enter copies along tilted Z at full display precision', &
                .not.t%active.and.w%document%patches%patch_name(3,copy)=='Offset box'.and. &
                norm2(delta-[0.0_rk,0.0_rk,dz/10])<1.0e-12_rk)
        end associate
        call w%window%resize(1200,800)
        call QApplication_processEvents()
        call get_studio_material(w%document%scene,3,copy,rgb,opacity,metallic,roughness)
        ok=copy/=box.and.all(rgb==[10,20,30]).and.opacity==140.and.metallic==100.and.roughness==28
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Offset copy preserves the source appearance in one edit',ok.and.document_undo_stamp(w%document)==before)
        call invoke_command(w,undo_patch_command)
    end subroutine ribbon_copies

    subroutine measure_and_isolate(ut, ti, w, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer, intent(in) :: box
        type(qt_string),target :: result
        type(QToolButton) :: patch_pick,group_pick
        integer(int64) :: before
        logical :: ok

        call select_patch(w, box,3)
        before=document_undo_stamp(w%document)
        call QTimer_singleShot(0,read_measurement,result)
        call invoke_command(w,measure_geometry_command)
        call w%window%activateWindow()
        call QApplication_processEvents()
        ok=w%annotation%matches(w%document,[selection_target_t(selection_patch,box,3)])
        if(ok)ok=index(w%annotation%text,'Volume')>0.and.index(w%annotation%text,'mm³')>0
        call check_result(ut, ti, check_group, 'Measure pins the requested volume to the selected box',ok)
        w%document%display_unit=unit_cm
        ok=.not.w%annotation%matches(w%document,[selection_target_t(selection_patch,box,3)])
        w%document%display_unit=unit_mm
        ok=ok.and..not.w%annotation%matches(w%document,[selection_target_t(selection_patch,box+1,3)])
        call check_result(ut, ti, check_group, 'Measurement labels respect the current units and selection',ok)
        call w%widgets%project_browser%isolate%click()
        ok=w%isolation%count()==1.and.w%widgets%project_browser%isolate%isChecked()
        call w%widgets%project_browser%isolate%click()
        ok=ok.and.w%isolation%count()==0.and..not.w%widgets%project_browser%isolate%isChecked()
        call check_result(ut, ti, check_group, &
            'Scene isolation toggles in place without recording edits',ok.and.before==document_undo_stamp(w%document))
        call w%command_ribbon%findChild('studioPickPatchControlsButton',patch_pick)
        call w%command_ribbon%findChild('studioPickSharedControlsButton',group_pick)
        ok=.not.w%layers(4)
        call patch_pick%click()
        ok=ok.and.w%layers(4).and.group_pick%isChecked()
        call group_pick%click()
        ok=ok.and..not.w%layers(4).and..not.patch_pick%isChecked()
        call check_result(ut, ti, check_group, &
            'Patch and Multipatch share a temporary point picking mode',ok.and.before==document_undo_stamp(w%document))
    end subroutine measure_and_isolate

    subroutine check_ribbon_width(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(QWidget) :: strip,page
        type(QSize) :: hint
        integer :: tab
        logical :: fits

        fits=.true.
        do tab=0,w%widgets%ribbon_tabs%count()-1
            call w%widgets%ribbon_tabs%setCurrentIndex(tab)
            call QApplication_processEvents()
            call QApplication_processEvents()
            strip=w%widgets%ribbon_tabs%widget(tab)
            call strip%findChild('studioRibbonPage',page)
            hint=page%minimumSizeHint()
            if(hint%width>w%command_ribbon%width())then
                write(*,*) 'Ribbon tab, minimum and available widths:',tab,hint%width,w%command_ribbon%width()
                fits=.false.
            end if
        end do
        call check_result(ut, ti, check_group, 'All ribbon pages fit at compact desktop width',fits)
    end subroutine check_ribbon_width

    subroutine check_compact_workspace(ut, ti, w, f, box, lo, hi)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        real(rk), intent(in) :: lo(3), hi(3)
        integer(int64) :: frame
        type(QPoint) :: origin
        type(QPushButton) :: dismiss
        type(QTabBar) :: tabs
        type(QLabel) :: performance,caption
        type(QToolButton) :: parameters,measure
        type(QObject) :: group
        type(QWidget) :: quick,control
        type(QRect) :: last_tab
        real(rk) :: initial(3),bounds(4)
        type(camera_t) :: camera
        logical :: ok
        integer :: scene_width,mode_x,panel_top

        call w%window%resize(1180,740)
        call check_ribbon_width(ut, ti, w)
        call w%widgets%ribbon_tabs%setCurrentIndex(model_ribbon_tab)
        call select_patch(w, box,3)
        call set_panel_visibility(w,5,.false.)
        call set_panel_visibility(w,6,.false.)
        call set_panel_visibility(w,8,.false.)
        call QApplication_processEvents()
        call w%command_ribbon%findChild('studioQualitySpacing',control)
        ok=control%isNull()
        call w%command_ribbon%findChild('studioVolumeMeshLayer',control)
        ok=ok.and.control%isNull()
        call w%tool_strip%findChild('studioQualitySpacing',control)
        ok=ok.and..not.control%isNull()
        call w%tool_strip%findChild('studioVolumeMeshLayer',control)
        call check_result(ut, ti, check_group, &
            'Quality and cell layer inputs belong only to the tool row',ok.and..not.control%isNull())
        call w%command_ribbon%findChild('studioDesignParametersButton',parameters)
        call w%command_ribbon%findChild('studioMeasureButton',measure)
        group=parameters%parent()
        call group%findChild('ribbonCaption',caption)
        call check_result(ut, ti, check_group, &
            'Design has a full-size Parameters tile',caption%text()=='Design'.and.parameters%text()=='Parameters'.and. &
            .not.parameters%boolProperty('ribbonStacked').and.parameters%width()>=parameters%textWidth('Parameters'))
        group=measure%parent()
        call group%findChild('ribbonCaption',caption)
        origin=measure%mapTo(w%command_ribbon,QPoint(0,0))
        call check_result(ut, ti, check_group, &
            'Analysis keeps Measure in view at compact width',caption%text()=='Analysis'.and.measure%isVisible().and. &
            origin%x+measure%width()<=w%command_ribbon%width())
        call fit_around_panels(w)
        if (.not. require_result(ut, ti, check_group, 'Find camera to inspect box', &
            prepare_camera(w,camera))) return
        initial=camera%project(f%point_to_world((lo+hi)/2))
        call send_mouse(w%surface, QEvent_MouseButtonDblClick,initial(:2),Qt_LeftButton,Qt_LeftButton)
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, &
            'Double-clicking the tilted volume opens its Inspector',w%panels(8)%isVisible().and.w%live_scene%variant==box)
        call check_result(ut, ti, check_group, &
            'Inspector shows probe inputs for the selected volume',w%inspector%sections(1)%isVisible().and.w%probe_w%isVisible())
        call QApplication_processEvents()
        call w%probe_u%setValue(0.625_rk)
        call check_result(ut, ti, check_group, &
            'Moving a probe refreshes only the overlay', &
            abs(w%u-0.625_rk)<tol.and..not.w%surface%boolProperty('studioSceneNeedsPaint'))
        w%canvas_gesture%viewport_shared_hover=1
        call clear_viewport_hover(w)
        call check_result(ut, ti, check_group, 'Clearing a shared control hover preserves the shaded frame', &
            w%canvas_gesture%viewport_shared_hover==0.and..not.w%surface%boolProperty('studioSceneNeedsPaint'))
        frame=w%last_frame
        w%canvas_gesture%viewport_hover=[3,box,1,1]
        call clear_viewport_hover(w)
        ok=all(w%canvas_gesture%viewport_hover==0).and..not.w%surface%boolProperty('studioSceneNeedsPaint')
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, &
            'Clearing a depth-tested hover restores the same shaded frame',ok.and.w%last_frame==frame)
        ok=.not.w%inspector%derivative_label%isVisible().and.index(w%probe_label%text(),'Patch')==0
        call w%inspector%derivative_toggle%click()
        call check_result(ut, ti, check_group, &
            'Probe shows one point and expands derivatives on demand',ok.and. &
            w%inspector%derivative_label%isVisible().and.index(w%inspector%derivative_label%text(),'∂P/∂w')>0)
        call w%inspector%derivative_toggle%click()
        call w%widgets%interval_lower%setText('2')
        call w%widgets%interval_upper%setText('6')
        call invoke_command(w,apply_interval_command)
        ok=index(w%probe_label%text(),'Patch')>0.and.w%live_probe%parameters(w%knot_axis)>=2
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Undo restores the unit interval after a mapped probe', &
            ok.and.index(w%probe_label%text(),'Patch')==0.and..not.w%inspector%derivative_label%isVisible())
        call invoke_command(w,mesh_sizing_command)
        call QApplication_processEvents()
        if (.not. require_result(ut, ti, check_group, 'Find live mesh toolbar', &
            w%mesh_tool%bar%isVisible())) return
        origin=w%mesh_tool%bar%mapTo(w%surface,QPoint(0,0))
        ok=w%mesh_tool%bar%width()>w%viewport_aperture%width().and.w%mesh_tool%idle%isActive()
        ok=ok.and..not.workspace_view_hit(w,real(origin%x+20,rk),real(origin%y+10,rk))
        call check_result(ut, ti, check_group, 'Compact mesh controls span the workspace and block picking',ok)
        mode_x=w%mesh_tool%physical%x()
        call w%mesh_tool%physical%click()
        call QApplication_processEvents()
        ok=w%mesh_tool%size%isVisible().and..not.w%mesh_tool%counts(1)%isVisible()
        ok=ok.and.w%mesh_tool%physical%x()==mode_x.and.w%mesh_tool%physical%isChecked()
        call w%mesh_tool%by_cells%click()
        call QApplication_processEvents()
        ok=ok.and..not.w%mesh_tool%size%isVisible().and.w%mesh_tool%counts(1)%isVisible()
        call check_result(ut, ti, check_group, &
            'Switching mesh sizing keeps the mode control in place',ok.and.w%mesh_tool%physical%x()==mode_x)
        call fit_around_panels(w)
        initial=[w%zoom,w%pan_x,w%pan_y]
        scene_width=w%left_column%width()
        call invoke_command(w,toggle_patch_inspection_command)
        call QApplication_processEvents()
        call QApplication_processEvents()
        bounds=clear_fit_bounds(w)
        ok=prepare_camera(w,camera)
        ok=ok.and.w%panels(5)%isVisible().and.w%panels(6)%isVisible().and..not.w%panels(8)%isVisible()
        ok=ok.and.w%left_column%width()==scene_width.and.w%viewport_aperture%width()>450
        ok=ok.and.norm2(camera%screen-0.5_rk*(bounds(:2)+bounds(3:)))<1.0_rk
        call check_result(ut, ti, check_group, 'Parameter tools keep the model centered and preserve Scene width',ok)
        call invoke_command(w,toggle_patch_inspection_command)
        call QApplication_processEvents()
        call QApplication_processEvents()
        ok=w%panels(8)%isVisible().and.w%panel_actions(8)%isChecked().and..not.w%panels(5)%isVisible()
        ok=ok.and.norm2(initial-[w%zoom,w%pan_x,w%pan_y])<tol
        call check_result(ut, ti, check_group, 'Closing parameter tools restores the Inspector and camera',ok)
        call w%tool_strip%findChild('studioMeshSizingClose',dismiss)
        call dismiss%click()
        call w%widgets%ribbon_tabs%setCurrentIndex(mesh_ribbon_tab)
        call QApplication_processEvents()
        ok=w%frame_row%isVisible().and.w%widgets%canvas_mesh%panel%isVisible()
        panel_top=w%columns%y()
        call invoke_command(w,mesh_sizing_command)
        call QApplication_processEvents()
        ok=ok.and.w%mesh_tool%bar%isVisible().and..not.w%widgets%canvas_mesh%panel%isVisible()
        ok=ok.and.panel_top==w%columns%y()
        call dismiss%click()
        call QApplication_processEvents()
        ok=ok.and.w%widgets%canvas_mesh%panel%isVisible().and.panel_top==w%columns%y()
        call w%widgets%ribbon_tabs%setCurrentIndex(model_ribbon_tab)
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, &
            'Mesh sections only use the idle Mesh row without moving Scene',ok.and..not.w%widgets%canvas_mesh%panel%isVisible())
        call check_knot_position(ut, ti, w, box)
        call set_panel_visibility(w,1,.true.)
        call set_panel_visibility(w,8,.true.)
        call fit_around_panels(w)
        call w%window%resize(640,620)
        call QApplication_processEvents()
        call QApplication_processEvents()
        bounds=clear_fit_bounds(w)
        ok=prepare_camera(w,camera)
        ok=ok.and.norm2(camera%screen-0.5_rk*(bounds(:2)+bounds(3:)))<1.0_rk
        ok=ok.and.w%window%width()==640.and.w%viewport_aperture%width()>=230
        ok=ok.and.w%panels(8)%isVisible().and..not.w%panels(1)%isVisible()
        call check_result(ut, ti, check_group, &
            'Half-screen workspace makes room for the Inspector',ok.and.w%widgets%ribbon_tabs%tabText(model_ribbon_tab)=='')
        call check_result(ut, ti, check_group, 'The viewport controls fit on one row beside the Inspector', &
            w%viewport_controls%width()<=w%viewport_aperture%width().and. &
            w%widgets%viewport_pick%y()==w%widgets%viewport_visibility%y().and. &
            w%widgets%viewport_visibility%isVisible().and.w%viewport_controls%height()<=36.and. &
            w%widgets%viewport_switch(3)%isVisible().and.w%widgets%viewport_switch(3)%y()==w%widgets%viewport_pick%y())
        call w%window%findChild('studioViewportPerformance',performance)
        call w%status%setPerformance(65,15.4_c_double,123.5_c_double)
        call check_result(ut, ti, check_group, &
            'The narrowest window keeps all three viewport metrics',performance%isVisible().and. &
            performance%text()=='65 fps · 15.4 ms · 123.5 MiB'.and. &
            performance%textWidth(performance%text())+13<=performance%width().and. &
            performance%x()+performance%width()<=w%status%widget%width())
        call w%widgets%ribbon_tabs%findChild('qt_tabwidget_tabbar',tabs)
        call w%command_ribbon%findChild('studioRibbonQuickActions',quick)
        last_tab=tabs%tabRect(tabs%count()-1)
        origin=tabs%mapTo(w%command_ribbon,QPoint(last_tab%x+last_tab%width,0))
        call check_result(ut, ti, check_group, 'All ribbon tabs fit before the quick actions',origin%x<=quick%x())
        origin=parameters%mapTo(w%command_ribbon,QPoint(0,0))
        call parameters%click()
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, 'Compact Design opens the shared editor without scrolling', &
            origin%x>=0.and.origin%x+parameters%width()<=w%command_ribbon%width().and. &
            w%parameters%page%isVisible().and.w%parameters%feature==0)
        call w%parameters%inspect%click()
        w%pan_x=w%pan_x+30.0_rk
        initial=[w%zoom,w%pan_x,w%pan_y]
        call w%window%resize(1200,800)
        call QApplication_processEvents()
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, &
            'Resizing preserves manual camera changes',norm2(initial-[w%zoom,w%pan_x,w%pan_y])<tol)
        call check_result(ut, ti, check_group, 'Widening the workspace restores Scene and ribbon labels', &
            w%panels(1)%isVisible().and.w%widgets%ribbon_tabs%tabText(model_ribbon_tab)=='Model')
    end subroutine check_compact_workspace

    subroutine check_knot_position(ut, ti, w, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer, intent(in) :: box
        type(QJsonObject) :: args,result,workspace
        integer(int64) :: before,inserted
        integer :: accepted
        real(rk) :: p(2)
        logical :: ok
        character(:),allocatable :: error

        before=document_undo_stamp(w%document)
        call edit_document_knots(w%document,3,box,w%knot_axis,0.5_c_double,1,.false.,accepted,error)
        if (.not. require_result(ut, ti, check_group, 'Insert knot for the inline editor', &
            accepted == 1)) return
        inserted=document_undo_stamp(w%document)
        w%live_scene%valid=.false.
        call select_patch(w, box,3)
        call invoke_command(w,show_knots_command)
        call set_panel_visibility(w,6,.true.)
        call QApplication_processEvents()
        call invoke_command(w,domain_split_command)
        args=QJsonObject()
        call execute_operation(w,'inspect_view',args,result)
        workspace=result%objectValue('workspace')
        ok=workspace%stringValue('domain_tool')=='split'
        call workspace%delete()
        call result%delete()
        call args%insert('domain_tool','select_knot')
        call execute_operation(w,'set_workspace',args,result)
        call check_result(ut, ti, check_group, &
            'Assistant switches Split to Select Knot without an edit', &
            ok.and.result%boolValue('ok').and.w%domain_knot_tool==0.and.document_undo_stamp(w%document)==inserted)
        call args%delete()
        call result%delete()
        ! The ruler grows when the Split row closes. Resolve its anchor after Qt lays it out.
        call QApplication_processEvents()
        if (.not. require_result(ut, ti, check_group, 'Find editable knot', &
            domain_knot_anchor(w,w%knot_axis,0.5_rk,p(1),p(2)))) return
        call send_mouse(w%domain, QEvent_MouseButtonDblClick,p,Qt_LeftButton,Qt_LeftButton)
        ok=w%knot_exact%isVisible().and.w%knot_exact%text()=='0.5'
        call w%knot_exact%setText('0.4')
        ok=ok.and.allocated(w%knot_drag_grid%points).and.w%knot_drag_plot%valid
        call send_key(w%knot_exact,Qt_Key_Escape)
        ok=ok.and..not.w%knot_exact%isVisible().and..not.allocated(w%knot_drag_grid%points).and..not.w%knot_drag_plot%valid
        call check_result(ut, ti, check_group, &
            'Double-click shows the knot on volume and basis until Esc',ok.and.document_undo_stamp(w%document)==inserted)
        call send_mouse(w%domain, QEvent_MouseButtonDblClick,p,Qt_LeftButton,Qt_LeftButton)
        call w%knot_exact%setText('1')
        call send_key(w%knot_exact,Qt_Key_Return)
        ok=w%knot_exact%isVisible().and.w%knot_exact%text()=='1'.and.document_undo_stamp(w%document)==inserted
        call w%knot_exact%setText('0.375')
        call send_key(w%knot_exact,Qt_Key_Return)
        ok=ok.and.any(w%live_knot_groups==0.375_rk).and..not.w%knot_exact%isVisible()
        call invoke_command(w,undo_patch_command)
        ok=ok.and.document_undo_stamp(w%document)==inserted.and.any(w%live_knot_groups==0.5_rk)
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Exact knot input rejects collisions and commits valid moves once',ok.and.document_undo_stamp(w%document)==before)
        call invoke_command(w,domain_probe_command)
    end subroutine check_knot_position

    subroutine exact_patch_inputs(ut, ti, w, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer, intent(in) :: box
        integer(int64) :: before,inserted
        integer :: volumes
        logical :: ok

        call select_patch(w, box,3)
        before=document_undo_stamp(w%document)
        call invoke_command(w,edit_interval_axis_base+3)
        call QApplication_processEvents()
        ok=w%panels(5)%isVisible().and.w%knot_axis==3.and.w%widgets%interval_lower%isVisible()
        call w%widgets%interval_lower%setText('2')
        call w%widgets%interval_upper%setText('6')
        call send_key(w%widgets%interval_upper,Qt_Key_Return)
        ok=ok.and.all(w%live_scene%bounds(:,3)==[2.0_rk,6.0_rk])
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Set domain edits the W bounds in Parameter Space with one Undo',ok.and.document_undo_stamp(w%document)==before)

        call select_patch(w, box,3)
        call invoke_command(w,insert_knot_command)
        call w%knot_buttons(2)%click()
        call QApplication_processEvents()
        associate(e=>w%widgets%knot_inputs)
            call e%value%setText('1')
            call send_key(e%value,Qt_Key_Return)
            ok=e%value%isVisible().and..not.e%action%isEnabled().and.document_undo_stamp(w%document)==before
            call e%value%setText('0.375')
            ok=ok.and.e%copies%maximum()==w%live_scene%degree(2)+1
            call send_key(e%value,Qt_Key_Return)
            inserted=document_undo_stamp(w%document)
            call check_result(ut, ti, check_group, 'Insert rejects endpoints and accepts exact ruler V values', &
                ok.and.w%knot_axis==2.and.count(w%live_knots==0.375_rk)==1.and.inserted/=before)

            call w%knot_buttons(1)%click()
            call invoke_command(w,remove_knot_command)
            call QApplication_processEvents()
            ok=e%groups%isVisible().and.e%groups%currentText()=='0.375'.and.e%copies%maximum()==1.and.w%knot_axis==2
            call e%value%setText('-1')
            ok=ok.and.e%value%isVisible().and..not.e%action%isEnabled().and.document_undo_stamp(w%document)==inserted
            call e%value%setText('0.000001')
            ok=ok.and.e%action%isEnabled()
            call e%action%click()
            ok=ok.and..not.any(w%live_knots==0.375_rk)
            call invoke_command(w,undo_patch_command)
            ok=ok.and.document_undo_stamp(w%document)==inserted
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Remove finds the axis and limits copies with one edit per action', &
                ok.and.document_undo_stamp(w%document)==before)

            call select_patch(w, box,3)
            volumes=w%document%patches%patch_count(3)
            call invoke_command(w,split_patch_command)
            call QApplication_processEvents()
            ok=e%value%isVisible().and..not.e%copies%isVisible().and.e%action%text()=='Split'
            call e%value%setText('0.25')
            call send_key(e%value,Qt_Key_Return)
            ok=ok.and.w%document%patches%patch_count(3)==volumes+1
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Exact ruler split undoes both pieces together',ok.and.document_undo_stamp(w%document)==before)
        end associate
        call select_patch(w, box,3)
        call invoke_command(w,domain_probe_command)
    end subroutine exact_patch_inputs

    subroutine patch_refinement(ut, ti, w, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer, intent(in) :: box
        integer(int64) :: before,elevated
        integer :: degree(3),controls(3),panel_top
        logical :: ok

        call select_patch(w, box,3)
        before=document_undo_stamp(w%document)
        degree=w%live_scene%degree
        controls=w%live_scene%control_counts
        panel_top=w%columns%y()
        associate(r=>w%refinement)
            call invoke_command(w,elevate_degree_command)
            call QApplication_processEvents()
            call r%direction(2)%click()
            ok=r%bar%isVisible().and.r%axis==2.and..not.r%divisions%isVisible().and..not.r%value%isVisible()
            call r%action%click()
            elevated=document_undo_stamp(w%document)
            call check_result(ut, ti, check_group, &
                'Elevate adjusts the degree and keeps workspace position',ok.and.elevated/=before.and. &
                all(w%live_scene%degree==degree+[0,1,0]).and.w%columns%y()==panel_top.and..not.r%active)

            call select_patch(w, box,3)
            call invoke_command(w,reduce_degree_command)
            call r%direction(2)%click()
            call r%value%setText('-1')
            call send_key(r%value,Qt_Key_Return)
            ok=r%active.and.r%value%isVisible().and.document_undo_stamp(w%document)==elevated
            call r%value%setText('1e-8')
            call send_key(r%value,Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Reduce allows correction of an invalid tolerance',ok.and..not.r%active.and. &
                all(w%live_scene%degree==degree).and.document_undo_stamp(w%document)/=elevated)
            call invoke_command(w,undo_patch_command)
            ok=document_undo_stamp(w%document)==elevated.and.all(w%live_scene%degree==degree+[0,1,0])
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Elevation and reduction have distinct Undo steps',ok.and.document_undo_stamp(w%document)==before.and. &
                all(w%live_scene%degree==degree))

            call select_patch(w, box,3)
            call invoke_command(w,refine_command)
            call QApplication_processEvents()
            call r%direction(0)%click()
            call r%divisions%setValue(1)
            call r%action%click()
            ok=r%active.and.r%axis==0.and.r%divisions%isVisible().and.document_undo_stamp(w%document)==before
            call r%divisions%setValue(2)
            call r%steps%setValue(1)
            call r%action%click()
            ok=ok.and..not.r%active.and.all(w%live_scene%degree==degree+1).and.all(w%live_scene%control_counts>controls)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Refine All commits elevation and subdivision in one Undo',ok.and. &
                document_undo_stamp(w%document)==before.and.all(w%live_scene%control_counts==controls))

            call select_patch(w, box,3)
            call invoke_command(w,reduce_degree_command)
            call r%value%setText('0')
            call send_key(r%value,Qt_Key_Escape)
            call check_result(ut, ti, check_group, &
                'Escape closes refinement without editing the patch',.not.r%active.and.document_undo_stamp(w%document)==before)
        end associate
    end subroutine patch_refinement

    subroutine ruler_sections(ut, ti, w, f, box, lo, hi)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        real(rk), intent(in) :: lo(3), hi(3)
        integer(int64) :: before
        real(rk) :: pos(3),a(2),b(2),section_at
        integer :: op,kind,i,old_count
        logical :: ok

        do op=1,2
            call select_patch(w, box,3)
            before=document_undo_stamp(w%document)
            kind=merge(2,3,op==1)
            old_count=w%document%patches%patch_count(kind)
            call invoke_command(w,merge(extract_section_command,extract_patch_command,op==1))
            call QApplication_processEvents()
            if (.not. require_result(ut, ti, check_group, 'Find extraction ruler', &
                w%extraction%handles == op)) return
            if (.not. require_result(ut, ti, check_group, 'Find ruler anchor', &
                domain_knot_anchor(w,w%knot_axis,w%extraction%values(1),a(1),a(2)))) return
            if (.not. require_result(ut, ti, check_group, 'Find ruler target', &
                domain_knot_anchor(w,w%knot_axis,0.33_rk,b(1),b(2)))) return
            call send_mouse(w%domain, QEvent_MouseButtonPress,a,Qt_LeftButton,Qt_LeftButton)
            call send_mouse(w%domain, QEvent_MouseMove,b,Qt_NoButton,Qt_LeftButton)
            ok=abs(w%extraction%values(1)-0.33_rk)<0.02_rk.and.allocated(w%extraction%guides(1)%points)
            if(ok)then
                section_at=lo(w%knot_axis)+w%extraction%values(1)*(hi(w%knot_axis)-lo(w%knot_axis))
                do i=1,size(w%extraction%guides(1)%points,2)
                    pos=f%point_to_local(w%extraction%guides(1)%points(:,i))
                    ok=ok.and.abs(pos(w%knot_axis)-section_at)<tol
                end do
            end if
            ok=ok.and.document_undo_stamp(w%document)==before
            call send_mouse(w%domain, QEvent_MouseButtonRelease,b,Qt_LeftButton,Qt_NoButton)
            if(op==2)then
                call w%extraction%field(2)%setText('0.1')
                ok=ok.and..not.w%extraction%ready
                call w%extraction%field(2)%setText('0.83')
                ok=ok.and.document_undo_stamp(w%document)==before
                call send_key(w%extraction%field(op),Qt_Key_Return)
            end if
            ok=ok.and.w%document%patches%patch_count(kind)==old_count+1
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Drag extraction ruler and commit one '//merge('section','range  ',op==1),ok.and. &
                document_undo_stamp(w%document)==before)
        end do
    end subroutine ruler_sections

    subroutine lattice_drags(ut, ti, w, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer, intent(in) :: box
        type(camera_t) :: camera
        integer(int64) :: before,first
        real(rk) :: pos(3),a(2),b(2)
        real(rk),allocatable :: handles(:,:)
        integer :: i
        logical :: ok

        call select_patch(w, box,3)
        call frame_workspace_scene(w)
        before=document_undo_stamp(w%document)
        call invoke_command(w,deform_command)
        call QApplication_processEvents()
        call set_viewport_orientation(w,1)
        do i=1,3
            if (.not. require_result(ut, ti, check_group, 'Lattice stays open during editing', &
                allocated(w%deformation%draft))) return
            handles=w%deformation%handles
            if (.not. require_result(ut, ti, check_group, 'Find lattice camera', &
                prepare_camera(w,camera))) return
            pos=camera%project(handles(1,:))
            a=pos(:2)
            b=a+[12.0_rk,-7.0_rk]
            call press_lattice(w,a(1),a(2))
            call drag_lattice(w,b(1),b(2))
            if(i==3)then
                call cancel_lattice_drag(w)
                ok=all(abs(handles-w%deformation%handles)<tol)
            else
                call finish_lattice_drag(w,b(1),b(2))
                if(i==1)first=document_undo_stamp(w%document)
            end if
        end do
        call invoke_command(w,deform_command)
        ok=ok.and..not.allocated(w%deformation%draft)
        call invoke_command(w,undo_patch_command)
        ok=ok.and.document_undo_stamp(w%document)==first.and.first/=before
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Two drags undo separately after cancelling a third',ok.and.document_undo_stamp(w%document)==before)
    end subroutine lattice_drags

    subroutine circle_weight(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(single_patch_controls) :: c
        integer(int64) :: before
        real(rk),allocatable :: plot(:,:)
        real(rk) :: reference(3)
        integer :: circle,point
        logical :: ok

        call invoke_command(w,primitive_command+circle_shape)
        call construction_click(w,430.0_rk,370.0_rk)
        call w%tool%dimension_input(1)%setText('12')
        call send_key(w%tool%dimension_input(1),Qt_Key_Return)
        circle=w%live_scene%variant
        call w%document%patches%read_controls(1,c,circle)
        if (.not. require_result(ut, ti, check_group, 'Create exact rational circle', &
            c%valid)) return
        point=minloc(c%weights,dim=1)
        reference=c%points(:,point)
        call apply_workspace_selection(w,selection_target_t(selection_control,circle,1,item=point),selection_replace)
        w%layers(4)=.true.
        w%selected_control=point
        call set_panel_visibility(w,6,.true.)
        call QApplication_processEvents()
        call display_control_fields(w,point,c%points(:,point),c%weights(point),unit_mm)
        before=document_undo_stamp(w%document)
        call w%control_fields%field(4)%setText('1.5')
        call QApplication_processEvents()
        call w%basis%repaint()
        ok=w%control_dependency_source%basis_plot%valid.and.c%weights(point)<1
        ok=ok.and.w%control_fields%ready
        if(ok)then
            plot=w%control_dependency_source%basis_plot%values
            ok=maxval(abs(plot-w%live_plot%values))>tol
        end if
        call send_key(w%control_fields%field(4),Qt_Key_Escape)
        ok=ok.and..not.w%control_fields%editing.and.document_undo_stamp(w%document)==before
        ok=ok.and..not.w%control_fields%ready
        call w%control_fields%field(4)%setText('1.25')
        call w%strip%dismiss(exit_control)%click()
        call display_control_fields(w,point,c%points(:,point),c%weights(point),unit_mm)
        call check_result(ut, ti, check_group, &
            'Closing point input keeps selection and drops unfinished weight', &
            w%selected_control==point.and..not.w%control_fields%bar%isVisible().and.document_undo_stamp(w%document)==before)
        call apply_workspace_selection(w,selection_target_t(selection_control,circle,1,item=point),selection_replace)
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, 'Picking the same point reopens its fields',w%control_fields%bar%isVisible())
        call w%control_fields%field(4)%setText('1.5')
        call send_key(w%control_fields%field(4),Qt_Key_Return)
        call w%document%patches%read_controls(1,c,circle)
        ok=ok.and.abs(c%weights(point)-1.5_rk)<tol.and.all(c%points(:,point)==reference)
        if(allocated(plot))ok=ok.and.maxval(abs(w%live_plot%values-plot))<tol
        call invoke_command(w,undo_patch_command)
        call w%document%patches%read_controls(1,c,circle)
        call check_result(ut, ti, check_group, &
            'Rational weight and basis update, cancel and undo together',ok.and.c%weights(point)<1.and. &
            document_undo_stamp(w%document)==before)
    end subroutine circle_weight

    subroutine pattern_copies(ut, ti, w, f, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        type(camera_t) :: camera
        type(single_patch_controls) :: c
        integer(int64) :: before
        real(rk) :: center(3),pos(3),a(2),b(2)
        character(8),parameter :: pattern_label(3)=[character(8)::'mirror','linear','circular']
        integer :: op,old_count
        logical :: ok

        do op=mirror_command,circular_pattern_command
            call select_patch(w, box,3)
            before=document_undo_stamp(w%document)
            old_count=w%document%patches%patch_count(3)
            call invoke_command(w,op)
            if(op==mirror_command)then
                call frame_workspace_scene(w)
                if (.not. require_result(ut, ti, check_group, 'Mirror camera', &
                    prepare_camera(w,camera))) return
                call w%document%patches%read_controls(3,c,box)
                center=sum(c%points,dim=2)/size(c%points,2)
                pos=camera%project(center)
                call w%tool%reference%click()
                call construction_click(w,pos(1),pos(2))
                ok=.not.w%tool%picking_reference.and.maxval(abs(matmul(transpose(f%axes),w%tool%direction)))>1.0_rk-tol
                call check_result(ut, ti, check_group, 'A picked box face supplies the mirror plane',ok)
            else
                call w%tool%copies%setValue(2)
            end if
            if(op==linear_pattern_command)then
                call w%tool%value%setText('-')
                call w%tool%copies%setValue(3)
                call check_result(ut, ti, check_group, &
                    'Changing copies cannot revive a pattern with invalid spacing',.not.w%tool%ready)
                call w%tool%copies%setValue(2)
                call w%tool%spacing%setCurrentIndex(1)
                call w%tool%axis%setCurrentIndex(3)
                call w%tool%axis_vector(1)%setText('0')
                call w%tool%value%setText('10')
                call check_result(ut, ti, check_group, 'Custom pattern direction rejects a zero vector', &
                    .not.w%tool%ready.and.w%diagnostic%cause%get_code()==1287.and.document_undo_stamp(w%document)==before)
                call w%tool%axis_vector(2)%setText('1')
                call check_result(ut, ti, check_group, &
                    'Correcting the direction clears the pattern error',w%tool%ready.and.w%diagnostic%cause%ok)
            end if
            call w%tool%value%setText('15')
            ok=w%tool%ready.and.document_undo_stamp(w%document)==before
            if(op==circular_pattern_command)then
                call w%tool%value%setText('-180')
                call check_result(ut, ti, check_group, 'The live bar identifies the copy returning to the source', &
                    .not.w%tool%ready.and..not.allocated(w%tool%feature_draft).and.w%diagnostic%cause%get_code()==1291.and. &
                    index(w%status%currentMessage(),'Copy 2.')==1.and.document_undo_stamp(w%document)==before)
                call w%tool%value%setText('15')
                call w%window%resize(960,740)
                call w%tool%axis%setCurrentIndex(3)
                call w%tool%axis_vector(3)%setText('1.000000001')
                call w%tool%coordinate_mode%setCurrentIndex(1)
                call w%tool%axis_origin(2)%setText('0.125')
                call QApplication_processEvents()
                call QApplication_processEvents()
                ok=ok.and.w%tool%origin_row%isVisible().and..not.w%tool%vector_row%isVisible()
                call w%tool%coordinate_mode%setCurrentIndex(0)
                ok=ok.and.w%tool%vector_row%isVisible().and..not.w%tool%origin_row%isVisible()
                call w%window%resize(1200,800)
                call QApplication_processEvents()
                call QApplication_processEvents()
                call check_result(ut, ti, check_group, 'Widening pattern input keeps custom direction and point', &
                    ok.and.w%tool%origin_row%isVisible().and.w%tool%vector_row%isVisible().and.w%tool%ready.and. &
                    w%tool%axis_vector(3)%text()=='1.000000001'.and.w%tool%axis_origin(2)%text()=='0.125'.and. &
                    document_undo_stamp(w%document)==before)
                call w%tool%axis_origin(2)%setText('0')
                call w%tool%axis%setCurrentIndex(2)
                call w%tool%spacing%setCurrentIndex(2)
                call w%tool%reverse%setChecked(.true.)
                call check_result(ut, ti, check_group, &
                    'Full circle works without a step angle',w%tool%ready.and..not.w%tool%value%isEnabled())
                call w%tool%spacing%setCurrentIndex(0)
                if (.not. require_result(ut, ti, check_group, 'Pattern camera', &
                    prepare_camera(w,camera))) return
                pos=camera%project(w%tool%reference_origin)
                a=pos(:2)+42*[cosd(15.0_rk),-sind(15.0_rk)]
                b=pos(:2)+42*[cosd(35.0_rk),-sind(35.0_rk)]
                call construction_click(w,a(1),a(2))
                call construction_move(w,b(1),b(2))
                call check_result(ut, ti, check_group, &
                    'Circular handle tracks the pointer without editing',w%tool%drag.and.abs(w%tool%amount-35.0_rk)<tol.and. &
                    document_undo_stamp(w%document)==before)
                call construction_release(w,b(1),b(2))
            else
                call finish_canvas_construction(w)
            end if
            ok=ok.and.w%document%patches%patch_count(3)==old_count+merge(1,2,op==mirror_command)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Direct copies preserve one Undo for '//trim(pattern_label(op-mirror_command+1)),ok.and. &
                document_undo_stamp(w%document)==before)
        end do
    end subroutine pattern_copies

    subroutine profile_corners(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(camera_t) :: camera
        integer(int64) :: before
        real(rk) :: pos(3)
        integer :: op,poly,old_count
        logical :: ok

        call add_corner_profile(ut, ti, w,poly)
        do op=fillet_command,chamfer_command
            call select_patch(w, poly,1)
            call frame_workspace_scene(w)
            before=document_undo_stamp(w%document)
            old_count=w%document%patches%patch_count(1)
            call invoke_command(w,op)
            if (.not. require_result(ut, ti, check_group, 'Corner camera', &
                prepare_camera(w,camera))) return
            pos=camera%project(w%tool%corner_points(:,1))
            call construction_click(w,pos(1),pos(2))
            call w%tool%value%setText('2')
            if(op==chamfer_command)then
                call w%tool%asymmetric%setChecked(.true.)
                call w%tool%outgoing%setText('-')
                call check_result(ut, ti, check_group, 'Chamfer requires a valid outgoing setback',.not.w%tool%ready)
                call w%tool%outgoing%setText('1.5')
            end if
            ok=w%tool%ready.and.document_undo_stamp(w%document)==before
            call finish_canvas_construction(w)
            ok=ok.and.w%document%patches%patch_count(1)==old_count+1
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Pick and finish a profile '//merge('fillet ','chamfer',op==fillet_command),ok.and. &
                document_undo_stamp(w%document)==before)
        end do
    end subroutine profile_corners

end module test_studio_model_widgets
