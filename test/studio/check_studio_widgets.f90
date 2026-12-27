module forcad_test_studio_widgets
    use studio_view_controls, only: set_view_options
    use studio_commands, only: interaction_options_command,snap_options_command,appearance_options_command
    use studio_view_options, only: view_options_t,opt_labels,opt_zoom,opt_orbit,opt_scale,opt_rotate,opt_mesh_color,opt_edge_alpha,opt_top,opt_grid_count,opt_minimum
    use studio_state, only: studio_t, initialize_state, area_box, area_lasso, viewport_workload_t
    use qt, only: QtfWidget, QScrollArea, QScrollBar, QTimer, QWidget, QStackedWidget, QToolButton, QAbstractButton, QImage, &
        QColor, QPainter, QLabel, QLineEdit, QTimer_singleShot, QApplication_activeModalWidget, qt_string, &
        QApplication_processEvents, QMouseEvent, QCoreApplication_sendEvent, QEvent_MouseButtonPress, QEvent_MouseMove, &
        QEvent_MouseButtonRelease, Qt_LeftButton, Qt_NoButton, QKeyEvent, Qt_Key_Return, Qt_Key_Escape, QEvent_KeyPress, &
        QProgressBar, QJsonObject, QPoint, QPushButton, QEvent_MouseButtonDblClick, QTabBar, QRect, QJsonDocument, &
        QJsonDocument_fromJson, QThread_msleep, QJsonArray, QComboBox, QMainWindow, QTabWidget, QCheckBox, QTableWidget, &
        QTableWidgetItem, QMenu, Qt_Key_Down, QTreeWidgetItem, QAction, QPlainTextEdit, QHeaderView, QSize, QObject, QTextEdit
    use studio_construction, only: construct_studio_primitive
    use studio_edit_history, only: document_undo_stamp, undo_document_edit, document_undo_result_t
    use studio_single_patch, only: commit_single_patch_split, single_patch_controls, read_single_patch_controls, &
        publish_native_patches, single_patch_count, single_patch_name, single_patch_scene, read_single_patch_scene, &
        studio_native_patch, copy_single_patch_geometry, active_patch_id
    use studio_document, only: set_document_project_directory, studio_document_t
    use studio_ui, only: build_ui, invoke_command, select_multipatch_group, rebuild_project_tree, apply_workspace_selection, &
        set_panel_visibility, open_project_tab, apply_workspace_selection_batch, generate_workspace_mesh, select_project_mesh, &
        set_workspace_grid_spacing, workspace_command_context, set_workspace_material
    use forunittest, only: unit_tests
    use forcad_test_studio_working_frames, only: check_control_drag_coordinates
    use, intrinsic :: iso_fortran_env, only: int8, int64
    use studio_viewport_camera, only: settle_camera_frame, frame_workspace_scene, workspace_view_hit, prepare_camera, &
        project_vertex, viewport_camera, look_normal_to_frame, set_viewport_orientation, viewport_sample_count, &
        clear_fit_bounds, fit_around_panels, set_camera_reference, gizmo_screen_axes, live_viewport_point, set_grid_plane, &
        orbit_live_viewport,zoom_live_viewport
    use studio_display_refinement, only: watch_panel_scroll, refined_frame_ready, connect_display_refinement, &
        request_display_refinement, finish_display_refinement, display_grid_current
    use, intrinsic :: iso_c_binding, only: c_double, c_ptr, c_associated
    use studio_signals, only: connect_notification
    use studio_canvas_construction, only: finish_canvas_construction, construction_click, construction_move, &
        construction_release, cancel_canvas_construction
    use studio_display_sampling_policy, only: quality_settings_t
    use studio_quality_controls, only: set_viewport_quality
    use studio_commands, only: studio_samples, viewport_shaded, viewport_wireframe, &
        color_command, lighting_command, find_command, multipatch_ribbon_tab, interface_guides_command, interface_issues_command, undo_patch_command, &
        show_inspector_command, toggle_panel_command_base, toggle_inspector_command, canvas_command, deform_command, &
        primitive_command, redo_patch_command, extract_patch_command, extract_section_command, mirror_command, &
        linear_pattern_command, circular_pattern_command, fillet_command, chamfer_command, units_command, select_tool_command, &
        clear_selection_command, fit_scene_command, fit_around_panels_command, project_show_all_command, grid_snap, &
        home_command, resume_project_command, grid_spacing_command, view_ribbon_tab, project_ribbon_tab, &
        frame_choice_command, construction_command, inspect_design_command, loft_command, project_rename_command, &
        model_ribbon_tab, measure_geometry_command, apply_interval_command, mesh_sizing_command, reset_controls_command, &
        toggle_patch_inspection_command, mesh_ribbon_tab, show_knots_command, domain_probe_command, domain_split_command, &
        edit_interval_axis_base, insert_knot_command, remove_knot_command, split_patch_command, refine_command, &
        elevate_degree_command, reduce_degree_command, insert_assembly_knot_command, elevate_assembly_degree_command, &
        mesh_edges_command, translate_geometry_command, transform_exact_base, transform_apply_command, transform_done_command, &
        transform_command, affine_geometry_command, frame_align_command, fill_surface_command, extrude_command, &
        revolve_command, sweep_command, frame_create_command
    use studio_preferences, only: workspace_preferences_t, read_preferences, write_preferences
    use qt_core_classes, only: QSettings
    use studio_storage_paths, only: studio_sample_path
    use studio_project_widgets, only: build_project_home, choose_iges_unit
    use studio_measure_dialog, only: show_geometry_measure
    use studio_measurements, only: measurement_t
    use studio_help_dialog, only: show_about_dialog
    use studio_presentation_text, only: studio_version, number_text, integer_text
    use studio_units, only: unit_mm, unit_cm, unitless
    use studio_viewport_depth, only: viewport_depth_t, quad_may_cover_sample
    use studio_command_registry, only: registered_command, command_enabled
    use studio_operations, only: execute_operation
    use forcad_utils, only: boundary_axes
    use studio_multipatch, only: multipatch_join, same_join, multipatch_draft
    use studio_multipatch_dialog, only: show_orientation, read_orientation
    use forcad, only: rk, coordinate_frame, make_coordinate_frame, nurbs_volume, plane_yz, nurbs_curve
    use studio_forcad, only: line_shape, rectangle_shape, box_shape, circle_shape, studio_native_patch, stage_studio_primitive, &
        extrude_operation, rk, point_shape, arc_shape, cylinder_shape, tube_shape, revolve_operation, evaluate_patch
    use studio_interface_display, only: join_category, join_labels, position_join, first_join, tangent_join, second_join, &
        curvature_join, higher_join, free_join, invalid_join, ambiguous_join, unjoined_pair, show_issues, interface_display, &
        prepare_interfaces
    use studio_multipatch_collection, only: save_multipatch
    use studio_scene, only: refresh_studio_scene, studio_scene_set_visible, set_studio_material, get_studio_material, &
        geometry_center
    use studio_viewport_interfaces, only: interface_hit, interface_description, legend_boxes
    use studio_project_tree, only: scene_filter_multipatches, scene_filter_all, scene_feature_row
    use studio_viewport_deformation, only: press_lattice, drag_lattice, close_deformation_controls, finish_lattice_drag, &
        cancel_lattice_drag
    use studio_selection, only: selection_patch, selection_control, selection_target_t, selection_replace, selection_add, &
        pick_edge, pick_face
    use studio_canvas_input,only: clear_viewport_hover
    use studio_canvas_controls, only: display_control_fields
    use studio_knot_interaction, only: domain_knot_anchor
    use,intrinsic :: iso_fortran_env, only: int64
    use studio_status_hints, only: status_hint_text
    use studio_status_bar, only: studio_status_log,progress_project,progress_frame,progress_trace
    use studio_project_file, only: reset_project_document, save_project_document
    use studio_tool_style, only: exit_construction, exit_control
    use studio_mcp_view, only: set_workspace, inspect_view, set_mesh_view
    use studio_multipatch_refinement, only: edit_document_knots, move_document_knots
    use studio_mcp_construction, only: build_model
    use studio_mcp_transforms, only: transform_selection
    use studio_viewport_transform, only: transform_gizmo_point, transform_gizmo_pivot
    use studio_assistant_transcript, only: assistant_transcript_t
    use studio_assistant_markup, only: assistant_html
    use studio_workspace_preferences, only: apply_viewport_preferences
    use studio_live_viewport, only: paint_live_viewport
    use studio_construction_draft, only: construction_draft
    use studio_boundary_controls, only: prepare_boundary_fill
    use studio_mesh_operations, only: read_document_mesh_source, generate_document_mesh, mesh_source_t, mesh_publication_t
    use studio_viewport_scene, only: pick_scene_patch
    use studio_viewport_mesh, only: pick_mesh_cell, mesh_section_position
    use studio_viewport_selection, only: collect_viewport_region
    use studio_control_editor, only: edit_multipatch_controls
    use studio_multipatch_controls, only: multipatch_controls_t, read_document_multipatch_controls, assembly_control_id
    implicit none
    private
    integer :: finding_mesh=0,finding_cell=0
    integer :: result_link(2)=0
    character(:),allocatable :: edited_prompt
    logical :: wired(size(studio_samples))
    public :: run_studio_widgets_tests

contains

    subroutine run_studio_widgets_tests(ut, ti, output_dir)
        character(*), intent(in) :: output_dir
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(studio_t), target :: studio
        type(qt_string), target :: dialog_text
        integer, target :: notifications
        integer :: source
        logical :: accepted
        type(QLineEdit) :: field
        type(QToolButton) :: tile
        type(QImage) :: image
        type(measurement_t) :: measures(3)
        integer :: i
        logical :: present_tiles, thumbnails, captions

        call initialize_state(studio)
        call check_shared_control_table(ut,ti,output_dir)
        studio%pages = QStackedWidget()
        wired = .false.
        call build_project_home(studio, check_connection)
        present_tiles = .true.
        thumbnails = .true.
        captions = .true.
        do i = 1, size(studio_samples)
            call studio%home_page%findChild('studioSample_'//trim(studio_samples(i)%key), tile)
            if (tile%isNull()) then
                present_tiles = .false.
                cycle
            end if
            image = QImage(studio_sample_path('previews/'//trim(studio_samples(i)%key)//'.png'))
            thumbnails = thumbnails .and. .not.image%isNull()
            captions = captions .and. tile%text()==studio_samples(i)%title
            call image%delete()
        end do
        call ut%test(ti)%check(name="Home has a tile for every registered sample", group="studio_widgets", &
            res=present_tiles, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Bundled sample previews decode in Qt", group="studio_widgets", &
            res=thumbnails, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Sample names match their gallery entries", group="studio_widgets", &
            res=captions, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Each sample dispatches its own command", group="studio_widgets", &
            res=all(wired), expected=.true.)
        ti = ti + 1

        call check_frame_bar(ut,ti,output_dir)
        call check_tilted_mesh_cut(ut,ti,output_dir)
        call check_multipatch_sections(ut,ti,output_dir)
        call check_fill_bars(ut,ti,output_dir)
        call check_construction_inputs(ut,ti,output_dir)

        field = QLineEdit()
        notifications = 0
        call connect_notification(field%textChanged, count_changes, notifications)
        call field%setText('first')
        call field%setText('second')
        call field%setText('second')
        call field%delete()
        call ut%test(ti)%check(name="Text changes notify a slot that only uses its context", group="studio_widgets", &
            res=notifications, expected=2)
        ti = ti + 1

        dialog_text%s = ''
        call QTimer_singleShot(0, read_about, dialog_text)
        call show_about_dialog(studio%home_page)
        call ut%test(ti)%check(name="About displays the running version", group="studio_widgets", &
            res=dialog_text%s=='Version '//studio_version, expected=.true.)
        ti = ti + 1
        source = unit_mm
        call QTimer_singleShot(0, dismiss_iges_menu, studio%home_page)
        accepted = choose_iges_unit(studio%home_page, source)
        call ut%test(ti)%check(name="Dismissing the IGES unit menu keeps the proposed source unit", group="studio_widgets", &
            res=.not.accepted.and.source==unit_mm, expected=.true.)
        ti = ti + 1
        call QTimer_singleShot(0, keep_iges_values, studio%home_page)
        accepted = choose_iges_unit(studio%home_page, source)
        call ut%test(ti)%check(name="The IGES unit menu offers unscaled input", group="studio_widgets", &
            res=accepted.and.source==0, expected=.true.)
        ti = ti + 1
        studio%document%display_unit = unit_mm
        studio%document%model_unit = unit_mm
        measures(3)%count = 1
        measures(3)%value = 24
        call QTimer_singleShot(0, read_measurement, dialog_text)
        call show_geometry_measure(studio%home_page, studio%document, measures,'Test box')
        call ut%test(ti)%check(name="Measurements displays the numeric volume and unit", group="studio_widgets", &
            res=dialog_text%s=='24 mm³', expected=.true.)
        ti = ti + 1
        call check_quality_finding(ut,ti)
        call check_assistant_timeline(ut,ti)
        call check_edge_preferences(ut, ti, output_dir//'edge-settings.ini')
        call check_viewport_pixels(ut, ti)
        call check_edge_bands(ut, ti)
        call check_camera_settle(ut, ti, studio)
        call check_panel_scroll(ut, ti)
        call check_refinement_batches(ut, ti)
        call check_lattice_coordinates(ut,ti,output_dir)
        call check_join_orientation(ut,ti)
        call check_join_display(ut,ti,output_dir)
        call viewport(ut,ti,output_dir)
        call studio%pages%delete()
    end subroutine run_studio_widgets_tests

    subroutine dismiss_iges_menu(data)
        class(*),intent(inout),optional :: data
        type(QMenu) :: menu

        select type(parent=>data)
        type is(QWidget)
            call parent%findChild('studioIgesUnits',menu)
            call menu%close()
        end select
    end subroutine

    subroutine keep_iges_values(data)
        class(*),intent(inout),optional :: data
        type(QMenu) :: menu
        type(QKeyEvent) :: event
        integer,parameter :: keys(*)=[Qt_Key_Down,Qt_Key_Return]
        integer :: i
        logical :: delivered

        select type(parent=>data)
        type is(QWidget)
            call parent%findChild('studioIgesUnits',menu)
            do i=1,size(keys)
                event=QKeyEvent(QEvent_KeyPress,keys(i))
                delivered=QCoreApplication_sendEvent(menu,event)
                call event%delete()
            end do
            if(menu%isVisible())call menu%close()
        end select
    end subroutine

    subroutine check_command_registry(ut,ti,s)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        type(QJsonObject) :: args,result,item,schema,fields
        type(QJsonArray) :: matches
        integer(int64) :: before
        integer :: k
        logical,target :: ok
        logical :: grid
        ok=.true.
        do k=1,s%action_count
            if(registered_command(s%action_bindings(k)%command))cycle
            print *, 'Unregistered Studio command',s%action_bindings(k)%command
            ok=.false.
        end do
        call check('Every Qt action is accounted for by the registry',ok)
        ok=.true.
        do k=1,size(s%widgets%project_browser%filters)
            if(len_trim(s%widgets%project_browser%filters(k)%stringProperty('statusTip'))==0)ok=.false.
        end do
        call check('Every Scene filter explains its scope in the status bar',ok)
        args=QJsonObject()
        call args%insert('query','Rectangle')
        call args%insert('include_schema',.true.)
        call execute_operation(s,'list_commands',args,result)
        matches=result%arrayValue('commands')
        item=matches%objectAt(0)
        schema=item%objectValue('inputSchema')
        fields=schema%objectValue('properties')
        call check('A rectangle declares just its own inputs and edit policy',item%stringValue('name')=='model.rectangle'.and. &
            fields%contains('values').and.fields%contains('origin').and..not.fields%contains('op').and..not.fields%contains('steps').and. &
            item%boolValue('requires_review').and.item%boolValue('undoable'))
        call fields%delete()
        call schema%delete()
        call item%delete()
        call matches%delete()
        call result%delete()
        call args%delete()
        args=QJsonObject()
        call args%insert('command','model.rectangle')
        call execute_operation(s,'execute',args,result)
        call check('Required inputs are checked before starting a GUI editor', &
            .not.result%boolValue('ok').and.index(result%stringValue('error'),'name')>0.and.s%tool%command==0)
        call result%delete()
        call args%delete()

        before=document_undo_stamp(s%document)
        grid=s%world_grid
        ok=.false.
        call QTimer_singleShot(0,inspect_command_finder,ok)
        call invoke_command(s,find_command)
        call check('Compact command finder separates shortcuts and disables empty results',ok)
        ok=.false.
        call QTimer_singleShot(0,find_working_grid,ok)
        call invoke_command(s,find_command)
        call check('Find Command runs the working grid action',ok.and.(s%world_grid.neqv.grid))
        args=QJsonObject()
        call args%insert('query','working grid')
        call execute_operation(s,'list_commands',args,result)
        matches=result%arrayValue('commands')
        item=matches%objectAt(0)
        call args%delete()
        args=QJsonObject()
        call args%insert('command',item%stringValue('name'))
        call item%delete()
        call matches%delete()
        call result%delete()
        call execute_operation(s,'execute',args,result)
        call check('The same Assistant search restores the grid without adding an Undo step', &
            result%boolValue('ok').and.(s%world_grid.eqv.grid).and.document_undo_stamp(s%document)==before)
        call result%delete()
        call args%delete()
    contains
        subroutine check(name,passed)
            character(*),intent(in) :: name
            logical,intent(in) :: passed
            call ut%test(ti)%check(name=name,group='studio_widgets',res=passed,expected=.true.)
            ti=ti+1
        end subroutine check
    end subroutine check_command_registry

    subroutine inspect_command_finder(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QLineEdit) :: query
        type(QPushButton) :: run
        type(QTableWidget) :: results
        type(QTableWidgetItem) :: label,shortcut

        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioCommandQuery',query)
        call dialog%findChild('studioCommandResults',results)
        call dialog%findChild('studioCommandRun',run)
        call dialog%resize(460,330)
        call query%setText('Ctrl+O')
        select type(ok=>data)
        type is(logical)
            if(results%rowCount()>0.and.results%columnCount()==2)then
                label=results%item(0,0)
                shortcut=results%item(0,1)
                ok=run%isEnabled().and.label%text()=='Open project…'.and.shortcut%text()=='Ctrl+O'
            end if
            call query%setText('no_such_studio_command')
            ok=ok.and.results%rowCount()==0.and..not.run%isEnabled()
        end select
        call dialog%close()
    end subroutine inspect_command_finder

    subroutine find_working_grid(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QPushButton) :: run
        type(QLineEdit) :: query

        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioCommandQuery',query)
        call dialog%findChild('studioCommandRun',run)
        call query%setText('working grid')
        select type(ok=>data)
        type is(logical)
            ok=run%isEnabled()
        end select
        if(run%isEnabled())then
            call run%click()
        else
            call dialog%close()
        end if
    end subroutine find_working_grid

    subroutine check_join_orientation(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget) :: parent
        type(QCheckBox) :: reverse,swap,flip(2)
        type(multipatch_join) :: saved,edited
        character(*),parameter :: uvw='UVW'
        integer :: side,flags,axis,i,axes(3)
        logical :: unchanged,correct

        parent=QWidget()
        reverse=QCheckBox('Reverse',parent)
        swap=QCheckBox('Swap',parent)
        do i=1,2
            flip(i)=QCheckBox('',parent)
        end do
        unchanged=.true.
        correct=.true.
        do side=1,6
            axes=boundary_axes(side)
            do flags=0,15
                saved=multipatch_join(side_b=side,swap=btest(flags,0),flip=[btest(flags,1),btest(flags,2)],reverse=btest(flags,3))
                call show_orientation(3,saved,reverse,swap,flip)
                edited=saved
                call read_orientation(3,edited,reverse,swap,flip)
                unchanged=unchanged.and.same_join(saved,edited)
                do i=1,2
                    axis=axes(i)
                    correct=correct.and.flip(i)%text()=='Flip '//uvw(axis:axis)
                    correct=correct.and.(flip(i)%isChecked().eqv.(saved%flip(i).neqv.saved%reverse))
                end do
                call flip(1)%setChecked(.not.flip(1)%isChecked())
                call read_orientation(3,edited,reverse,swap,flip)
                saved%flip(1)=.not.saved%flip(1)
                correct=correct.and.same_join(saved,edited)
            end do
        end do
        call ut%test(ti)%check(name='Opening a volume join preserves all eight face maps with either reversal convention', &
            group='studio_widgets',res=unchanged,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Face controls label and flip the actual tangent axes before swapping', &
            group='studio_widgets',res=correct,expected=.true.)
        ti=ti+1
        call parent%delete()
    end subroutine check_join_orientation

    subroutine check_join_display(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        integer,parameter :: shapes(*)=[line_shape,rectangle_shape,box_shape]
        character(7),parameter :: names(*)=[character(7)::'Curve','Surface','Volume']
        type(studio_t),target :: s
        type(multipatch_draft) :: group
        type(interface_display) :: issues
        type(QJsonObject) :: args,result
        character(:),allocatable :: error
        real(rk) :: boxes(4,size(join_labels)),point(2)
        integer(int64) :: before
        integer :: kind,id,neighbor_id,g,k,n
        logical :: ok

        call check('Validated orders distinguish parametric and geometric constraints', &
            join_category(multipatch_join(continuity=1),.true.)==first_join.and. &
            join_category(multipatch_join(continuity=1,geometric=.true.),.true.)==tangent_join.and. &
            join_category(multipatch_join(continuity=2),.true.)==second_join.and. &
            join_category(multipatch_join(continuity=2,geometric=.true.),.true.)==curvature_join.and. &
            join_category(multipatch_join(continuity=3),.true.)==higher_join.and. &
            join_category(multipatch_join(continuity=1),.false.)==invalid_join)
        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call check_command_registry(ut,ti,s)
        call set_document_project_directory(s%document,directory)
        call s%window%resize(1180,740)
        call s%window%show()
        call s%widgets%ribbon_tabs%setCurrentIndex(multipatch_ribbon_tab)
        call QApplication_processEvents()
        do k=1,3
            call construct_studio_primitive(shapes(k),trim(names(k)),[0,0,0]*1.0_rk,[4,3,2]*1.0_rk,kind,id,error,s%document%patches)
            if(len(error)>0)error stop error
            call commit_single_patch_split(kind,1,0.5_rk,neighbor_id,error,catalog=s%document%patches,patch_id=id)
            if(len(error)>0)error stop error
            group%kind=kind
            group%name=trim(names(k))//' pair'
            group%members=[id,neighbor_id]
            group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=neighbor_id,side_b=1)]
            g=0
            call save_multipatch(s%document%multipatches,g,group,error,s%document%patches)
            if(len(error)>0)error stop error
            call refresh_studio_scene(s%document%scene,s%document%patches)
            call rebuild_project_tree(s)
            if(k==3)call check_scene_search()
            call select_multipatch_group(s,g,reveal=.false.)
            call frame_workspace_scene(s)
            before=document_undo_stamp(s%document)
            if(k==1)then
                args=QJsonObject()
                call args%insert('command','multipatch.colors')
                call execute_operation(s,'execute',args,result)
                call check('The Assistant runs the registered patch color command',result%boolValue('ok').and.s%join_view%colors)
                call result%delete()
                call args%delete()
                call invoke_command(s,interface_guides_command)
            end if
            call s%surface%update()
            call QApplication_processEvents()
            call QApplication_processEvents()
            if(.not.allocated(s%interface_paths))error stop 'Missing interface paths'
            if(.not.allocated(s%interface_paths(1)%points))error stop 'Missing shared boundary'
            n=size(s%interface_paths(1)%points,2)
            point=s%interface_paths(1)%points(:2,1+n/2)
            ok=workspace_view_hit(s,point(1),point(2)).and.interface_hit(s,point(1),point(2))==1
            ok=ok.and.s%join_view%totals(position_join)==1.and.index(interface_description(s,1),'Verified')>0
            call check(trim(names(k))//' shared boundary is pickable once',ok.and.s%interface_paths(2)%index==0)
            call check(trim(names(k))//' adjacent patches have distinct display colors', &
                s%join_view%color_index(id)/=s%join_view%color_index(neighbor_id))
            s%canvas_gesture%frame_time_ms=0
            call mouse(QEvent_MouseMove,point,Qt_NoButton,Qt_NoButton)
            call check(trim(names(k))//' hover identifies the saved join',s%join_view%hover==1)
            call click(point)
            call check(trim(names(k))//' click exposes the applicable orientation controls',s%join_view%selected==1.and. &
                s%join_bar%row%isVisible().and.(s%join_bar%reverse%isVisible().eqv.(k==2)).and. &
                (s%join_bar%swap%isVisible().eqv.(k==3)).and.(s%join_bar%flip(1)%isVisible().eqv.(k==3)).and. &
                (s%join_bar%flip(2)%isVisible().eqv.(k==3)))
        end do
        call s%join_bar%swap%setChecked(.true.)
        call check('Invalid axis swap preserves the saved join',.not.s%join_bar%swap%isChecked().and.document_undo_stamp(s%document)==before)
        call legend_boxes(s,boxes)
        point=boxes(:2,position_join)+8
        call click(point)
        call check('Legend isolates an order and dismisses the editor',s%join_view%filter==position_join.and.s%join_view%selected==0)
        call click(point)
        call check('Legend restores all orders',s%join_view%filter==0)
        call studio_scene_set_visible(s%document%scene,3,id,.false.,catalog=s%document%patches)
        call s%surface%update()
        call QApplication_processEvents()
        call check('A hidden first member leaves the shared face on its visible neighbor', &
            s%interface_paths(1)%index==0.and.s%interface_paths(2)%index==1)
        call studio_scene_set_visible(s%document%scene,3,id,.true.,catalog=s%document%patches)
        call invoke_command(s,interface_issues_command)
        call check('A connected pair has no issues',s%join_view%mode==show_issues.and.sum(s%join_view%totals)==0.and. &
            len(s%join_view%issue_error)==0.and..not.s%widgets%ribbon%interface_guides_action%isChecked())
        deallocate(group%joins)
        issues%mode=show_issues
        call prepare_interfaces(issues,g,before,s%document%document_revision,group,s%document%multipatches%groups(g)%validation,s%document%patches)
        call check('Matching faces without a saved join are reported separately',issues%totals(unjoined_pair)==1.and.issues%stored==0)
        call invoke_command(s,interface_guides_command)
        call QApplication_processEvents()
        call QApplication_processEvents()
        point=s%interface_paths(1)%points(:2,1+n/2)
        call click(point)
        call check('Inspecting joins leaves history untouched',document_undo_stamp(s%document)==before)
        call s%join_bar%mode%setCurrentIndex(0)
        call check('Editing a join refreshes the legend',s%join_view%totals(free_join)==1.and.document_undo_stamp(s%document)/=before)
        call invoke_command(s,undo_patch_command)
        call check('One Undo restores the original join',s%document%multipatches%groups(g)%definition%joins(1)%continuity==0.and. &
            document_undo_stamp(s%document)==before)
        call check_panel_switches()
        call assembly_finish()
        call batch()
        call shared_texture()
        call construct_studio_primitive(box_shape,'Overlapping neighbor',[2,0,0]*1.0_rk,[2,3,2]*1.0_rk,kind,id,error,s%document%patches)
        if(len(error)>0)error stop error
        group%members=[group%members,id]
        issues=interface_display(mode=show_issues)
        call prepare_interfaces(issues,g,document_undo_stamp(s%document),s%document%document_revision,group, &
            s%document%multipatches%groups(g)%validation,s%document%patches)
        call check('Coincident neighbors make a shared face ambiguous',issues%totals(ambiguous_join)>=2)
        call s%window%delete()
    contains
        subroutine check_panel_switches()
            integer :: mesh
            integer(int64) :: stamp

            call invoke_command(s,show_inspector_command)
            call select_multipatch_group(s,g,reveal=.false.)
            call check('Selecting a multipatch keeps Inspector and closes only the patch plots', &
                s%panels(8)%isVisible().and..not.s%panels(5)%isVisible().and..not.s%panels(6)%isVisible())
            call generate_workspace_mesh(s,[2,2,2],mesh,error,conforming=.true.)
            if(len(error)>0)error stop error
            stamp=document_undo_stamp(s%document)
            call select_multipatch_group(s,g,reveal=.false.)
            call invoke_command(s,show_inspector_command)
            call select_project_mesh(s,mesh)
            call QApplication_processEvents()
            call check('Switching to a mesh leaves Inspector visible and checked', &
                s%selected_mesh==mesh.and.s%panels(8)%isVisible().and.s%panel_actions(8)%isChecked())
            call s%parameters%parameters%click()
            call s%parameters%search%setText('Len')
            call s%window%resize(800,600)
            call QApplication_processEvents()
            call invoke_command(s,toggle_panel_command_base+1)
            call check('A compact Scene temporarily covers Inspector',s%panels(1)%isVisible().and. &
                .not.s%panels(8)%isVisible().and.s%widgets%inspector_requested)
            call invoke_command(s,canvas_command)
            call invoke_command(s,canvas_command)
            call check('Canvas mode preserves the preferred narrow panel',s%panels(1)%isVisible().and. &
                .not.s%panels(8)%isVisible().and.s%widgets%inspector_requested)
            call s%window%resize(1180,740)
            call QApplication_processEvents()
            call check('Widening restores the requested panels and parameter search',s%panels(1)%isVisible().and. &
                s%panels(8)%isVisible().and.s%parameters%page%isVisible().and.s%parameters%search%text()=='Len')
            call invoke_command(s,canvas_command)
            call invoke_command(s,toggle_inspector_command)
            call check('Inspector shortcut leaves canvas mode and reopens the current page',.not.s%canvas_only.and. &
                s%panels(8)%isVisible().and.s%parameters%page%isVisible().and.s%parameters%search%text()=='Len')
            call invoke_command(s,toggle_inspector_command)
            call select_multipatch_group(s,g,reveal=.false.)
            call invoke_command(s,canvas_command)
            call invoke_command(s,canvas_command)
            call check('An explicitly closed Inspector stays closed after canvas mode', &
                .not.s%panels(8)%isVisible().and.document_undo_stamp(s%document)==stamp)
        end subroutine check_panel_switches

        subroutine assembly_finish()
            integer :: a,b
            integer(int64) :: stamp
            logical :: changed
            character(:),allocatable :: problem

            call select_multipatch_group(s,g,reveal=.false.)
            a=group%members(1)
            b=group%members(2)
            call set_studio_material(s%document%scene,3,a,metallic=80)
            stamp=document_undo_stamp(s%document)
            call invoke_command(s,color_command)
            call check('Mixed assembly finishes stay unset in the editor',s%material%active.and.s%material%field(3)%text()=='')
            call s%material%field(3)%setText('37')
            call set_workspace_material(s,changed,problem,roughness=44)
            call check('Refreshing another property keeps the pending edit',s%material%field(3)%text()=='37'.and. &
                s%material%field(4)%text()=='44')
            call s%material%field(3)%setText('')
            associate(entries=>s%document%scene%catalog(3)%entries)
                call check('One finish edit touches both volumes and preserves individual values',changed.and.len(problem)==0.and. &
                    all(entries([a,b])%roughness==44).and.entries(a)%metallic==80.and.entries(b)%metallic==-1)
            end associate
            call invoke_command(s,undo_patch_command)
            associate(entries=>s%document%scene%catalog(3)%entries)
                call check('One Undo restores both volume finishes',document_undo_stamp(s%document)==stamp.and. &
                    all(entries([a,b])%roughness==-1).and.entries(a)%metallic==80)
            end associate
        end subroutine

        subroutine batch()
            use studio_commands, only: translucent_command
            use studio_selection, only: selection_assembly
            use studio_mcp_effects, only: studio_tool_effect,studio_tool_result_effect
            use studio_assistant_results, only: result_history,tool_link,link_t=>result_link
            type(selection_target_t) :: pair(2),mixed(3)
            type(studio_tool_effect) :: effect
            type(result_history) :: history
            type(link_t) :: link
            type(QJsonObject) :: request
            integer(int64) :: stamp
            integer :: a,b
            logical :: matched

            a=group%members(1)
            b=group%members(2)
            pair=[selection_target_t(selection_patch,a,3),selection_target_t(selection_patch,b,3)]
            mixed=[selection_target_t(selection_assembly,g),pair(1),selection_target_t(selection_assembly,2)]
            stamp=document_undo_stamp(s%document)
            call apply_workspace_selection_batch(s,pair,selection_replace)
            call check('Material and translucency are enabled for a patch selection', &
                s%widgets%material_color_action%isEnabled().and.s%widgets%translucent_action%isEnabled())
            if(.not.s%material%active)call invoke_command(s,color_command)
            call check('The batch editor leaves mixed metallic values blank',s%material%active.and.s%material%field(3)%text()=='')

            args=QJsonObject()
            call args%insert('roughness',33)
            call execute_operation(s,'set_material',args,result)
            associate(entries=>s%document%scene%catalog(3)%entries)
                call check('One Assistant edit changes both patches and keeps their other values', &
                    result%boolValue('ok').and.result%intValue('patch_count')==2.and.all(entries([a,b])%roughness==33).and. &
                    entries(a)%metallic==80.and.entries(b)%metallic==-1)
            end associate
            effect=studio_tool_result_effect(s,'set_material',args,result,.true.)
            link=tool_link('set_material',effect)
            call check('The result links to the whole edited selection',size(link%targets)==2.and.effect%undoable)

            ! A successful edit only resolves a failure from the same turn, document, targets and operation.
            link%stamp=stamp
            call link%allow_correction('set_material',args)
            call history%append(link)
            link%stamp=effect%stamp
            matched=history%recovered(1,1,'set_material',args,stamp,link)
            call check('Earlier turns cannot be relabelled',.not.matched)
            matched=history%recovered(1,0,'set_light_source',args,stamp,link)
            call check('Unrelated edits leave the failure visible',.not.matched)
            link%document=link%document+1
            matched=history%recovered(1,0,'set_material',args,stamp,link)
            call check('Another document cannot resolve a failed edit',.not.matched)
            link%document=effect%document_revision
            link%targets(1)%id=0
            matched=history%recovered(1,0,'set_material',args,stamp,link)
            call check('Changing the edit target keeps the failure visible',.not.matched)
            link=tool_link('set_material',effect)
            matched=history%recovered(1,0,'set_material',args,stamp,link)
            call check('A committed correction resolves its original failure',matched)
            matched=history%recovered(1,0,'set_material',args,stamp,link)
            call check('A correction cannot be counted twice',.not.matched)
            call result%delete()
            call invoke_command(s,undo_patch_command)
            call check('One Undo restores both patches after a batch finish',document_undo_stamp(s%document)==stamp.and. &
                all(s%document%scene%catalog(3)%entries([a,b])%roughness==-1))

            call apply_workspace_selection_batch(s,pair,selection_replace)
            call invoke_command(s,translucent_command)
            call check('The translucency shortcut changes all selected patches',all(s%document%scene%catalog(3)%entries([a,b])%opacity==112))
            call invoke_command(s,undo_patch_command)
            call apply_workspace_selection_batch(s,pair,selection_replace)
            call args%remove('roughness')
            call args%insert('reset',.true.)
            call args%insert('face',1)
            call execute_operation(s,'set_material',args,result)
            call check('A face override cannot silently affect a batch',.not.result%boolValue('ok').and. &
                document_undo_stamp(s%document)==stamp.and.result%intValue('selection_count')==2)
            call result%delete()
            call args%remove('face')
            call args%remove('reset')
            call args%insert('roughness',33)
            call apply_workspace_selection_batch(s,[pair(1),selection_target_t(selection_assembly,1)],selection_replace)
            call execute_operation(s,'set_material',args,result)
            call check('An incompatible curve rejects the entire finish',.not.result%boolValue('ok').and. &
                document_undo_stamp(s%document)==stamp.and.s%document%scene%catalog(3)%entries(a)%roughness==-1)
            call result%delete()

            call apply_workspace_selection_batch(s,mixed,selection_replace)
            request=QJsonObject()
            call args%insert('action','create')
            call args%insert('name','Batch')
            call request%insert('command','display.color')
            call request%insert('arguments',args)
            call execute_operation(s,'execute',request,result)
            call check('A shared finish spans surfaces and volumes without duplicating a selected member', &
                result%boolValue('ok').and.result%intValue('patch_count')==4.and. &
                all(s%document%scene%catalog(3)%entries([a,b])%material_id==1).and. &
                all(s%document%scene%catalog(2)%entries(s%document%multipatches%groups(2)%definition%members)%material_id==1))
            call result%delete()
            call request%delete()
            call args%delete()
            call invoke_command(s,undo_patch_command)
            call check('One Undo unlinks the whole mixed selection',document_undo_stamp(s%document)==stamp.and. &
                all(s%document%scene%catalog(3)%entries([a,b])%material_id==0).and. &
                all(s%document%scene%catalog(2)%entries(s%document%multipatches%groups(2)%definition%members)%material_id==0))
        end subroutine

        subroutine shared_texture()
            use studio_ui, only: set_workspace_texture
            use studio_document, only: texture_placement_warning
            use forcad_raster, only: raster_mapping,projection_planar
            type(QJsonObject) :: request,reply,item,texture
            character(:),allocatable :: problem
            integer(int64) :: stamp
            logical :: changed

            call select_multipatch_group(s,g,reveal=.false.)
            call set_workspace_material(s,changed,problem,action='create',name='Joined')
            if(.not.changed)error stop problem
            call set_workspace_texture(s,changed,problem,'Joined',field='u', &
                mapping=raster_mapping(projection=projection_planar,patch_local=.true.))
            if(.not.changed)error stop problem
            call check('Independent patch coordinates flag a possible seam',index(texture_placement_warning(s%document,1),'seam')>0)
            if(.not.s%material%active)call invoke_command(s,color_command)
            call s%material%mode%setCurrentText('Texture')
            stamp=document_undo_stamp(s%document)
            call s%material%texture_frame%setCurrentText('Shared #'//integer_text(neighbor_id))
            call QApplication_processEvents()
            call check('A shared texture follows the chosen member of a volume pair', &
                all(s%document%scene%library%items(1)%anchor==[kind,neighbor_id]).and.len(texture_placement_warning(s%document,1))==0)
            call invoke_command(s,undo_patch_command)
            call check('One Undo restores per-patch mapping',document_undo_stamp(s%document)==stamp.and. &
                all(s%document%scene%library%items(1)%anchor==0))
            request=QJsonObject()
            call request%insert('action','texture')
            call request%insert('name','Joined')
            call request%insert('projection','planar')
            call request%insert('multipatch_id',g)
            call request%insert('anchor_patch',neighbor_id+100)
            call execute_operation(s,'set_material',request,reply)
            call check('A patch outside the multipatch cannot become its anchor', &
                .not.reply%boolValue('ok').and.document_undo_stamp(s%document)==stamp)
            call reply%delete()
            call request%insert('anchor_patch',neighbor_id)
            call execute_operation(s,'set_material',request,reply)
            item=reply%objectValue('material')
            texture=item%objectValue('texture')
            call check('Assistant returns the shared anchor without fixed frame axes',reply%boolValue('ok').and. &
                texture%intValue('anchor_patch')==neighbor_id.and.texture%stringValue('anchor_kind')=='volume'.and. &
                texture%boolValue('anchor_valid').and..not.texture%contains('origin'))
            call texture%delete()
            call item%delete()
            call reply%delete()
            call request%delete()
        end subroutine

        subroutine check_scene_search()
            type(QTreeWidgetItem) :: assembly,member
            integer(int64) :: stamp,undo

            associate(tree=>s%widgets%project_browser)
                stamp=tree%stamp
                undo=document_undo_stamp(s%document)
                assembly=tree%multipatch_branch%child(0)
                member=assembly%child(1)
                call assembly%setExpanded(.false.)
                call tree%search%setText('Curve pair')
                call check('Scene counts the matching groups and retains the full membership', &
                    tree%multipatch_branch%text(1)=='1'.and.assembly%text(1)=='2')
                call tree%search%setText('PAIR')
                call check('A matching multipatch stays compact with its members available', &
                    .not.assembly%isHidden().and..not.assembly%isExpanded().and..not.member%isHidden())
                call tree%filters(1+scene_filter_multipatches)%trigger()
                call check('The active Scene filter is identified by name',tree%filter_clear%text()=='Multipatches')
                call tree%filter_clear%click()
                call check('Clearing a Scene filter preserves the search',tree%filter_mode==scene_filter_all.and.tree%search%text()=='PAIR')
                call tree%search%setText(member%text(0))
                call check('Searching for a member opens its multipatch',assembly%isExpanded().and..not.member%isHidden())
                call tree%search%clear()
                call check('Clearing search restores expansion without rebuilding the tree or editing the project', &
                    .not.assembly%isExpanded().and.tree%multipatch_branch%text(1)=='3'.and. &
                    tree%stamp==stamp.and.document_undo_stamp(s%document)==undo)
            end associate
        end subroutine

        subroutine click(p)
            real(rk),intent(in) :: p(2)
            call mouse(QEvent_MouseButtonPress,p,Qt_LeftButton,Qt_LeftButton)
            call mouse(QEvent_MouseButtonRelease,p,Qt_LeftButton,Qt_NoButton)
            call QApplication_processEvents()
        end subroutine
        subroutine mouse(event_type,p,button,buttons)
            integer,intent(in) :: event_type,button,buttons
            real(rk),intent(in) :: p(2)
            type(QMouseEvent) :: event
            logical :: delivered
            event=QMouseEvent(event_type,p(1),p(2),button,buttons=buttons)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            call event%delete()
        end subroutine
        subroutine check(name,result)
            character(*),intent(in) :: name
            logical,intent(in) :: result
            call ut%test(ti)%check(name=name,group='studio_widgets',res=result,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine

    subroutine check_lattice_coordinates(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: s
        type(coordinate_frame) :: f
        type(multipatch_draft) :: group
        type(viewport_camera) :: camera
        character(:),allocatable :: error
        real(rk),parameter :: tol=1.0e-10_rk
        real(rk),allocatable :: handles(:,:),mapped(:,:)
        real(rk) :: xyz(3),shift(3),start(3),finish(3),screen(3),motion(2)
        integer(int64) :: stamp,revision
        integer :: kind,id,other,g,axis,i,seam
        logical :: ok

        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call set_document_project_directory(s%document,directory)
        call check_canvas_primitives(ut,ti,s)
        s%document%model_unit=unit_cm
        s%document%display_unit=unit_mm
        call make_coordinate_frame([3,4,5]*1.0_rk,[1,0,1]*1.0_rk,[-1,0,1]*1.0_rk,f,ok)
        if(.not.ok.or..not.s%document%frames%append('Flange',f))error stop 'Tilted lattice frame'
        call construct_studio_primitive(box_shape,'Flange block',[1,-2,3]*1.0_rk,[4,2,2]*1.0_rk,kind,id,error,s%document%patches,frame=f)
        if(len(error)>0)error stop error
        call commit_single_patch_split(kind,1,0.5_rk,other,error,catalog=s%document%patches,patch_id=id)
        if(len(error)>0)error stop error
        group%kind=kind
        group%name='Joined flange'
        group%members=[id,other]
        group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
        g=0
        call save_multipatch(s%document%multipatches,g,group,error,s%document%patches)
        if(len(error)>0)error stop error
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call select_multipatch_group(s,g,reveal=.false.)
        call check_joined_knot_changes(ut,ti,s,id,other)
        call check_linked_refinement(ut,ti,s,g,[id,other])
        call check_live_mesh(ut,ti,s,g)
        call check_transform_coordinates(ut,ti,s,g,f,[id,other])
        call check_affine_alignment(ut,ti,s,g,f,[id,other])
        stamp=document_undo_stamp(s%document)
        call invoke_command(s,deform_command)
        if(.not.allocated(s%deformation%draft))error stop 'Cannot open lattice controls'
        call QApplication_processEvents()
        call s%surface%resize(960,720)
        call frame_workspace_scene(s)
        if(.not.prepare_camera(s,camera))error stop 'Lattice camera unavailable'

        associate(e=>s%deformation)
            ok=e%coordinates%currentText()=='Flange'.and.e%coordinates%count()==2.and.e%drag_constraint%currentIndex()==0
            ok=ok.and.norm2(e%displayed(:3)-[10,-20,30])<tol
            call ut%test(ti)%check(name='Handles open in the fitted frame and display millimeters',group='studio_widgets',res=ok,expected=.true.)
            ti=ti+1

            call e%pin%setChecked(.true.)
            screen=project_vertex(camera,e%draft%original(1,:))
            call press_lattice(s,screen(1),screen(2))
            call e%pin%setChecked(.false.)
            handles=e%handles
            call e%mode%setCurrentIndex(1)
            call e%field(3)%setText('35')
            shift=0.5_rk*f%axes(:,3)
            ok=e%draft%pinned(1).and.all(e%draft%mapped(1,:)==e%draft%original(1,:))
            do i=1,3
                ok=ok.and.norm2(e%handles(i,:)-handles(i,:)-shift)<tol
            end do
            seam=e%draft%members(2)%first
            ok=ok.and.all(e%handles(4:,:)==handles(4:,:)).and.norm2(e%draft%mapped(2,:)-e%draft%original(2,:)-shift)<tol
            ok=ok.and.norm2(e%draft%mapped(seam,:)-e%draft%mapped(2,:))<tol
            call ut%test(ti)%check(name='A 5 mm local Z U-row move carries the joined corner and keeps the picked pin', &
                group='studio_widgets',res=ok,expected=.true.)
            ti=ti+1

            handles=e%handles
            mapped=e%draft%mapped
            revision=e%revision
            s%document%frames%active=0
            call e%coordinates%setCurrentIndex(1)
            ok=e%coordinates%currentText()=='World'.and.norm2(e%displayed(:3)-10*handles(1,:))<tol
            call e%coordinates%setCurrentIndex(0)
            ok=ok.and.norm2(e%displayed(:3)-[10,-20,35])<tol.and.all(e%handles==handles).and.all(e%draft%mapped==mapped)
            ok=ok.and.e%revision==revision.and.e%draft%pinned(1).and.document_undo_stamp(s%document)==stamp
            call e%coordinates%setCurrentIndex(1)
            call e%field(1)%setText(number_text(e%displayed(1)+2.5_rk))
            ok=ok.and.norm2(e%handles(1,:)-handles(1,:)-[0.25_rk,0.0_rk,0.0_rk])<tol
            call e%coordinates%setCurrentIndex(0)
            ok=ok.and.norm2(e%displayed(:3)-10*f%point_to_local(e%handles(1,:)))<tol
            call ut%test(ti)%check(name='World and captured coordinates edit the same draft after the working frame changes', &
                group='studio_widgets',res=ok,expected=.true.)
            ti=ti+1

            call e%mode%setCurrentIndex(0)
            ok=.true.
            do axis=1,3
                call e%drag_constraint%setCurrentIndex(axis)
                start=project_vertex(camera,e%handles(1,:))
                call press_lattice(s,start(1),start(2))
                xyz=e%handles(e%active,:)
                finish=project_vertex(camera,xyz+0.125_rk*f%axes(:,axis))
                motion=finish(:2)-start(:2)
                ! A perpendicular pointer component must have no effect on constrained movement.
                motion=motion+0.25_rk*[-motion(2),motion(1)]
                call drag_lattice(s,start(1)+motion(1),start(2)+motion(2))
                ok=ok.and.norm2(e%handles(e%active,:)-xyz-0.125_rk*f%axes(:,axis))<tol
            end do
            call e%drag_constraint%setCurrentIndex(0)
            start=project_vertex(camera,e%handles(e%active,:))
            call press_lattice(s,start(1),start(2))
            call drag_lattice(s,start(1)+11,start(2)-7)
            finish=project_vertex(camera,e%handles(e%active,:))
            ok=ok.and.norm2(finish-start-[11,-7,0])<tol
            call ut%test(ti)%check(name='X Y Z constraints follow each tilted axis and free drag follows the screen', &
                group='studio_widgets',res=ok,expected=.true.)
            ti=ti+1

            s%document%frames%active=s%document%frames%index_of('Flange')
            call look_normal_to_frame(s)
            if(.not.prepare_camera(s,camera))error stop 'End-on lattice camera unavailable'
            call e%drag_constraint%setCurrentIndex(3)
            handles=e%handles
            start=project_vertex(camera,handles(1,:))
            call press_lattice(s,start(1),start(2))
            call drag_lattice(s,start(1)+12,start(2)+7)
            ok=all(e%handles==handles).and..not.e%drag.and.document_undo_stamp(s%document)==stamp
            call ut%test(ti)%check(name='An end-on drag leaves the preview and document intact',group='studio_widgets',res=ok,expected=.true.)
            ti=ti+1
        end associate
        call close_deformation_controls(s)
        call check_control_drag_coordinates(ut,ti,s,g,f)
        call check_canvas_construction(ut,ti,s)
        call check_direct_assembly(s)
        call s%window%delete()
    end subroutine

    subroutine viewport(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: w
        type(coordinate_frame) :: f
        real(rk),parameter :: tol=1.0e-8_rk
        real(rk) :: lo(3),hi(3)
        integer :: box
        logical :: valid_frame
        call initialize_state(w)
        call build_ui(w,empty_document=.true.)
        call set_document_project_directory(w%document,directory)
        call w%window%resize(1200,800)
        call w%window%show()
        call QApplication_processEvents()
        w%document%model_unit=unit_cm
        w%document%display_unit=unit_mm
        call inline_units()
        call make_coordinate_frame([3,4,5]*1.0_rk,[1,0,1]*1.0_rk,[-1,0,1]*1.0_rk,f,valid_frame)
        if(.not.valid_frame.or..not.w%document%frames%append('Tilted',f))error stop 'Viewport working frame'
        w%document%frames%active=w%document%frames%index_of('Tilted')
        call look_normal_to_frame(w)
        w%snap_enabled=.false.
        call quality_controls()
        call inline_grid_spacing()
        call compact_tool_row()
        call linked_dimensions()
        call inline_rectangle()
        call inline_sections()
        call exact_box()
        call camera_controls()
        call edit_material()
        call ribbon_copies()
        call inline_scene_rename()
        call measure_and_isolate()
        call compact_workspace()
        call exact_patch_inputs()
        call patch_refinement()
        call ruler_sections()
        call lattice_drags()
        call circle_weight()
        call pattern_copies()
        call profile_corners()
        call project_loading()
        call viewport_actions()
        call compact_status()
        call reset_controls()
        call w%window%delete()
    contains
        subroutine reset_controls()
            type(c_ptr) :: ribbon,header

            ribbon=w%widgets%ribbon_tabs%ptr
            header=w%inspector%headers(1)%ptr
            w%zoom=2.0_rk
            call invoke_command(w,reset_controls_command)
            call check('Reset restores the view and retains the native controls',abs(w%zoom-1.0_rk)<tol.and. &
                c_associated(ribbon,w%widgets%ribbon_tabs%ptr).and.c_associated(header,w%inspector%headers(1)%ptr))
        end subroutine

        subroutine inline_units()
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
                call check('Status and ribbon share one unit edit and one Undo',ok.and..not.u%active.and.document_undo_stamp(d)==before)
            end associate
        end subroutine
        subroutine viewport_actions()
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
            call check('Viewport, ribbon and Scene register each shared action once',ok)
            call w%command_ribbon%findChild('studioViewFitSceneButton',ribbon_fit)
            fit=w%widgets%viewport_fit%defaultAction()
            other=ribbon_fit%defaultAction()
            call check('Both Fit all buttons use the same shortcut and action',fit%serial==other%serial.and. &
                fit%shortcut()=='F'.and.w%widgets%ribbon%view_fit_action%shortcut()=='Shift+F')
            call w%widgets%area_selection_actions(1)%trigger()
            ok=w%area_selection_tool==area_box.and..not.w%widgets%ribbon%select_action%isChecked()
            ok=ok.and.index(status_hint_text(w%widgets%viewport_pick),'Box')>0
            call w%widgets%ribbon%select_action%trigger()
            call check('Selection mode and viewport hint follow the ribbon',ok.and.w%widgets%ribbon%select_action%isChecked().and. &
                .not.w%widgets%area_selection_actions(1)%isChecked().and.index(status_hint_text(w%widgets%viewport_pick),'Click')>0)
            call w%widgets%snap_mode_actions(grid_snap)%trigger()
            call w%widgets%control_drag_actions(3)%trigger()
            ok=w%widgets%viewport_snap%isChecked().and.w%widgets%snap_mode_actions(grid_snap)%isChecked().and. &
                w%widgets%control_drag_actions(3)%isChecked().and..not.w%widgets%control_drag_actions(0)%isChecked()
            call w%widgets%viewport_snap%click()
            ok=ok.and..not.w%snap_enabled.and.w%widgets%snap_mode_actions(1)%isChecked()
            call w%widgets%viewport_snap%click()
            call check('The snap button restores the target without changing the drag constraint',ok.and.w%snap_enabled.and. &
                w%snap_target==grid_snap.and.w%control_constraint==3.and.w%widgets%snap_mode_actions(grid_snap)%isChecked())
        end subroutine

        subroutine compact_status()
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
                call check('Scene counts are read-only when nothing is selected',summary%isVisible().and..not.s%context%isVisible())
                call s%setSelection('Control point 12 · XYZ (0, 1, 2) · Weight 0.75 · Upper housing','Control point 12')
                call s%setAssistantActivity('Assistant · Editing the project','1:32',.false.)
                call check('Compact activity and selection both keep useful captions',s%context%isVisible().and. &
                    index(s%context%text(),'12')>0.and.s%assistant%isVisible().and.index(s%assistant%text(),'1:32')>0)
                call s%setAssistantActivity('Assistant · Waiting for approval','1:32',.true.)
                call s%showMessage(warning,warning=.true.)
                call QApplication_processEvents()
                anchor=s%performance%x()
                ok=index(guidance%text(),'Choose two matching')==1.and.guidance%accessibleDescription()==warning
                ok=ok.and.guidance%textWidth(guidance%text())<=guidance%width()
                ok=ok.and.s%assistant%isVisible().and.index(s%assistant%text(),'Review')>0
                if(s%context%isVisible())ok=ok.and.len_trim(s%context%text())>0.and.s%context%text()/='…'
                call check('Warnings take priority without a blank selection button',ok.and.s%messages%x()+s%messages%width()<=s%widget%width())
                call w%window%findChild('studioProgressValue',value)
                height=w%surface%height()
                call system_clock(now,rate)
                call s%beginProgress(progress_project,'Reading project geometry and connected meshes',job,started=now-rate)
                call s%updateProgress(job,42)
                call s%refreshProgress()
                call QApplication_processEvents()
                call check('Compact progress preserves warnings, viewport height and the performance position', &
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
                call check('Messages opens on the latest entry and marks warnings read',history%isVisible().and. &
                    scroll%maximum()>0.and.scroll%value()==scroll%maximum().and.index(history%toPlainText(),'Completed step 36')>0.and. &
                    index(s%messages%text(),'1')==0)
                call scroll%setValue(2)
                call s%showMessage('Another entry')
                call QApplication_processEvents()
                ok=scroll%value()==2
                call s%close_drawer%click()
                call s%messages%click()
                call QApplication_processEvents()
                call check('Reading position survives updates and reopening returns to the latest message', &
                    ok.and.scroll%value()==scroll%maximum().and.index(history%toPlainText(),'Another entry')>0)
                call s%close_drawer%click()
                call s%restoreLog(saved)
            end associate
        end subroutine

        subroutine project_loading()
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
            call check('A redraw reports timing and cache size without enabling an option',performance%isVisible().and. &
                index(performance%text(),' fps')>0.and.index(performance%text(),' ms · Cache ')>0.and.index(performance%text(),' MiB')>0)
            anchor=performance%x()
            guidance=w%status%currentMessage()
            ! Finish progress from prior viewport work before testing the delay in isolation.
            call w%status%clearProgress()
            call w%status%beginProgress(progress_frame,'Drawing view',frame)
            call w%status%refreshProgress()
            call check('A short frame does not flash progress',.not.progress%isVisible())
            call system_clock(now,rate)
            call w%status%beginProgress(progress_project,'Opening project',job,started=now-rate)
            call w%status%updateProgress(job,37)
            call w%status%refreshProgress()
            call check('Opening progress occupies the status bar alongside guidance',progress%isVisible().and.progress%value()==37.and. &
                w%status%currentMessage()==guidance.and.progress%accessibleName()=='Opening project')
            call w%status%setAssistantActivity('Assistant · Editing the project',elapsed='1:32')
            call QApplication_processEvents()
            call check('Progress and Assistant activity keep performance anchored on the right', &
                performance%isVisible().and.performance%x()==anchor.and.performance%x()>w%status%assistant%x())
            call w%status%setAssistantActivity('',elapsed='')
            call w%status%updateProgress(job,label='Reading meshes')
            call w%status%refreshProgress()
            call check('Unknown work has no estimated percentage',progress%maximum()==0.and.progress%accessibleName()=='Reading meshes')
            old=frame
            call w%status%beginProgress(progress_frame,'Drawing view',frame,started=now-rate)
            call w%status%updateProgress(frame,62)
            call w%status%updateProgress(old,98)
            call w%status%endProgress(old)
            call w%status%refreshProgress()
            call check('The foreground task keeps priority',w%status%activeProgress()==progress_project)
            call w%status%endProgress(job)
            call check('Finishing a job defers range changes and disables stale cancellation', &
                progress%maximum()==0.and.w%status%activeProgress()==0)
            call w%status%refreshProgress()
            call check('A new frame survives stale progress and completion',progress%value()==62.and.w%status%activeProgress()==progress_frame)
            call w%status%beginProgress(progress_trace,'Tracing',job,cancellable=.true.,started=now-rate)
            call w%status%updateProgress(job,25,detail='4 / 16 samples')
            call w%status%refreshProgress()
            call check('A cancellable trace exposes sample counts',w%status%cancel_progress%isVisible().and. &
                index(progress%accessibleDescription(),'4 / 16 samples')>0)
            call w%status%clearProgress()
            call w%status%updateProgress(frame,83)
            call w%status%refreshProgress()
            call check('Old jobs cannot reappear in another tab',.not.progress%isVisible().and..not.w%status%cancel_progress%isVisible())

            call reset_project_document(source,.false.)
            do i=1,n
                write(names(i),'(a,i0)') 'Panel ',i
                call stage_studio_primitive(rectangle_shape,[i,0,0]*1.0_rk,[1,1,0]*1.0_rk,patches(i),error)
                if(len(error)>0)error stop error
            end do
            call publish_native_patches(patches,names,kind,last,error,record=.false.,catalog=source%patches)
            if(len(error)>0)error stop error
            call studio_scene_set_visible(source%scene,kind,last-1,.false.,source%patches)
            path=directory//'batch.fcad'
            call save_project_document(source,path,error)
            if(len(error)>0)error stop error
            call open_project_tab(w,path,error)
            if(len(error)>0)error stop error
            associate(rows=>w%document%scene%catalog(kind)%entries)
                call check('Batched project reads preserve order and visibility',size(rows)==last.and.rows(last)%patch%valid.and. &
                    .not.rows(last-1)%visible.and.single_patch_name(kind,last,w%document%patches)==names(n).and. &
                    all(rows(last)%patch%points==source%scene%catalog(kind)%entries(last)%patch%points))
            end associate
            tab=w%project_tabs%active
            before=w%document%document_revision
            path=directory//'bad-trailer.fcad'
            call save_project_document(source,path,error)
            if(len(error)>0)error stop error
            open(newunit=unit,file=path,access='stream',form='unformatted',position='append',action='write')
            write(unit) 'x'
            close(unit)
            call open_project_tab(w,path,error)
            call check('A late read error keeps the active project and releases the window',len(error)>0.and. &
                w%project_tabs%active==tab.and.w%document%document_revision==before.and.w%window%isEnabled().and. &
                .not.w%project_io_busy.and..not.progress%isVisible())
            call invoke_command(w,home_command)
            call QApplication_processEvents()
            call check('Home keeps Messages and hides viewport performance',w%home_active.and. &
                messages%isVisible().and..not.performance%isVisible())
            call invoke_command(w,resume_project_command)
            call QApplication_processEvents()
            call check('Resume restores performance directly before Messages',.not.w%home_active.and.performance%isVisible().and. &
                performance%x()>w%status%unit_button%x().and.performance%x()+performance%width()<=messages%x())
        end subroutine project_loading

        subroutine compact_tool_row()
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
            call check('Compact tools keep the exit fixed and reset scrolling when switching shapes', &
                ok.and.document_undo_stamp(w%document)==before)
            call w%window%resize(1200,800)
            call QApplication_processEvents()
            call QApplication_processEvents()
        end subroutine

        subroutine inline_grid_spacing()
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
                call key(field,Qt_Key_Return)
                call check('Spacing rejects zero without dismissing the inline editor',ok.and.field%isVisible().and.w%grid_spacing==initial)
                call field%setText('1.25')
                call key(field,Qt_Key_Return)
                ok=.not.field%isVisible().and.abs(w%grid_spacing-0.125_rk)<tol
                call invoke_command(w,grid_spacing_command)
                call field%setText('20')
                call key(field,Qt_Key_Escape)
                call check('Grid spacing uses display units and Esc leaves the previous setting',ok.and..not.field%isVisible().and. &
                    abs(w%grid_spacing-0.125_rk)<tol.and.document_undo_stamp(w%document)==before.and.w%columns%y()==top)
            end associate
            call set_workspace_grid_spacing(w,initial)
        end subroutine

        subroutine quality_controls()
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
                call check('Viewport settings use the existing row without shifting panels', &
                    c%quality_bar%isVisible().and..not.w%frame_row%isVisible().and.w%columns%y()==top.and.w%columns%height()==height)
                call c%spacing%setText('2.25')
                call c%tolerance%setText('0.075')
                call c%antialiasing%setCurrentIndex(3)
                call check('Numeric sampling settings apply to the viewport', &
                    w%viewport_quality%spacing==2.25_rk.and.w%viewport_quality%tolerance==0.075_rk.and.viewport_sample_count(w)==8)
                call c%adaptive%click()
                call c%render_aa%setCurrentIndex(4)
                w%display%render=.true.
                ok=viewport_sample_count(w)==16
                w%display%render=.false.
                call check('Model and Render keep independent antialiasing and preserve disabled tolerance', &
                    ok.and..not.c%adaptive%isChecked().and..not.c%tolerance%isEnabled().and.viewport_sample_count(w)==8.and.c%tolerance%text()=='0.075')
                call c%spacing%setText('0')
                call check('Invalid spacing leaves the previous quality intact',w%viewport_quality%spacing==2.25_rk)
                args=QJsonObject()
                result=QJsonObject()
                call args%insert('spacing_px',3.5_rk)
                call args%insert('samples_per_pixel',3)
                call set_workspace(w,args,result,error)
                call check('Unsupported antialiasing rejects the entire workspace edit', &
                    len(error)>0.and.w%viewport_quality%spacing==2.25_rk.and.viewport_sample_count(w)==8)
                call args%insert('samples_per_pixel',64)
                call args%insert('target_fps',0.0_rk)
                call set_workspace(w,args,result,error)
                call check('Invalid FPS rejects the entire edit',len(error)>0.and.viewport_sample_count(w)==8)
                call args%insert('target_fps',48.0_rk)
                call args%insert('auto_fps',.true.)
                call args%insert('adaptive',.true.)
                call set_workspace(w,args,result,error)
                workspace=result%objectValue('workspace')
                call check('Assistant and ribbon share numeric settings',len(error)==0.and. &
                    workspace%boolValue('auto_fps').and.c%auto_fps%isChecked().and. &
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
                call check('Auto FPS affects only navigation and restores exact editing',ok.and.viewport_sample_count(w)==64)
                w%control_dragging=.false.
                call c%auto_fps%click()
                call check('Disabling Auto FPS clears feedback',.not.w%viewport_quality%auto_fps.and.w%navigation_scale==1.0_rk)
                w%display%render=render
                call set_viewport_quality(w,previous)
                call w%widgets%ribbon_tabs%setCurrentIndex(project_ribbon_tab)
                call QApplication_processEvents()
                call check('Leaving View restores the working frame without an Undo step', &
                    w%frame_row%isVisible().and..not.c%quality_bar%isVisible().and.document_undo_stamp(w%document)==before)
                call invoke_command(w,interaction_options_command)
                call QApplication_processEvents()
                call c%option_input(2)%setText('1.25')
                call c%option_input(4)%setText('55')
                call check('Navigation options share the contextual row',c%options_bar%isVisible().and. &
                    w%options%value(opt_zoom)==1.25_rk.and.w%options%value(opt_minimum)==55.and. &
                    w%columns%y()==top.and.w%columns%height()==height)
                call c%option_input(2)%setText('0')
                call check('Invalid zoom retains the last valid value',w%options%value(opt_zoom)==1.25_rk.and. &
                    c%options_bar%boolProperty('invalidInput'))
                call invoke_command(w,snap_options_command)
                call c%option_input(1)%setText('7.5')
                call c%option_input(2)%setText('0.025')
                call check('Snap settings edit both transform increments',w%options%value(opt_rotate)==7.5_rk.and. &
                    w%options%value(opt_scale)==0.025_rk.and..not.c%option_input(4)%isVisible())
                call invoke_command(w,appearance_options_command)
                call c%option_input(3)%setText('35')
                call c%options_group%setCurrentIndex(4)
                call c%option_input(1)%setText('#A0C0D0')
                call check('Edge controls change independently',w%options%value(opt_edge_alpha)==35.and. &
                    w%options%value(opt_mesh_color)==int(z'A0C0D0'))
                call c%option_input(1)%setText('auto')
                args=QJsonObject()
                result=QJsonObject()
                settings=QJsonObject()
                call settings%insert('background_top','#112233')
                call settings%insert('grid_divisions',0)
                call args%insert('view_options',settings)
                call set_workspace(w,args,result,error)
                call check('Invalid viewport edits are atomic',len(error)>0.and.w%options%value(opt_top)==previous_options%value(opt_top))
                call settings%insert('grid_divisions',9)
                call args%insert('view_options',settings)
                call settings%delete()
                call set_workspace(w,args,result,error)
                workspace=result%objectValue('workspace')
                settings=workspace%objectValue('view_options')
                call check('Assistant returns the active viewport style',len(error)==0.and. &
                    settings%stringValue('background_top')=='#112233'.and.settings%stringValue('mesh_color')=='auto'.and. &
                    w%options%value(opt_grid_count)==9.and.document_undo_stamp(w%document)==before)
                call settings%delete()
                call workspace%delete()
                call result%delete()
                call args%delete()
                call c%options_group%setCurrentIndex(c%options_group%count()-1)
                call c%axis_labels%click()
                call check('Axes label switch is independent of axis size',c%axis_labels%isVisible().and. &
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
                    call check('Choose working frame restores the inline selector from canvas and a hidden frame row', &
                        ok.and.w%document%frames%active==1.and.selector%currentText()=='Tilted')
                end associate
                call w%widgets%ribbon_tabs%setCurrentIndex(project_ribbon_tab)
            end associate
        end subroutine

        subroutine linked_dimensions()
            type(single_patch_controls) :: controls
            integer(int64) :: before,created,edited,unrelated,prior
            type(QHeaderView) :: rows
            type(QTableWidgetItem) :: cell
            type(QLineEdit) :: field
            type(QRect) :: rect
            type(QPoint) :: center
            real(rk) :: pos(2)
            integer :: i,row
            real(rk) :: xyz(3)
            integer :: profile,solid,width,length,circle
            logical :: ok

            before=document_undo_stamp(w%document)
            call invoke_command(w,primitive_command+circle_shape)
            call w%tool%dimension_input(1)%setText('Radius = 1 mm + 2 mm')
            call finish_canvas_construction(w)
            circle=w%live_scene%variant
            unrelated=w%document%patches%patch_revision(1,circle)
            call invoke_command(w,primitive_command+rectangle_shape)
            associate(t=>w%tool)
                call t%dimension_input(1)%setText('Radius = 20 mm')
                call check('A duplicate parameter does not overwrite the first feature',.not.t%ready.and.unrelated>0)
                call t%dimension_input(1)%setText('Width = 20 mm')
                call t%dimension_input(2)%setText('Length = 2*Width')
                ok=t%ready
                call key(t%dimension_input(2),Qt_Key_Return)
            end associate
            profile=w%live_scene%variant
            associate(c=>w%document%patches,v=>w%parameters)
                if(c%linked_feature(2,profile)==0)error stop 'Expected a linked rectangle'
                width=c%design%model%id('Width')
                length=c%design%model%id('Length')
                call w%inspector%edit_parameters%click()
                call QApplication_processEvents()
                rows=v%table%verticalHeader()
                call check('Live expressions create a tilted rectangle in display units', &
                    ok.and.width>0.and.length>0.and.v%feature==c%linked_feature(2,profile))
                call check('Edit parameters filters unrelated drivers and keeps the table editable', &
                    v%page%isVisible().and.rows%isSectionHidden(0).and..not.rows%isSectionHidden(1).and..not.v%quantity%isVisible())
                row=findloc(v%ids,length,dim=1)-1
                call v%table%setCurrentCell(row,1)
                cell=v%table%item(row,1)
                ok=cell%text()=='2*Width'
                cell=v%table%item(row,2)
                call check('The shared editor distinguishes references and shows their drivers', &
                    ok.and.index(v%caption%text(),'Derived')>0.and.cell%text()=='40 mm'.and. &
                    index(v%detail%text(),'Uses Width')>0)
                call v%search%setText('Len')
                call v%scope%setCurrentIndex(2)
                call v%parameters%click()
                call v%inspect%click()
                call v%parameters%click()
                call check('Inspector tabs preserve the search, role, linked feature and selection', &
                    v%search%text()=='Len'.and.v%scope%currentIndex()==2.and.v%feature==c%linked_feature(2,profile).and. &
                    v%selected==length.and.v%parameters%isChecked().and.rows%isSectionHidden(1))
                call v%show_all%click()
                call check('Clearing the feature filter keeps the other parameter filters',v%feature==0.and. &
                    v%search%text()=='Len'.and.v%scope%currentIndex()==2.and.rows%isSectionHidden(0).and..not.rows%isSectionHidden(row))
                call v%search%clear()
                call v%scope%setCurrentIndex(0)
                call check('The project table includes unrelated parameters after clearing the filters',.not.rows%isSectionHidden(0))
                call v%inspect%click()
                call select_patch(profile,2)
                call invoke_command(w,construction_command+extrude_operation-1)
                prior=document_undo_stamp(w%document)
                call w%tool%value%setText('0')
                call check('A zero live extrusion shows the core message without changing the model', &
                    .not.w%tool%ready.and.w%diagnostic%cause%get_code()==1206.and. &
                    w%status%currentMessage()==w%diagnostic%cause%get_message().and.document_undo_stamp(w%document)==prior)
                call w%tool%value%setText('Depth = 5')
                call check('Correcting a live extrusion clears its diagnostic before publication', &
                    w%tool%ready.and.w%diagnostic%cause%ok.and.document_undo_stamp(w%document)==prior)
                call finish_canvas_construction(w)
                solid=w%live_scene%variant
                created=document_undo_stamp(w%document)
                if(c%linked_feature(3,solid)==0)error stop 'Expected a linked extrusion'
                call select_patch(solid,3)
                associate(tree=>w%widgets%project_browser)
                    do i=1,size(tree%rows)
                        if(tree%rows(i)%branch/=scene_feature_row.or.tree%rows(i)%rank/=3.or.tree%rows(i)%id/=solid)cycle
                        call check('Selecting geometry leaves the linked feature unhighlighted',.not.tree%rows(i)%item%isSelected())
                        call tree%tree%scrollToItem(tree%rows(i)%item)
                        call QApplication_processEvents()
                        rect=tree%tree%visualItemRect(tree%rows(i)%item)
                        center=rect%center()
                        pos=real([center%x,center%y],rk)
                        call mouse(QEvent_MouseButtonPress,pos,Qt_LeftButton,Qt_LeftButton,tree%viewport)
                        call mouse(QEvent_MouseButtonRelease,pos,Qt_LeftButton,Qt_NoButton,tree%viewport)
                        call check('Picking a feature keeps the highlight on its Scene row',tree%rows(i)%item%isSelected())
                        call mouse(QEvent_MouseButtonDblClick,pos,Qt_LeftButton,Qt_LeftButton,tree%viewport)
                        call mouse(QEvent_MouseButtonRelease,pos,Qt_LeftButton,Qt_NoButton,tree%viewport)
                        exit
                    end do
                end associate
                call check('Opening the extrusion in Scene shows inherited dimensions in the same editor', &
                    v%feature==c%linked_feature(3,solid).and.v%page%isVisible().and.abs(volume_of(solid)-4)<tol)
                call invoke_command(w,inspect_design_command)
                call check('Model Parameters clears the feature filter',v%feature==0.and..not.rows%isSectionHidden(0))
                call v%inspect%click()
                call w%inspector%edit_parameters%click()
                call check('An extrusion inherits both rectangle dimensions and its own depth', &
                    rows%isSectionHidden(0).and.all(v%inputs([width,length,c%design%model%id('Depth')])))
                row=findloc(v%ids,width,dim=1)-1
                call v%table%setCurrentCell(row,1)
                ok=index(v%detail%text(),'Length')>0
                call v%table%setFocus()
                call QApplication_processEvents()
                call v%table%edit(row,1)
                call QApplication_processEvents()
                call v%table%findChild('studioExpression',field)
                if(field%isNull())error stop 'Expected an inline expression editor'
                call field%setText('2*')
                call v%fx%setCurrentIndex(1)
                call check('Functions go into the active table cell without committing it',field%text()=='2*sin()'.and. &
                    field%intProperty('cursorPosition')==6.and.document_undo_stamp(w%document)==created)
                call field%setText('30')
                call key(field,Qt_Key_Return)
                call QApplication_processEvents()
                cell=v%table%item(row,1)
                edited=document_undo_stamp(w%document)
                call check('Editing a driver rebuilds the linked profile and volume together', &
                    ok.and.edited/=created.and.abs(volume_of(solid)-9)<tol)
                call read_single_patch_controls(3,controls,solid,c)
                lo=huge(1.0_rk)
                hi=-lo
                do i=1,size(controls%points,2)
                    xyz=f%point_to_local(controls%points(:,i))
                    lo=min(lo,xyz)
                    hi=max(hi,xyz)
                end do
                call check('The edited solid spans 30 by 60 by 5 mm on the original tilted axes', &
                    norm2(hi-lo-[3.0_rk,6.0_rk,0.5_rk])<tol)
                call check('An unrelated circle keeps its native revision',c%patch_revision(1,circle)==unrelated)
                call cell%setText('10 deg')
                call check('An angle cannot replace a length',document_undo_stamp(w%document)==edited.and.abs(volume_of(solid)-9)<tol)
                call cell%setText('Length')
                call check('A cycle preserves geometry and history', &
                    document_undo_stamp(w%document)==edited.and.abs(volume_of(solid)-9)<tol)
                call cell%setText('30 mm')
                call check('An unchanged driver creates no history',document_undo_stamp(w%document)==edited)
                call invoke_command(w,undo_patch_command)
                call check('One Undo restores both linked patches and their dimensions', &
                    document_undo_stamp(w%document)==created.and.abs(volume_of(solid)-4)<tol.and.c%linked_feature(3,solid)>0)
                call invoke_command(w,redo_patch_command)
                call check('Redo replays the dimension and both native results', &
                    abs(volume_of(solid)-9)<tol.and.c%linked_feature(3,solid)>0)
                call select_patch(solid,3)
                cell=v%table%item(findloc(v%ids,length,dim=1)-1,1)
                call cell%setText('3*Width')
                call check('Explicitly editing a reference changes its relation',abs(volume_of(solid)-13.5_rk)<tol)
                call invoke_command(w,undo_patch_command)
                call check('Undo restores the linked expression',abs(volume_of(solid)-9)<tol)
                call select_patch(solid,3)
                call v%inspect%click()
                call w%inspector%detach_feature%click()
                call check('Inspector detaches a solid without changing its volume', &
                    c%linked_feature(3,solid)==0.and..not.w%inspector%dimension_card%isVisible().and.abs(volume_of(solid)-9)<tol)
                call invoke_command(w,undo_patch_command)
                call check('Undo restores the selected solid and its Inspector drivers', &
                    c%linked_feature(3,solid)>0.and.w%inspector%dimension_card%isVisible())
                call linked_lattice(solid)
                call invoke_command(w,undo_patch_command)
                call invoke_command(w,undo_patch_command)
                call invoke_command(w,undo_patch_command)
                call invoke_command(w,undo_patch_command)
                call check('Undoing creation releases the parameter names', &
                    document_undo_stamp(w%document)==before.and.c%design%model%definition_count()==0)
            end associate
        end subroutine

        subroutine linked_lattice(solid)
            use studio_viewport_deformation, only: linked_lattice_page
            use studio_units, only: model_length
            use studio_project_file, only: open_project_document
            use studio_fortran_export, only: export_project_fortran
            use studio_document, only: clear_document_history
            use studio_parametric, only: edit_dimension
            use studio_operations, only: execute_operation
            integer,intent(in) :: solid
            type(studio_document_t) :: loaded
            type(single_patch_controls) :: source,original,copy
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result
            integer(int64) :: before
            character(:),allocatable :: error
            logical :: changed
            integer :: id,lift

            call select_patch(solid,3)
            call read_single_patch_controls(3,original,solid,w%document%patches)
            before=document_undo_stamp(w%document)
            call invoke_command(w,deform_command)
            associate(e=>w%deformation)
                call e%page%setCurrentIndex(linked_lattice_page)
                call e%index%setValue(1)
                call e%mode%setCurrentIndex(1)
                call e%field(3)%setText('Lift = 1 mm')
                call e%field(4)%setText('2 mm')
                call e%linked_copy%click()
                call check('A lattice weight rejects length units without an edit',allocated(e%draft).and. &
                    document_undo_stamp(w%document)==before.and.w%document%patches%design%model%id('Lift')==0)
                call e%field(4)%setText('Tension = 1.5')
                call e%linked_copy%click()
            end associate
            id=solid+1
            if(w%document%patches%linked_feature(3,id)==0)error stop 'Expected a linked lattice output'
            call read_single_patch_controls(3,source,solid,w%document%patches)
            call read_single_patch_controls(3,copy,id,w%document%patches)
            call check('A linked U row changes only the new copy',all(source%points==original%points).and. &
                count(any(abs(copy%points-source%points)>1.0e-10_rk,dim=1))==2)
            call invoke_command(w,undo_patch_command)
            call check('One Undo removes a linked deformation and its drivers',document_undo_stamp(w%document)==before.and. &
                w%document%patches%patch_count(3)==solid.and.w%document%patches%design%model%id('Lift')==0)
            call invoke_command(w,redo_patch_command)
            call check('Redo restores a linked deformation',w%document%patches%linked_feature(3,id)>0)
            call save_project_document(w%document,directory//'linked-lattice.fcad',error)
            if(len(error)>0)error stop error
            call open_project_document(loaded,directory//'linked-lattice.fcad',error)
            if(len(error)>0)error stop error
            call export_project_fortran(loaded,directory//'linked-lattice.f90',error)
            if(len(error)>0)error stop error
            lift=loaded%patches%design%model%id('Lift')
            call check('Reopening preserves a lattice driver and dimensionless weight',lift>0.and. &
                loaded%patches%design%links(loaded%patches%design%model%id('Tension'))%number)
            call edit_dimension(loaded,lift,'2 mm',unit_mm,changed,error)
            if(len(error)>0)error stop error
            call read_single_patch_controls(3,copy,id,loaded%patches)
            call check('Editing a lattice driver regenerates the offset',changed.and. &
                abs(norm2(copy%points(:,1)-source%points(:,1))-model_length(2.0_rk,loaded%model_unit,unit_mm))<1.0e-9_rk)
            call clear_document_history(loaded)
            call invoke_command(w,undo_patch_command)
            call select_patch(solid,3)
            json=QJsonDocument_fromJson('{"linked_copy":{"handle":1,"offset":[0,0,"Width/30"],"weight":1.5}}')
            args=json%object()
            call execute_operation(w,'deform_selection',args,result)
            call check('The Assistant can create a driven single-handle copy',result%boolValue('ok').and. &
                result%intValue('linked_copy')==id.and.w%document%patches%linked_feature(3,id)>0)
            call result%delete()
            call args%delete()
            call json%delete()
            call invoke_command(w,undo_patch_command)
        end subroutine

        real(rk) function volume_of(id)
            integer,intent(in) :: id
            class(*),allocatable :: geometry
            call copy_single_patch_geometry(3,id,geometry,w%document%patches)
            volume_of=-1
            select type(geometry)
            type is(nurbs_volume)
                call geometry%cmp_volume(volume_of)
            end select
        end function

        subroutine inline_rectangle()
            type(single_patch_controls) :: c
            integer(int64) :: before
            real(rk) :: pos(3)
            integer :: i,panel_top,panel_height
            logical :: ok

            before=document_undo_stamp(w%document)
            call QApplication_processEvents()
            panel_top=w%columns%y()
            panel_height=w%columns%height()
            call invoke_command(w,primitive_command+rectangle_shape)
            associate(t=>w%tool)
                call t%object_name%setText('Side')
                call t%plane%setCurrentIndex(2)
                call t%coordinates(1)%setText('10')
                call t%coordinates(2)%setText('20')
                call t%coordinates(3)%setText('30')
                call t%dimension_input(1)%setText('20')
                call t%dimension_input(2)%setText('40')
                call QApplication_processEvents()
                ok=t%plane%isVisible().and.t%coordinates(3)%isVisible().and.t%dimension_input(2)%isVisible()
                ok=ok.and.w%columns%y()==panel_top.and.w%columns%height()==panel_height
                ok=ok.and.t%bar%height()<=w%tool_strip%height().and.t%identity%x()<t%dimensions%x()
                call t%object_name%setText(' ')
                ok=ok.and..not.t%ready
                call t%object_name%setText('Side')
                call invoke_command(w,fit_scene_command)
                ok=ok.and.t%ready.and.t%bar%isVisible().and.document_undo_stamp(w%document)==before
                call key(t%dimension_input(2),Qt_Key_Return)
                call QApplication_processEvents()
                ok=ok.and.w%columns%y()==panel_top.and.w%columns%height()==panel_height
            end associate
            call read_single_patch_controls(2,c,w%live_scene%variant,w%document%patches)
            if(.not.c%valid)error stop 'Inline rectangle was not created'
            lo=huge(1.0_rk)
            hi=-lo
            do i=1,size(c%points,2)
                pos=f%point_to_local(c%points(:,i))
                lo=min(lo,pos)
                hi=max(hi,pos)
            end do
            ok=ok.and.norm2(lo-[1,2,3])<tol.and.norm2(hi-[1,4,7])<tol
            call invoke_command(w,undo_patch_command)
            call check('Create a named YZ rectangle from the tool bar alone and undo once',ok.and.document_undo_stamp(w%document)==before)
        end subroutine

        subroutine inline_sections()
            integer(int64) :: before
            integer :: first,last
            logical :: ok

            call invoke_command(w,primitive_command+circle_shape)
            call w%tool%dimension_input(1)%setText('20')
            call finish_canvas_construction(w)
            first=w%live_scene%variant
            call invoke_command(w,primitive_command+circle_shape)
            call w%tool%coordinates(3)%setText('30')
            call w%tool%dimension_input(1)%setText('10')
            call finish_canvas_construction(w)
            last=w%live_scene%variant
            before=document_undo_stamp(w%document)
            call select_patch(first,1)
            call invoke_command(w,loft_command)
            associate(t=>w%tool)
                call t%remove_source%click()
                ok=size(t%sources)==0.and..not.t%ready
                call t%profile_pick%setCurrentIndex(findloc(t%profile_choices%id,first,dim=1))
                call t%profile_pick%setCurrentIndex(findloc(t%profile_choices%id,last,dim=1))
                call t%degree%setValue(1)
                call t%custom_spacing%setChecked(.true.)
                call t%section_value%setText('2')
                call t%section%setCurrentIndex(0)
                ok=ok.and.size(t%sources)==2.and.t%ready.and.t%section_values(2)==2
                call t%section_value%setText('-')
                ok=ok.and..not.t%ready
                call t%section_value%setText('0')
                ok=ok.and.t%ready.and.document_undo_stamp(w%document)==before
                call finish_canvas_construction(w)
            end associate
            ok=ok.and.w%tool%command==0.and.document_undo_stamp(w%document)/=before
            call invoke_command(w,undo_patch_command)
            call check('Choose loft sections by name, set parameters and undo the surface once',ok.and.document_undo_stamp(w%document)==before)
            call invoke_command(w,undo_patch_command)
            call invoke_command(w,undo_patch_command)
        end subroutine

        subroutine exact_box()
            type(QPoint) :: start
            type(single_patch_controls) :: c
            integer(int64) :: before
            real(rk) :: pos(3)
            integer :: i
            logical :: ok

            before=document_undo_stamp(w%document)
            call invoke_command(w,primitive_command+box_shape)
            call construction_click(w,430.0_rk,370.0_rk)
            call w%tool%dimension_input(1)%setText('20')
            call w%tool%dimension_input(2)%setText('40')
            call w%tool%dimension_input(3)%setText('5,0')
            call QApplication_processEvents()
            start=w%tool%dimension_label(1)%mapToGlobal(QPoint(2,2))
            call mouse(QEvent_MouseButtonPress,real([start%x,start%y],rk),Qt_LeftButton,Qt_LeftButton,w%tool%dimension_label(1))
            call mouse(QEvent_MouseMove,real([start%x+12,start%y],rk),Qt_NoButton,Qt_LeftButton,w%tool%dimension_label(1))
            call mouse(QEvent_MouseButtonRelease,real([start%x+12,start%y],rk),Qt_LeftButton,Qt_NoButton,w%tool%dimension_label(1))
            ok=w%tool%command==0.and.document_undo_stamp(w%document)/=before
            call check('Releasing Width finishes the live box',ok)
            call invoke_command(w,undo_patch_command)
            call check('One Undo restores the scene before dragging Width',document_undo_stamp(w%document)==before)
            call invoke_command(w,primitive_command+box_shape)
            call construction_click(w,430.0_rk,370.0_rk)
            call w%tool%dimension_input(1)%setText('20')
            call w%tool%dimension_input(2)%setText('40')
            call w%tool%dimension_input(3)%setText('5,0')
            ok=w%tool%dimension_count==3.and.w%tool%ready.and.document_undo_stamp(w%document)==before
            call key(w%tool%dimension_input(3),Qt_Key_Return)
            box=w%live_scene%variant
            call read_single_patch_controls(3,c,box,w%document%patches)
            if(.not.c%valid)error stop 'Exact box was not created'
            lo=huge(1.0_rk)
            hi=-lo
            do i=1,size(c%points,2)
                pos=f%point_to_local(c%points(:,i))
                lo=min(lo,pos)
                hi=max(hi,pos)
            end do
            call check('Viewport box measures 20 by 40 by 5 mm along tilted axes',ok.and.norm2(10*(hi-lo)-[20,40,5])<tol)
            call invoke_command(w,undo_patch_command)
            call check('Entering three dimensions records one edit',document_undo_stamp(w%document)==before)
            call invoke_command(w,redo_patch_command)
        end subroutine

        subroutine camera_controls()
            use studio_progressive, only: output_active,output_state,save_output
            type(viewport_camera) :: fitted
            logical :: ready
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
                call check('Camera settings fit the compact strip and start in orthographic mode', &
                    c%lens_bar%isVisible().and.w%columns%y()==top.and.c%projection%currentText()=='Orthographic'.and. &
                    .not.c%lens_field(1)%isEnabled().and.c%lens_field(3)%x()+c%lens_field(3)%width()<=c%lens_bar%width())
                call c%projection%setCurrentText('Perspective')
                call c%lens_field(1)%setText('36')
                call key(c%lens_field(1),Qt_Key_Return)
                call c%lens_field(3)%setText('90')
                call key(c%lens_field(3),Qt_Key_Return)
                call check('A 90 degree horizontal field of view updates the focal length', &
                    w%lens%perspective.and.abs(w%lens%focal-18)<tol.and.c%lens_field(2)%text()=='18')
                call c%lens_field(3)%setText('180')
                call key(c%lens_field(3),Qt_Key_Return)
                call check('Invalid camera angles restore the last valid lens', &
                    abs(w%lens%focal-18)<tol.and.c%lens_field(3)%text()=='90')
                call c%lens_page%setCurrentText('Target')
                call c%lens_field(1)%setText('12')
                call key(c%lens_field(1),Qt_Key_Return)
                call check('Camera target edits use World coordinates on a tilted working plane', &
                    c%lens_unit%isVisible().and.c%lens_label(1)%text()=='X'.and.abs(w%lens%target(1)-12)<tol)
                call invoke_command(w,fit_scene_command)
                ready=prepare_camera(w,fitted)
                call check('Fit all restores the scene target and retains the perspective lens',ready.and.fitted%distance>0.and. &
                    norm2(fitted%center-w%document%scene%center)<tol.and.abs(w%lens%focal-18)<tol)
                call c%projection%setCurrentText('Orthographic')
                render=w%display%render
                w%display%render=.true.
                call c%lens_page%setCurrentText('Output')
                call c%lens_field(1)%setText('1')
                call key(c%lens_field(1),Qt_Key_Return)
                call c%lens_field(2)%setText('0')
                call key(c%lens_field(2),Qt_Key_Return)
                call c%lens_field(3)%setText('0')
                call key(c%lens_field(3),Qt_Key_Return)
                call QApplication_processEvents()
                call check('Compact output settings reject invalid scale',w%output_settings%samples==1.and. &
                    w%output_settings%bounces==0.and.w%output_settings%scale==1.and. &
                    c%trace_button%x()+c%trace_button%width()<=c%lens_bar%width())
                call c%trace_button%click()
                do attempt=1,2000
                    call QApplication_processEvents()
                    if(.not.output_active(w).or.output_state(w)=='finished')exit
                    call QThread_msleep(5)
                end do
                ready=output_state(w)=='finished'
                if(ready)ready=save_output(w,directory//'still.png',128)
                if(ready)ready=save_output(w,directory//'still.hdr',linear=.true.)
                call check('Trace produces a still without editing the model',ready.and.document_undo_stamp(w%document)==stamp)
                call w%surface%update_display()
                call QApplication_processEvents()
                call check('Display changes retain the accumulated linear output',output_state(w)=='finished')
                call w%surface%update()
                call QApplication_processEvents()
                call check('A scene repaint discards stale output',.not.output_active(w))
                call c%trace_button%click()
                ready=output_active(w)
                call c%trace_button%click()
                call check('Stop releases a pending render and its timer',ready.and..not.output_active(w).and..not.w%output_timer%isActive())
                call c%trace_button%click()
                call QThread_msleep(280)
                call w%status%refreshProgress()
                ready=w%status%cancel_progress%isVisible().and.w%status%activeProgress()==progress_trace
                call w%status%cancel_progress%click()
                call check('The status bar stops the active trace without an edit',ready.and..not.output_active(w).and. &
                    .not.w%output_timer%isActive().and.document_undo_stamp(w%document)==stamp.and.w%status%activeProgress()/=progress_trace)
                w%display%render=render
                call c%lens_page%setCurrentIndex(0)
                call c%quality_button%click()
                call QApplication_processEvents()
                call check('Quality replaces the camera strip without a document edit', &
                    .not.w%lens%perspective.and..not.c%lens_bar%isVisible().and.c%quality_bar%isVisible().and. &
                    document_undo_stamp(w%document)==stamp)
                call c%quality_button%click()
            end associate
        end subroutine

        subroutine edit_material()
            type(QToolButton) :: button
            integer :: rgb(3),opacity,metallic,roughness,top
            integer(int64) :: stamp,revision,first
            logical :: ok

            call select_patch(box,3)
            call w%widgets%ribbon_tabs%setCurrentIndex(view_ribbon_tab)
            call w%window%resize(800,620)
            call QApplication_processEvents()
            call w%widgets%viewport_switch(3)%click()
            call edit_sources()
            top=w%columns%y()
            stamp=document_undo_stamp(w%document)
            revision=w%document%scene%catalog(3)%entries(box)%revision
            call w%command_ribbon%findChild('studioObjectColorButton',button)
            call button%click()
            call QApplication_processEvents()
            associate(m=>w%material)
                call check('Material editor fits the compact strip without moving the scene',m%active.and.m%bar%isVisible().and. &
                    m%bar%height()<=w%tool_strip%height().and.w%columns%y()==top)
                call m%field(3)%setText('71')
                call key(m%field(3),Qt_Key_Return)
                first=document_undo_stamp(w%document)
                call m%field(4)%setText('101')
                call key(m%field(4),Qt_Key_Return)
                call check('Invalid roughness creates no Undo and keeps the editor open',first/=stamp.and.m%active.and. &
                    m%field(4)%text()==''.and.document_undo_stamp(w%document)==first)
                call m%field(4)%setText('0')
                call key(m%field(4),Qt_Key_Return)
                call m%field(1)%setText('#2266DD')
                call key(m%field(1),Qt_Key_Return)
                call m%field(2)%setText('60')
                call key(m%field(2),Qt_Key_Return)
                call get_studio_material(w%document%scene,3,box,rgb,opacity,metallic,roughness)
                ok=all(rgb==[34,102,221]).and.opacity==153.and.metallic==71.and.roughness==0
                call check('Finish changes retain the sampled patch',ok.and.w%document%scene%catalog(3)%entries(box)%revision==revision)
                call edit_lighting()
                first=document_undo_stamp(w%document)
                call m%reset%click()
                call get_studio_material(w%document%scene,3,box,rgb,opacity,metallic,roughness)
                ok=opacity==255.and.metallic==-1.and.roughness==-1
                call invoke_command(w,undo_patch_command)
                call get_studio_material(w%document%scene,3,box,rgb,opacity,metallic,roughness)
                call check('Reset is a single appearance edit',ok.and.document_undo_stamp(w%document)==first.and. &
                    all(rgb==[34,102,221]).and.opacity==153.and.metallic==71.and.roughness==0)
            end associate
            call invoke_command(w,redo_patch_command)
            call get_studio_material(w%document%scene,3,box,rgb,opacity,metallic,roughness)
            call check('Redo clears the finish and restores opaque display',metallic==-1.and.roughness==-1.and.opacity==255)
            call shared_material(button)
            call w%window%resize(1200,800)
            call w%widgets%ribbon_tabs%setCurrentIndex(model_ribbon_tab)
            call QApplication_processEvents()
        end subroutine

        subroutine edit_sources()
            use forcad_lights, only: light_spot,light_rectangle,light_disk
            use studio_lights, only: light_count,light_id
            type(QToolButton) :: button
            integer(int64) :: before,revision
            integer :: id
            logical :: ok

            call invoke_command(w,clear_selection_command)
            before=document_undo_stamp(w%document)
            revision=w%document%scene%catalog(3)%entries(box)%revision
            call w%command_ribbon%findChild('studioLightingButton',button)
            call button%click()
            call QApplication_processEvents()
            associate(m=>w%material,lights=>w%document%scene%lights)
                call check('View lighting opens an empty source list without a selection or edit',m%lighting.and.m%pages(7)%isVisible().and. &
                    m%source_add%isEnabled().and.light_count(lights)==0.and.document_undo_stamp(w%document)==before)
                call m%source_kind%setCurrentText('Spot')
                call m%source_add%click()
                call QApplication_processEvents()
                id=m%source_id
                if(id<=0)error stop 'No light created'
                call check('The source row fits 800 px and inserts one spot',w%window%width()==800.and. &
                    m%source_name%x()+m%source_name%width()<=m%pages(7)%width().and.light_count(lights)==1.and. &
                    lights%items(id)%value%kind==light_spot.and.document_undo_stamp(w%document)/=before)
                call m%source_name%setText('Back light')
                call key(m%source_name,Qt_Key_Return)
                call m%source_group%setCurrentText('Frame')
                call m%source_frame%setCurrentText('Camera')
                call m%source_group%setCurrentText('Position')
                call m%source_field(3)%setText('15')
                call key(m%source_field(3),Qt_Key_Return)
                call QApplication_processEvents()
                call check('Source position follows the selected frame',light_id(lights,'Back light')==id.and. &
                    lights%items(id)%frame==-1.and.lights%items(id)%value%position(3)==15.and. &
                    m%source_field(3)%x()+m%source_field(3)%width()<=m%pages(7)%width())
                call m%source_group%setCurrentText('Cone')
                before=document_undo_stamp(w%document)
                call m%source_field(2)%setText('91')
                call key(m%source_field(2),Qt_Key_Return)
                call check('Invalid spot cone restores the angle without an Undo',m%source_field(2)%text()=='30'.and. &
                    document_undo_stamp(w%document)==before)
                call m%source_group%setCurrentText('Intensity')
                call m%source_field(1)%setText('=2*3')
                call key(m%source_field(1),Qt_Key_Return)
                call check('Spot intensity keeps the expression and candela unit',m%source_label(1)%text()=='cd'.and. &
                    lights%items(id)%expression(14)=='2*3'.and.lights%items(id)%value%intensity==6)
                call invoke_command(w,undo_patch_command)
                ok=document_undo_stamp(w%document)==before.and.lights%items(id)%expression(14)==''
                call invoke_command(w,redo_patch_command)
                call check('Source expressions restore with one Undo and Redo',ok.and.m%source_field(1)%text()=='=2*3')
                call m%source_group%setCurrentText('Kelvin')
                call m%source_field(1)%setText('=3000+200')
                call key(m%source_field(1),Qt_Key_Return)
                before=document_undo_stamp(w%document)
                call m%source_group%setCurrentText('Linear RGB')
                call m%source_field(2)%setText('0.5')
                call key(m%source_field(2),Qt_Key_Return)
                ok=lights%items(id)%value%temperature==0.and.lights%items(id)%expression(13)==''.and. &
                    lights%items(id)%value%color(2)==0.5_rk
                call invoke_command(w,undo_patch_command)
                call check('Editing RGB switches from Kelvin and Undo restores the formula',ok.and. &
                    document_undo_stamp(w%document)==before.and.lights%items(id)%value%temperature==3200.and. &
                    lights%items(id)%expression(13)=='3000+200'.and.lights%items(id)%value%color(2)==1)
                call m%source_visible%click()
                call m%source_add%click()
                call m%source_kind%setCurrentText('Rectangle')
                call m%source_group%setCurrentText('Size')
                call m%source_field(1)%setText('4')
                call key(m%source_field(1),Qt_Key_Return)
                call check('A rectangle changes independently of a hidden spot',light_count(lights)==2.and. &
                    .not.lights%items(id)%value%visible.and.lights%items(m%source_id)%value%kind==light_rectangle.and. &
                    lights%items(m%source_id)%value%width==4.and.m%source_field(2)%isVisible())
                call m%source_group%setCurrentText('Shadows')
                call m%source_shadows%click()
                call QApplication_processEvents()
                ok=allocated(w%display_cache%lights)
                if(ok)ok=allocated(w%display_cache%lights%shadows)
                if(ok)ok=w%display_cache%lights%shadows%index%bytes()>0
                call check('Enabling shadows builds the shared index for the visible model',ok)
                if(.not.ok)error stop 'Missing shadow index'
                call check_shadow_worker()
                call check_light_navigation()
                call w%widgets%viewport_switch(3)%click()
                call QApplication_processEvents()
                ok=.not.w%display%render.and..not.allocated(w%display_cache%lights).and..not.allocated(w%radiance)
                call w%widgets%viewport_switch(3)%click()
                call QApplication_processEvents()
                call check('Render releases the lighting cache and restores the active lighting editor', &
                    ok.and.w%display%render.and.allocated(w%display_cache%lights).and.m%bar%isVisible())
                call check_viewport_capture()
                call m%source_shadows%click()
                call QApplication_processEvents()
                ok=allocated(w%display_cache%lights)
                if(ok)ok=.not.allocated(w%display_cache%lights%shadows)
                call check('Disabling shadows releases the index while keeping the light',ok)
                call m%source_shadows%click()
                call check('Area light shadows and sample count fit the compact row',m%source_samples%isVisible().and. &
                    m%source_samples%x()+m%source_samples%width()<=m%pages(7)%width().and.lights%items(m%source_id)%value%shadows)
                before=document_undo_stamp(w%document)
                call m%source_samples%setText('2.5')
                call key(m%source_samples,Qt_Key_Return)
                call check('Fractional shadow samples restore the last count without an edit', &
                    document_undo_stamp(w%document)==before.and.m%source_samples%text()=='4')
                call m%source_samples%setText('12')
                call key(m%source_samples,Qt_Key_Return)
                ok=lights%items(m%source_id)%value%samples==12
                call invoke_command(w,undo_patch_command)
                call check('One Undo restores the previous sample count',ok.and.document_undo_stamp(w%document)==before.and. &
                    m%source_samples%text()=='4'.and.m%source_shadows%isChecked())
                call m%source_group%setCurrentText('Cast by')
                call m%source_mask%setCurrentText('Surfaces + volumes')
                call m%source_group%setCurrentText('Receive on')
                call m%source_mask%setCurrentText('Meshes')
                call check('Cast and receive filters are independent',lights%items(m%source_id)%value%casters==3.and. &
                    lights%items(m%source_id)%value%receivers==4)
                call m%source_group%setCurrentText('Tolerance')
                call m%source_field(1)%setText('=1/10')
                call key(m%source_field(1),Qt_Key_Return)
                call check('Shadow tolerance accepts a live expression',lights%items(m%source_id)%expression(20)=='1/10'.and. &
                    abs(lights%items(m%source_id)%value%tolerance-0.1_rk)<1e-10_rk)
                call m%source_group%setCurrentText('Source')
                call m%source_kind%setCurrentText('Disk')
                call m%source_group%setCurrentText('Size')
                call check('Disk uses diameter without a second extent',lights%items(m%source_id)%value%kind==light_disk.and. &
                    m%source_field(1)%text()=='4'.and..not.m%source_field(2)%isVisible())
                call m%source%setCurrentText('Back light')
                call m%source_remove%click()
                before=document_undo_stamp(w%document)
                ok=light_count(lights)==1.and.light_id(lights,'Back light')==0
                call m%source_remove%click()
                ok=ok.and.light_count(lights)==0
                call invoke_command(w,undo_patch_command)
                call check('Removing the last light is reversible without resampling the solid',ok.and.light_count(lights)==1.and. &
                    document_undo_stamp(w%document)==before.and.w%document%scene%catalog(3)%entries(box)%revision==revision)
                call invoke_command(w,redo_patch_command)
                before=document_undo_stamp(w%document)
                call m%mode%setCurrentText('Environment')
                call QApplication_processEvents()
                call check('Environment controls fit the compact row and open without edits',m%pages(10)%isVisible().and. &
                    m%sky_flags(4)%isVisible().and.m%sky_flags(4)%x()+m%sky_flags(4)%width()<=m%pages(10)%width().and. &
                    document_undo_stamp(w%document)==before)
                call m%sky_group%setCurrentText('Zenith')
                call m%sky_field(3)%setText('=1/2')
                call key(m%sky_field(3),Qt_Key_Return)
                call check('Linear sky blue accepts a parameter expression',lights%environment%expression(6)=='1/2'.and. &
                    abs(lights%environment%value%zenith(3)-0.5_rk)<1e-10_rk.and.m%sky_field(3)%text()=='=1/2')
                call m%sky_group%setCurrentText('Sun disc')
                call m%sky_field(1)%setText('181')
                call key(m%sky_field(1),Qt_Key_Return)
                call check('An invalid solar diameter restores its prior value',m%sky_field(1)%text()=='0'.and. &
                    lights%environment%value%diameter==0)
                call m%sky_group%setCurrentText('Contributions')
                call m%sky_flags(3)%click()
                call m%sky_flags(1)%click()
                ok=lights%environment%value%enabled.and.lights%environment%value%diffuse.and. &
                    .not.lights%environment%value%background.and..not.lights%environment%value%specular
                call invoke_command(w,undo_patch_command)
                ok=ok.and..not.m%sky_flags(1)%isChecked().and.m%sky_flags(3)%isChecked()
                call invoke_command(w,undo_patch_command)
                call invoke_command(w,undo_patch_command)
                call check('Independent contributions undo one change at a time',ok.and. &
                    document_undo_stamp(w%document)==before.and.lights%environment%expression(6)=='')
            end associate
            call select_patch(box,3)
        end subroutine

        subroutine check_shadow_worker()
            use studio_display_refinement, only: schedule_visibility,display_refinement_pending
            integer :: i,count
            logical :: pending,ok

            ! Dispatch the same detached refit as a large scene, with a tiny
            ! model so the test has no dependence on timing or machine RAM.
            associate(cache=>w%display_cache%lights%shadows)
                count=cache%index%count()
                call cache%index%take_faces(cache%pending)
                cache%sources%document=-1
                cache%pending(1)%kind=0
            end associate
            call schedule_visibility(w)
            pending=display_refinement_pending(w).and..not.allocated(w%display_cache%lights%shadows)
            do i=1,500
                call QApplication_processEvents()
                if(.not.associated(w%display_cache%rays).and..not.w%display_cache%redraw_requested)exit
                call QThread_msleep(5)
            end do
            ok=allocated(w%display_cache%lights%shadows).and..not.associated(w%display_cache%rays)
            if(ok)then
                associate(cache=>w%display_cache%lights%shadows)
                    ok=cache%index%count()==count.and.cache%sources%document==w%document%document_revision.and. &
                        .not.allocated(cache%error).and.w%display_cache%ray_bytes==0
                end associate
            end if
            call check('A detached shadow build never publishes an outdated scene or its diagnostic',pending.and.ok)
        end subroutine

        subroutine check_light_navigation()
            use studio_display_refinement, only: display_refinement_pending,prepare_viewport_capture
            use studio_viewport_camera, only: settle_camera_frame
            integer :: faces
            logical :: original,ok

            call prepare_viewport_capture(w)
            original=w%viewport_quality%auto_fps
            w%viewport_quality%auto_fps=.true.
            faces=w%display_cache%lights%shadows%index%count()
            call w%zoom_quality_timer%start(60000)
            call w%surface%update()
            call w%surface%repaint()
            ok=w%viewport_frame_is_preview.and.w%display_cache%lights%prepared%receivers==0
            if(ok)ok=allocated(w%display_cache%lights%shadows)
            if(ok)ok=w%display_cache%lights%shadows%index%count()==faces
            call check('Auto FPS keeps the ray index and skips shadow rays during motion',ok)
            call w%zoom_quality_timer%stop()
            call settle_camera_frame(w)
            call prepare_viewport_capture(w)
            call check('Settling restores all shadow receivers without editing the project light', &
                .not.w%viewport_frame_is_preview.and.w%display_cache%lights%prepared%receivers/=0.and. &
                w%document%scene%lights%items(w%material%source_id)%value%shadows)
            w%viewport_quality%auto_fps=original

            ! Stand in for a paused frame without relying on the speed of this CPU.
            allocate(w%display_cache%pass)
            w%display_cache%pass%layer=QImage(2,2)
            ok=display_refinement_pending(w)
            call w%surface%update()
            call prepare_viewport_capture(w)
            call check('A scene edit discards incomplete pixels before a viewport capture', &
                ok.and..not.allocated(w%display_cache%pass).and..not.w%surface%boolProperty('studioSceneNeedsPaint'))
        end subroutine

        subroutine check_viewport_capture()
            use studio_live_viewport, only: save_viewport_image
            type(QImage) :: image
            type(QColor) :: pixel
            character(:),allocatable :: path
            logical :: ok

            call wait_for_paint()
            path=directory//'viewport-cache.png'
            call w%viewport_frame%fill(QColor(241,2,239))
            ok=save_viewport_image(w,path,240)
            if(ok)then
                image=QImage(path)
                pixel=image%pixelColor(image%width()/2,image%height()/2)
                ok=max(image%width(),image%height())==240.and.pixel%r==241.and.pixel%g==2.and.pixel%b==239
                call image%delete()
            end if
            call check('The Assistant can scale a settled viewport without rendering the scene again',ok)
            call w%surface%update()
            ok=save_viewport_image(w,path,240)
            if(ok)then
                image=QImage(path)
                pixel=image%pixelColor(image%width()/2,image%height()/2)
                ok=pixel%r/=241.or.pixel%g/=2.or.pixel%b/=239
                call image%delete()
            end if
            call check('A queued scene edit invalidates the Assistant capture before the next paint',ok)
            call QApplication_processEvents()
        end subroutine

        subroutine edit_lighting()
            use forcad_raster, only: raster_light
            use studio_materials, only: same_light
            integer(int64) :: before,first,revision
            logical :: original

            before=document_undo_stamp(w%document)
            revision=w%document%scene%catalog(3)%entries(box)%revision
            associate(m=>w%material,light=>w%document%scene%light)
                call invoke_command(w,lighting_command)
                call m%mode%setCurrentText('Key light')
                call QApplication_processEvents()
                call check('Project lighting uses the same compact strip',m%light(1)%isVisible().and.m%reset_light%isVisible().and. &
                    m%bar%height()<=w%tool_strip%height().and.m%bar%width()<=w%window%width())
                call m%light(1)%setText('-1.5')
                call key(m%light(1),Qt_Key_Return)
                first=document_undo_stamp(w%document)
                call check('Changing exposure commits one appearance edit',first/=before.and.abs(light%exposure+1.5_rk)<1e-10_rk)
                call m%light(1)%setText('-1.50')
                call key(m%light(1),Qt_Key_Return)
                call m%light(2)%setText('9')
                call key(m%light(2),Qt_Key_Return)
                call check('Unchanged exposure and invalid intensity leave history alone',document_undo_stamp(w%document)==first.and. &
                    m%light(2)%text()=='1')
                call invoke_command(w,undo_patch_command)
                call check('Undo restores default lighting and the visible fields',same_light(light,raster_light()).and. &
                    document_undo_stamp(w%document)==before.and.m%light(1)%text()=='0')
                call invoke_command(w,redo_patch_command)
                call check('Redo restores exposure without resampling the solid',m%light(1)%text()=='-1.5'.and. &
                    w%document%scene%catalog(3)%entries(box)%revision==revision)
                call m%light(3)%setText('90')
                call key(m%light(3),Qt_Key_Return)
                call m%light(4)%setText('0')
                call key(m%light(4),Qt_Key_Return)
                call check('Azimuth and elevation aim the key to camera right',norm2(light%direction-[1,0,0])<1e-10_rk)
                first=document_undo_stamp(w%document)
                call m%light(4)%setText('91')
                call key(m%light(4),Qt_Key_Return)
                call check('Invalid elevation restores the input',m%light(4)%text()=='0'.and.document_undo_stamp(w%document)==first)
                call edit_point_light()
                call edit_display_output()
                call m%reset_light%click()
                call QApplication_processEvents()
                call QApplication_processEvents()
                call check('Returning to CAD releases the linear frame',.not.allocated(w%radiance))
                original=same_light(light,raster_light())
                call invoke_command(w,color_command)
                call check('Lighting reset leaves the assigned finish intact',original.and.m%field(3)%text()=='71')
            end associate
        end subroutine

        subroutine wait_for_paint()
            integer :: i
            do i=1,500
                call QApplication_processEvents()
                if(.not.allocated(w%display_cache%pass).and..not.w%surface%boolProperty('studioSceneNeedsPaint'))return
                call QThread_msleep(1)
            end do
            error stop 'Viewport did not finish painting'
        end subroutine

        subroutine edit_display_output()
            use forcad_raster, only: transfer_linear,transfer_srgb
            integer(int64) :: before,revision
            logical :: reused

            before=document_undo_stamp(w%document)
            revision=w%document%scene%catalog(3)%entries(box)%revision
            associate(m=>w%material,light=>w%document%scene%light)
                call m%mode%setCurrentText('Output')
                call wait_for_paint()
                call check('Compact output controls start in CAD mode',m%display_output%isVisible().and. &
                    m%display_output%currentText()=='CAD'.and..not.m%light(9)%isEnabled().and.w%window%width()==800.and. &
                    m%light(12)%x()+m%light(12)%width()<=m%pages(9)%width())
                call m%display_output%setCurrentText('HDR linear')
                call check('HDR output is opt-in and keeps the point light',light%hdr.and.light%transfer==transfer_linear.and. &
                    light%point.and.light%range==20.and.m%light(9)%isEnabled().and.document_undo_stamp(w%document)/=before)
                call wait_for_paint()
                call check('An HDR frame is retained for output edits',allocated(w%radiance))
                call m%light(9)%setText('1.5')
                call key(m%light(9),Qt_Key_Return)
                call wait_for_paint()
                reused=.false.
                if(allocated(w%radiance))reused=w%radiance%reused
                call check('White balance reuses the visible linear frame',reused)
                call m%mode%setCurrentText('Sources')
                call m%source_kind%setCurrentText('Directional')
                call m%source_add%click()
                call wait_for_paint()
                reused=.true.
                if(allocated(w%radiance))reused=w%radiance%reused
                call check('Adding a project light invalidates cached HDR lighting',m%source_id>0.and..not.reused)
                call m%source_remove%click()
                call m%mode%setCurrentText('Output')
                before=document_undo_stamp(w%document)
                call m%light(12)%setText('0.45')
                call key(m%light(12),Qt_Key_Return)
                call check('White balance and compression edit independently',all(light%white_balance==[1.5_rk,1.0_rk,1.0_rk]).and. &
                    abs(light%compression-0.45_rk)<tol.and.abs(light%exposure+1.5_rk)<tol)
                call invoke_command(w,undo_patch_command)
                call m%light(12)%setText('2')
                call key(m%light(12),Qt_Key_Return)
                call check('Undo and rejected compression preserve the last valid output',document_undo_stamp(w%document)==before.and. &
                    m%light(12)%text()=='0'.and.light%white_balance(1)==1.5_rk)
                call m%display_output%setCurrentText('CAD')
                call m%display_output%setCurrentText('HDR sRGB')
                call m%mode%setCurrentText('Key light')
                call m%light(1)%setText('-2')
                call key(m%light(1),Qt_Key_Return)
                call check('Exposure keeps HDR settings without touching geometry',light%hdr.and.light%transfer==transfer_srgb.and. &
                    light%white_balance(1)==1.5_rk.and.light%exposure==-2.and.w%document%scene%catalog(3)%entries(box)%revision==revision)
                call wait_for_paint()
                call m%light(2)%setText('2')
                call key(m%light(2),Qt_Key_Return)
                call wait_for_paint()
                reused=.true.
                if(allocated(w%radiance))reused=w%radiance%reused
                call check('Changing the light intensity reshades the visible faces',light%intensity==2.and..not.reused)
            end associate
        end subroutine

        subroutine edit_point_light()
            use studio_ui, only: set_workspace_lighting
            integer(int64) :: before,revision
            real(rk) :: xyz(3)
            logical :: changed
            character(:),allocatable :: error

            before=document_undo_stamp(w%document)
            revision=w%document%scene%catalog(3)%entries(box)%revision
            associate(m=>w%material,light=>w%document%scene%light)
                call m%light_type%setCurrentText('Point')
                call QApplication_processEvents()
                call QApplication_processEvents()
                call check('Point light fits the same compact row with XYZ and range',light%point.and.w%window%width()==800.and. &
                    m%light(5)%isVisible().and.m%light(8)%isVisible().and..not.m%light(3)%isVisible().and. &
                    m%light(5)%intProperty('cursorPosition')==0.and.m%light(7)%intProperty('cursorPosition')==0.and. &
                    m%reset_light%x()+m%reset_light%width()<=m%pages(8)%width().and.m%light(1)%text()=='-1.5')
                call invoke_command(w,undo_patch_command)
                call check('One Undo restores camera lighting and angles',document_undo_stamp(w%document)==before.and. &
                    .not.light%point.and.m%light_type%currentText()=='Camera'.and.m%light(3)%text()=='90')
                call invoke_command(w,redo_patch_command)
                before=document_undo_stamp(w%document)
                xyz=f%point_to_local(light%position)
                xyz(3)=5
                call m%light(7)%setText('5')
                call key(m%light(7),Qt_Key_Return)
                call check('A point light uses the working frame and model unit',norm2(light%position-f%point_to_world(xyz))<tol.and. &
                    m%light(7)%text()=='5'.and.index(status_hint_text(m%light(7)),'Tilted')>0.and. &
                    index(status_hint_text(m%light(8)),'(cm)')>0)
                call invoke_command(w,undo_patch_command)
                call check('Point position is one edit',document_undo_stamp(w%document)==before.and.norm2(light%position)<tol)
                call invoke_command(w,redo_patch_command)
                call m%light(8)%setText('20')
                call key(m%light(8),Qt_Key_Return)
                before=document_undo_stamp(w%document)
                call m%light(8)%setText('0')
                call key(m%light(8),Qt_Key_Return)
                call check('Invalid range restores the previous value without a new edit',light%range==20.and. &
                    m%light(8)%text()=='20'.and.document_undo_stamp(w%document)==before)
                call set_workspace_lighting(w,changed,error,direction=[1,0,0]*1.0_rk,position=xyz)
                call check('A mixed point and camera edit keeps the old light',len(error)>0.and..not.changed.and. &
                    document_undo_stamp(w%document)==before.and.light%point.and.w%document%scene%catalog(3)%entries(box)%revision==revision)
            end associate
        end subroutine

        subroutine edit_texture(slot)
            use forcad_raster, only: projection_planar,projection_uv
            use studio_ui, only: import_workspace_texture
            use studio_textures, only: texture_count,texture_storage
            integer,intent(in) :: slot
            type(QImage) :: image
            character(:),allocatable :: path
            integer(int64) :: before,revision,raster,backup
            integer :: top
            logical :: ok

            path=directory//'material.png'
            ! Exercise the actual two-stage decode and backup worker on a large image.
            image=QImage(768,512)
            call image%fill(QColor(48,126,185))
            if(.not.image%save(path))error stop 'Cannot prepare material image'
            call image%delete()
            top=w%columns%y()
            before=document_undo_stamp(w%document)
            associate(m=>w%material,scene=>w%document%scene)
                revision=scene%catalog(3)%entries(box)%revision
                call m%mode%setCurrentText('Texture')
                call QApplication_processEvents()
                call check('Texture controls fit the compact strip',m%pages(4)%isVisible().and.m%bar%width()<=800.and. &
                    w%window%width()==800.and.w%columns%y()==top.and..not.m%projection%isEnabled())
                call import_workspace_texture(w,path)
                if(associated(m%job))call m%import_image%click()
                call settle_texture()
                call check('Cancelling image import leaves the library and Undo unchanged',texture_count(scene%textures)==0.and. &
                    document_undo_stamp(w%document)==before)
                call import_workspace_texture(w,path)
                call m%mode%setCurrentIndex(1)
                call m%face%setCurrentIndex(0)
                call m%face%setCurrentIndex(5)
                call settle_texture()
                call check('Changing the face and back invalidates pending image import',texture_count(scene%textures)==0.and. &
                    document_undo_stamp(w%document)==before)
                call m%mode%setCurrentText('Texture')
                image=QImage(2,2)
                call image%fill(QColor(192,96,60))
                if(.not.image%save(directory//'pending.png'))error stop 'Cannot prepare pending image'
                call image%delete()
                call import_workspace_texture(w,path)
                call save_pending_texture(slot)
                call check('A decoded image reaches the shared face material',texture_count(scene%textures)==1.and. &
                    m%texture%currentIndex()==1.and.scene%library%items(slot)%texture==1.and.m%projection%isEnabled().and. &
                    m%texture%x()+m%texture%width()<m%import_image%x().and.m%wrap%x()+m%wrap%width()<=m%pages(4)%width())
                call texture_storage(scene%textures,raster,backup)
                call check('Large imports finish the background backup without disabling future imports', &
                    m%import_image%isEnabled().and.raster>0.and.backup>0)
                call import_workspace_texture(w,directory//'pending.png')
                call invoke_command(w,undo_patch_command)
                ok=document_undo_stamp(w%document)==before.and.scene%library%items(slot)%texture==0.and.m%texture%currentIndex()==0
                call invoke_command(w,redo_patch_command)
                call settle_texture()
                call check('One Undo and Redo restore the texture and discard pending imports',ok.and. &
                    scene%library%items(slot)%texture==1.and.texture_count(scene%textures)==1)
                before=document_undo_stamp(w%document)
                call import_workspace_texture(w,path)
                call settle_texture()
                call check('Repeating an import reuses pixels without a new edit',document_undo_stamp(w%document)==before.and. &
                    texture_count(scene%textures)==1.and.m%texture%currentIndex()==1)
                call check('Surface UV needs no projection frame',m%projection%currentText()=='Surface UV'.and. &
                    .not.m%texture_frame%isEnabled().and.scene%library%items(slot)%mapping%projection==projection_uv)
                call m%projection%setCurrentText('Planar')
                call QApplication_processEvents()
                call check('Projection and frame share the compact texture row and start in World', &
                    m%texture_frame%isVisible().and.m%texture_frame%isEnabled().and.m%texture_frame%currentText()=='World'.and. &
                    m%projection%x()+m%projection%width()<m%texture_frame%x().and.m%texture_frame%x()+m%texture_frame%width()<m%wrap%x().and. &
                    m%wrap%x()+m%wrap%width()<=m%pages(4)%width().and.m%bar%width()<=800.and.w%window%width()==800)
                call m%texture_frame%setCurrentText('Tilted')
                call m%wrap%setCurrentText('Clamp')
                associate(mapping=>scene%library%items(slot)%mapping)
                    call check('Planar projection captures the tilted working plane and clamp mode',mapping%projection==projection_planar.and. &
                        all(mapping%origin==f%origin).and.all(mapping%x==f%axes(:,1)).and.all(mapping%y==f%axes(:,2)).and..not.mapping%repeat)
                end associate
                call m%mode%setCurrentText('Mapping')
                call QApplication_processEvents()
                call check('Mapping fits a single compact strip',m%pages(5)%isVisible().and.m%bar%width()<=800.and. &
                    w%window%width()==800.and.w%columns%y()==top.and.m%mapping_label(1)%text()=='U (cm)'.and. &
                    m%mapping_label(2)%text()=='V (cm)')
                before=document_undo_stamp(w%document)
                call m%mapping(1)%setText('0')
                call key(m%mapping(1),Qt_Key_Return)
                call check('Zero tile width restores the input without history',document_undo_stamp(w%document)==before.and. &
                    m%mapping(1)%text()=='1')
                call m%mapping(1)%setText('2.5')
                call key(m%mapping(1),Qt_Key_Return)
                call m%mapping(4)%setText('-0.25')
                call key(m%mapping(4),Qt_Key_Return)
                before=document_undo_stamp(w%document)
                call m%mapping(5)%setText('45')
                call key(m%mapping(5),Qt_Key_Return)
                associate(mapping=>scene%library%items(slot)%mapping)
                    ok=all(mapping%scale==[2.5_rk,1.0_rk]).and.all(mapping%offset==[0.0_rk,-0.25_rk]).and.mapping%rotation==45
                end associate
                call invoke_command(w,undo_patch_command)
                call check('Mapping edits are independent and preserve geometry samples',ok.and.document_undo_stamp(w%document)==before.and. &
                    m%mapping(5)%text()=='0'.and.m%mapping(1)%text()=='2.5'.and.scene%catalog(3)%entries(box)%revision==revision)
                call m%mode%setCurrentText('Texture')
                call edit_projections(slot)
                call edit_surface_detail(slot)
                call m%texture%setCurrentIndex(0)
                call check('Removing an image disables its maps while retaining optics and strengths', &
                    all(scene%library%items(slot)%detail%channel==0).and.scene%library%items(slot)%detail%albedo.and. &
                    scene%library%items(slot)%detail%clearcoat==0.25_rk.and.scene%library%items(slot)%detail%strength(1)==0.5_rk)
                call m%texture%setCurrentIndex(1)
                call check('Cleared images remain reusable with default UV projection',scene%library%items(slot)%texture==1.and. &
                    m%projection%currentIndex()==0.and.m%wrap%currentText()=='Repeat'.and.texture_count(scene%textures)==1)
                call m%texture%setCurrentIndex(0)
                call m%mode%setCurrentIndex(1)
            end associate
        end subroutine

        subroutine edit_surface_detail(slot)
            integer,intent(in) :: slot
            integer(int64) :: before
            integer :: top
            logical :: restored

            top=w%columns%y()
            associate(m=>w%material,scene=>w%document%scene)
                call m%mode%setCurrentText('Detail')
                call m%detail_property%setCurrentText('Clearcoat')
                call m%detail_value%setText('25')
                call key(m%detail_value,Qt_Key_Return)
                call check('Optical properties use percent without a channel selector',m%detail_label%text()=='Amount %'.and. &
                    .not.m%detail_channel%isVisible().and.scene%library%items(slot)%detail%clearcoat==0.25_rk)
                call m%detail_property%setCurrentText('Roughness map')
                call QApplication_processEvents()
                call check('The map controls fit one compact row',m%pages(11)%isVisible().and.m%bar%width()<=800.and. &
                    w%window%width()==800.and.w%columns%y()==top.and.m%detail_channel%count()==5.and. &
                    m%albedo%x()+m%albedo%width()<=m%pages(11)%width())
                call m%detail_channel%setCurrentText('Green')
                call m%albedo%click()
                before=document_undo_stamp(w%document)
                call m%detail_value%setText('-1')
                call key(m%detail_value,Qt_Key_Return)
                call check('An invalid scale restores the displayed value without history', &
                    m%detail_value%text()=='1'.and.document_undo_stamp(w%document)==before)
                call m%detail_value%setText('0.5')
                call key(m%detail_value,Qt_Key_Return)
                call invoke_command(w,undo_patch_command)
                restored=m%detail_value%text()=='1'.and.document_undo_stamp(w%document)==before
                call invoke_command(w,redo_patch_command)
                call check('Undo and Redo preserve the selected channel and texture color switch',restored.and. &
                    m%detail_value%text()=='0.5'.and.m%detail_channel%currentText()=='Green'.and..not.m%albedo%isChecked().and. &
                    scene%library%items(slot)%detail%channel(1)==2.and..not.scene%library%items(slot)%detail%albedo)
                call m%detail_property%setCurrentText('Normal map')
                call m%detail_channel%setCurrentText('RGB')
                call check('Normal accepts only Off and RGB',m%detail_channel%count()==2.and. &
                    scene%library%items(slot)%detail%channel(6)==5)
                call m%mode%setCurrentText('Links')
                call m%channel%setCurrentText('Normal scale')
                call m%parameter%setCurrentText('SurfaceFinish')
                call m%link%click()
                call m%mode%setCurrentText('Detail')
                call check('Linked map scale displays its evaluated value and locks only the number', &
                    .not.m%detail_value%isEnabled().and.m%detail_value%text()=='35'.and.m%detail_channel%isEnabled().and. &
                    scene%library%items(slot)%detail%strength(6)==35)
                call m%mode%setCurrentText('Links')
                call m%parameter%setCurrentIndex(0)
                call m%link%click()
                call m%mode%setCurrentText('Texture')
            end associate
        end subroutine

        subroutine edit_texture_field(slot)
            use forcad_raster, only: projection_uvw
            integer,intent(in) :: slot
            integer(int64) :: before,revision
            integer :: id
            character(*),parameter :: formula='(u + v) / 2'

            before=document_undo_stamp(w%document)
            associate(m=>w%material,scene=>w%document%scene)
                revision=scene%catalog(3)%entries(box)%revision
                call m%mode%setCurrentText('Field')
                call QApplication_processEvents()
                call QApplication_processEvents()
                call check('A named material accepts a field without a prior image',scene%library%items(slot)%texture==0.and. &
                    m%formula%isVisible().and.m%formula%text()==''.and.w%window%width()==800.and. &
                    m%formula%x()+m%formula%width()<=m%pages(6)%width())
                call m%field_pixels%setText('64')
                call m%formula%setText(formula)
                call key(m%formula,Qt_Key_Return)
                id=scene%library%items(slot)%texture
                call check('Creating a field keeps the formula visible when mapping becomes available',id>0.and. &
                    scene%library%items(slot)%field==formula.and.m%mode%currentText()=='Field'.and.m%formula%text()==formula.and. &
                    m%field_pixels%text()=='64'.and.all(shape(scene%textures%items(id)%pixels)==[64,64]))
                call invoke_command(w,undo_patch_command)
                call check('One Undo removes a field and keeps the editor open',document_undo_stamp(w%document)==before.and. &
                    m%mode%currentText()=='Field'.and.m%formula%text()==''.and.scene%library%items(slot)%texture==0)
                call invoke_command(w,redo_patch_command)
                before=document_undo_stamp(w%document)
                call m%formula%setText('u / 0')
                call key(m%formula,Qt_Key_Return)
                call check('Invalid formulas preserve the previous field and image',m%formula%text()==formula.and. &
                    scene%library%items(slot)%texture==id.and.document_undo_stamp(w%document)==before)
                call m%mode%setCurrentText('Mapping')
                call m%mapping(1)%setText('0.25')
                call key(m%mapping(1),Qt_Key_Return)
                call m%mode%setCurrentText('Field')
                call m%formula%setText('u * v')
                call key(m%formula,Qt_Key_Return)
                call check('Editing a field preserves placement and geometry samples',scene%library%items(slot)%field=='u * v'.and. &
                    scene%library%items(slot)%mapping%scale(1)==0.25_rk.and.scene%catalog(3)%entries(box)%revision==revision)
                call m%formula%clear()
                call key(m%formula,Qt_Key_Return)
                call check('Clearing a field removes its texture and keeps the same page',m%mode%currentText()=='Field'.and. &
                    scene%library%items(slot)%texture==0.and.scene%library%items(slot)%field=='')

                before=document_undo_stamp(w%document)
                call m%field_space%setCurrentText('Volume UVW')
                call check('Choosing coordinates for an empty field does not change the document', &
                    document_undo_stamp(w%document)==before.and.m%field_space%currentIndex()==1)
                call m%field_pixels%setText('32')
                call m%formula%setText('(u+v+w)/3')
                call key(m%formula,Qt_Key_Return)
                call QApplication_processEvents()
                id=scene%library%items(slot)%texture
                call check('The compact editor assigns a volume field directly to a shared material',id>0.and. &
                    scene%library%items(slot)%mapping%projection==projection_uvw.and.m%mode%currentText()=='Field'.and. &
                    m%formula%text()=='(u+v+w)/3'.and.m%bar%width()<=800.and.w%window%width()==800.and. &
                    all(shape(scene%textures%items(id)%pixels)==[192,32]).and. &
                    m%formula%x()+m%formula%width()<=m%pages(6)%width())
                call m%mode%setCurrentText('Texture')
                call check('UVW has no tile placement, wrapping or frame controls',m%mode%count()==6.and. &
                    m%projection%currentText()=='Volume UVW'.and..not.m%projection%isEnabled().and. &
                    .not.m%texture_frame%isVisible().and..not.m%wrap%isVisible())
                call m%mode%setCurrentText('Field')
                call invoke_command(w,undo_patch_command)
                call check('One Undo clears the volume field and restores tile entry',document_undo_stamp(w%document)==before.and. &
                    m%field_space%currentIndex()==0.and.m%formula%text()=='')
                call invoke_command(w,redo_patch_command)
                before=document_undo_stamp(w%document)
                call m%field_space%setCurrentIndex(0)
                call check('A missing tile input keeps the volume expression and selection intact', &
                    document_undo_stamp(w%document)==before.and.m%field_space%currentIndex()==1.and. &
                    m%formula%text()=='(u+v+w)/3'.and.scene%library%items(slot)%texture==id)
                call m%formula%setText(formula)
                call key(m%formula,Qt_Key_Return)
                call m%field_space%setCurrentIndex(0)
                call m%mode%setCurrentText('Texture')
                call check('Returning to a tile restores the existing projection editor without resampling geometry', &
                    m%mode%count()==7.and.m%projection%currentText()=='Surface UV'.and.m%projection%isEnabled().and. &
                    m%wrap%isVisible().and.scene%catalog(3)%entries(box)%revision==revision)
                call m%texture%setCurrentIndex(0)
                call m%mode%setCurrentIndex(1)
            end associate
        end subroutine

        subroutine edit_projections(slot)
            use forcad_raster, only: projection_cylindrical,projection_spherical,projection_box,projection_triplanar
            use studio_coordinate_frames, only: frame_collection
            integer,intent(in) :: slot
            type(frame_collection) :: saved
            type(coordinate_frame) :: named
            integer(int64) :: before
            logical :: ok

            associate(m=>w%material,scene=>w%document%scene)
                before=document_undo_stamp(w%document)
                call m%projection%setCurrentText('Cylindrical')
                associate(mapping=>scene%library%items(slot)%mapping)
                    ok=mapping%projection==projection_cylindrical.and.all(mapping%origin==f%origin).and. &
                        all(mapping%scale==[2.5_rk,1.0_rk]).and.mapping%offset(2)==-0.25_rk.and..not.mapping%repeat
                end associate
                call invoke_command(w,undo_patch_command)
                call check('One Undo restores planar placement after changing projection',ok.and.document_undo_stamp(w%document)==before.and. &
                    m%projection%currentText()=='Planar'.and.m%texture_frame%currentText()=='Tilted')
                call invoke_command(w,redo_patch_command)
                call m%mode%setCurrentText('Mapping')
                call check('Cylindrical tiles use turns and model lengths',m%mapping_label(1)%text()=='U turns'.and. &
                    m%mapping_label(2)%text()=='V (cm)'.and. &
                    index(status_hint_text(m%mapping(1)),'turns')>0.and.index(status_hint_text(m%mapping(2)),'(cm)')>0)
                call m%mode%setCurrentText('Texture')
                call m%projection%setCurrentText('Spherical')
                call m%mode%setCurrentText('Mapping')
                ! Deliver the page change and the resulting parent layout request.
                call QApplication_processEvents()
                call QApplication_processEvents()
                call check('Spherical tiles span turns and pole-to-pole fractions in one row', &
                    scene%library%items(slot)%mapping%projection==projection_spherical.and.m%mapping_label(1)%text()=='U turns'.and. &
                    index(status_hint_text(m%mapping(2)),'pole to pole')>0.and.w%window%width()==800.and. &
                    m%mapping(5)%x()+m%mapping(5)%width()<=m%pages(5)%width())
                saved=w%document%frames
                named=f
                named%origin(1)=12
                if(.not.w%document%frames%append('Patch local',named))error stop 'Texture frame name fixture'
                call m%mode%setCurrentText('Texture')
                before=document_undo_stamp(w%document)
                call m%texture_frame%setCurrentText('Patch local')
                associate(mapping=>scene%library%items(slot)%mapping)
                    call check('Patch local preserves tile settings and clears the captured frame',mapping%patch_local.and. &
                        all(mapping%origin==0).and.mapping%scale(1)==2.5_rk.and.mapping%offset(2)==-0.25_rk.and. &
                        m%texture_frame%currentText()=='Patch local'.and.w%window%width()==800)
                end associate
                call invoke_command(w,undo_patch_command)
                call check('Undo restores the tilted texture frame in one edit',document_undo_stamp(w%document)==before.and. &
                    .not.scene%library%items(slot)%mapping%patch_local.and.m%texture_frame%currentText()=='Tilted')
                call invoke_command(w,redo_patch_command)
                call m%texture_frame%setCurrentIndex(w%document%frames%count())
                call check('A user frame named Patch local remains distinct from patch attachment', &
                    .not.scene%library%items(slot)%mapping%patch_local.and.m%texture_frame%currentText()/='Patch local'.and. &
                    all(scene%library%items(slot)%mapping%origin==named%origin))
                call m%texture_frame%setCurrentText('Tilted')
                call m%mode%setCurrentText('Mapping')
                w%document%frames=frame_collection()
                call m%mode%setCurrentText('Texture')
                call m%projection%setCurrentText('Box')
                call m%wrap%setCurrentText('Repeat')
                associate(mapping=>scene%library%items(slot)%mapping)
                    call check('Box projection and wrapping preserve a deleted frame',mapping%projection==projection_box.and. &
                        mapping%repeat.and.m%texture_frame%currentText()=='Stored'.and.all(mapping%origin==f%origin).and. &
                        all(mapping%x==f%axes(:,1)).and.all(mapping%y==f%axes(:,2)))
                end associate
                call m%projection%setCurrentText('Triplanar')
                before=document_undo_stamp(w%document)
                call m%texture_frame%setCurrentText('World')
                associate(mapping=>scene%library%items(slot)%mapping)
                    ok=mapping%projection==projection_triplanar.and.all(mapping%origin==0).and.m%texture_frame%currentText()=='World'
                end associate
                call invoke_command(w,undo_patch_command)
                call check('One Undo restores the stored triplanar frame',ok.and.document_undo_stamp(w%document)==before.and. &
                    all(scene%library%items(slot)%mapping%origin==f%origin).and.m%texture_frame%currentText()=='Stored')
                call m%texture_frame%setCurrentText('Patch local')
                w%document%frames=saved
                call m%projection%setCurrentText('Surface UV')
                call check('Returning to Surface UV disables frame selection',.not.m%texture_frame%isEnabled().and. &
                    .not.scene%library%items(slot)%mapping%patch_local.and. &
                    m%texture_frame%currentText()=='World'.and.all(scene%library%items(slot)%mapping%origin==0))
            end associate
        end subroutine

        subroutine save_pending_texture(slot)
            use studio_ui, only: save_workspace_project,import_workspace_texture
            use studio_project_file, only: open_project_document
            use studio_textures, only: texture_count, texture_dimensions
            integer,intent(in) :: slot
            type(studio_document_t) :: saved
            character(:),allocatable :: path,error
            integer(int64) :: before
            logical :: ok

            path=directory//'saving-texture.fcad'
            before=document_undo_stamp(w%document)
            ! No event delivery yet. The initial import still belongs to the worker.
            call save_workspace_project(w,path,error)
            if(len(error)==0)call open_project_document(saved,path,error)
            call check('Save leaves unpublished imports with the worker',len(error)==0.and.associated(w%material%job).and. &
                texture_count(saved%scene%textures)==0.and.document_undo_stamp(w%document)==before)
            call settle_texture(stop_at_backup=.true.)
            if(.not.associated(w%material%job))error stop 'Expected pending texture compression'
            before=document_undo_stamp(w%document)
            call save_workspace_project(w,path,error)
            ok=len(error)==0.and..not.associated(w%material%job).and..not.w%project_io_busy.and.w%window%isEnabled()
            call check('Save collects the referenced backup without changing history or leaving the window busy', &
                ok.and.document_undo_stamp(w%document)==before)
            if(len(error)==0)call open_project_document(saved,path,error)
            ok=len(error)==0.and.texture_count(saved%scene%textures)==1
            if(ok)ok=saved%scene%library%items(slot)%texture==1.and.all(texture_dimensions(saved%scene%textures,1)==[768,512])
            if(ok)ok=all(saved%scene%textures%items(1)%pixels==w%document%scene%textures%items(1)%pixels)
            call check('The saved project restores the published texture and its material link exactly',ok)

            call import_workspace_texture(w,directory//'pending.png')
            if(.not.associated(w%material%job))error stop 'Expected a cancellable import'
            call w%material%import_image%click()
            call save_workspace_project(w,path,error)
            call settle_texture()
            if(len(error)==0)call open_project_document(saved,path,error)
            ok=len(error)==0.and.texture_count(saved%scene%textures)==1.and.texture_count(w%document%scene%textures)==1
            if(ok)ok=saved%scene%library%items(slot)%texture==1.and.document_undo_stamp(w%document)==before
            call check('Cancelling a replacement before immediate save keeps the earlier link without creating history',ok)
        end subroutine

        subroutine settle_texture(stop_at_backup)
            logical,optional,intent(in) :: stop_at_backup
            integer :: i
            do i=1,400
                call QApplication_processEvents()
                if(.not.associated(w%material%job))return
                if(present(stop_at_backup))then
                    if(stop_at_backup.and.w%material%job%compressing)return
                end if
                call QThread_msleep(5)
            end do
            error stop 'Texture import did not finish'
        end subroutine

        subroutine edit_ray_detail(slot)
            integer,intent(in) :: slot
            integer(int64) :: before
            integer :: top
            logical :: filtered

            top=w%columns%y()
            associate(m=>w%material,scene=>w%document%scene)
                call m%mode%setCurrentText('Detail')
                call m%detail_property%setCurrentText('Boundary')
                call m%detail_channel%setCurrentText('Closed volume')
                call QApplication_processEvents()
                call check('A whole volume accepts a closed boundary without a texture', &
                    scene%library%items(slot)%detail%boundary==1.and..not.m%detail_value%isVisible().and. &
                    m%detail_channel%isEnabled().and.w%columns%y()==top.and.w%window%width()==800)
                call m%detail_property%setCurrentText('Ray depth')
                call m%detail_channel%setCurrentText('8')
                call invoke_command(w,undo_patch_command)
                call check('Ray depth supports eight hits with independent Undo',m%detail_channel%count()==8.and. &
                    m%detail_channel%currentText()=='2'.and.scene%library%items(slot)%detail%boundary==1)
                call m%detail_property%setCurrentText('IOR')
                before=document_undo_stamp(w%document)
                call m%detail_value%setText('4.1')
                call key(m%detail_value,Qt_Key_Return)
                call check('An invalid refractive index restores the previous value',m%detail_label%text()=='Index'.and. &
                    m%detail_value%text()=='1.5'.and.document_undo_stamp(w%document)==before)
                call m%detail_property%setCurrentText('Absorption')
                call m%mode%setCurrentText('Links')
                call m%channel%setCurrentText('Absorption')
                call m%parameter%setCurrentText('SurfaceFinish')
                filtered=m%parameter%currentText()=='Literal'
                call m%parameter%setCurrentText('TintPath')
                call m%link%click()
                call m%mode%setCurrentText('Detail')
                call check('Absorption lists Lengths and shows a 25 mm link in model centimetres',filtered.and. &
                    m%detail_label%text()=='Distance (cm)'.and..not.m%detail_value%isEnabled().and.m%detail_value%text()=='2.5')
                call invoke_command(w,undo_patch_command)
                call m%detail_property%setCurrentText('Transmission')
                call m%detail_value%setText('75')
                call key(m%detail_value,Qt_Key_Return)
                call check('Transmission uses percentage and leaves the opacity alone',m%detail_label%text()=='Amount %'.and. &
                    scene%library%items(slot)%detail%transmission==0.75_rk.and.scene%library%items(slot)%value%opacity==255)
                call invoke_command(w,undo_patch_command)
                call invoke_command(w,undo_patch_command)
            end associate
        end subroutine

        subroutine shared_material(button)
            use studio_ui, only: apply_parameter_edit
            use studio_materials, only: material_count
            type(QToolButton),intent(inout) :: button
            character(:),allocatable :: error
            integer :: id,driver,rgb(3),opacity,roughness,slot,image,updated
            integer(int64) :: before
            logical :: changed

            driver=0
            call apply_parameter_edit(w,'create',driver,'FinishInput','17.5','number',unit_mm,changed,error)
            id=0
            call apply_parameter_edit(w,'create',id,'TintPath','25 mm','length',unit_mm,changed,error)
            id=0
            call apply_parameter_edit(w,'create',id,'SurfaceFinish','2 * FinishInput','number',unit_mm,changed,error)
            call select_patch(box,3)
            call button%click()
            before=document_undo_stamp(w%document)
            associate(m=>w%material,scene=>w%document%scene)
                call m%mode%setCurrentIndex(1)
                call QApplication_processEvents()
                call check('Library fits one compact strip',m%pages(2)%isVisible().and.m%bar%width()<=800.and.w%window%width()==800)
                call m%name%setText('Panel')
                call m%create%click()
                call check('New material assigns one shared definition',m%linked>0.and.material_count(scene%library)==1)
                call invoke_command(w,undo_patch_command)
                call check('Undo removes both assignment and definition',material_count(scene%library)==0.and. &
                    document_undo_stamp(w%document)==before)
                call invoke_command(w,redo_patch_command)
                call check('Material Redo keeps the selected object and editor active',m%active.and.m%linked>0.and.m%bar%isVisible())
                slot=m%linked
                call edit_ray_detail(slot)
                call m%mode%setCurrentIndex(1)
                call m%face%setCurrentIndex(5)
                call m%attach%click()
                call m%field(3)%setText('64')
                call key(m%field(3),Qt_Key_Return)
                call check('A face and its volume can share one finish',m%linked>0.and. &
                    scene%catalog(3)%entries(box)%face_ids(5)==m%linked.and.m%field(3)%text()=='64')
                call m%mode%setCurrentIndex(1)
                slot=m%linked
                before=document_undo_stamp(w%document)
                call m%name%setText('Panel')
                call m%rename%click()
                call check('Renaming to the current material name adds no Undo',document_undo_stamp(w%document)==before)
                call m%name%setText('panel')
                call m%rename%click()
                call check('A case-sensitive rename preserves volume and face links',m%choice%currentText()=='panel'.and. &
                    scene%catalog(3)%entries(box)%material_id==slot.and.scene%catalog(3)%entries(box)%face_ids(5)==slot.and. &
                    scene%library%items(slot)%name=='panel')
                call invoke_command(w,undo_patch_command)
                call check('One Undo restores the previous material name',document_undo_stamp(w%document)==before.and. &
                    scene%library%items(slot)%name=='Panel'.and.m%choice%currentText()=='Panel')
                call edit_texture(slot)
                call edit_texture_field(slot)
                call m%name%setText('Inset')
                call m%create%click()
                call m%mode%setCurrentText('Links')
                call m%channel%setCurrentIndex(2)
                call m%parameter%setCurrentText('SurfaceFinish')
                call m%link%click()
                call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
                call check('Face roughness follows the project Number',roughness==35.and..not.m%field(4)%isEnabled())
                call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=6)
                call check('A copied finish is independent on the opposite face',roughness==-1.and.material_count(scene%library)==2)
                call m%mode%setCurrentText('Field')
                call m%formula%setText('frac(SurfaceFinish*u)')
                call key(m%formula,Qt_Key_Return)
                slot=m%linked
                image=scene%library%items(slot)%texture
                call apply_parameter_edit(w,'rename',id,'Sheen','','number',unit_mm,changed,error)
                call check('A linked material parameter can be renamed',changed.and.len(error)==0)
                call check('Rename updates the field editor without regenerating the image',image>0.and. &
                    m%formula%text()=='frac(Sheen*u)'.and.scene%library%items(slot)%texture==image)
                call apply_parameter_edit(w,'set',driver,'','33.5','number',unit_mm,changed,error)
                call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
                updated=scene%library%items(slot)%texture
                call check('Dependent expressions update the linked face',changed.and.roughness==67)
                call check('A changed driver also updates the field through its dependent Number',updated>0.and.updated/=image)
                before=document_undo_stamp(w%document)
                call apply_parameter_edit(w,'set',driver,'','50.5','number',unit_mm,changed,error)
                call check('Out-of-range values are rejected atomically',.not.changed.and.len(error)>0.and. &
                    document_undo_stamp(w%document)==before)
                call apply_parameter_edit(w,'delete',id,'','','number',unit_mm,changed,error)
                call check('Used material parameters cannot be deleted',.not.changed.and.len(error)>0.and. &
                    document_undo_stamp(w%document)==before)
                call invoke_command(w,undo_patch_command)
                call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
                call check('Parameter Undo also restores the face finish',roughness==35)
                call check('The same Undo restores the field on the selected face',scene%library%items(slot)%texture==image)
                call invoke_command(w,redo_patch_command)
                call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
                call check('Parameter Redo refreshes exactly the linked values',roughness==67)
                call check('One Redo restores the linked image and formula',scene%library%items(slot)%texture==updated.and. &
                    m%formula%text()=='frac(Sheen*u)')
                call m%mode%setCurrentText('Links')
                call m%parameter%setCurrentIndex(0)
                call m%link%click()
                call check('Unlink preserves the current literal',m%field(4)%text()=='67'.and.m%field(4)%isEnabled())
                call m%mode%setCurrentIndex(1)
                call m%detach%click()
                call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
                call check('Clearing a face restores its inherited value',roughness==-1)
                call m%mode%setCurrentIndex(1)
                call m%face%setCurrentIndex(0)
                call m%detach%click()
                call check('Detached material keeps its local finish',m%linked==0.and.m%field(3)%text()=='64')
                call m%reset%click()
            end associate
        end subroutine

        subroutine inline_scene_rename()
            character(:),allocatable :: original
            integer(int64) :: before
            logical :: ok

            call select_patch(box,3)
            original=single_patch_name(3,box,catalog=w%document%patches)
            before=document_undo_stamp(w%document)
            associate(view=>w%widgets%project_browser)
                call view%search%setText(original)
                call invoke_command(w,project_rename_command)
                ok=view%rename%isVisible().and.view%rename%text()==original.and..not.view%search%isVisible()
                call view%rename%setText(' ')
                call key(view%rename,Qt_Key_Return)
                ok=ok.and.view%rename%isVisible().and.document_undo_stamp(w%document)==before
                call key(view%rename,Qt_Key_Escape)
                ok=ok.and.view%search%isVisible().and.view%search%text()==original
                call invoke_command(w,project_rename_command)
                call view%rename%setText('Outdated')
                call rebuild_project_tree(w)
                call key(view%rename,Qt_Key_Return)
                call check('Inline rename rejects empty or stale edits and preserves Scene filters', &
                    ok.and.view%search%isVisible().and.view%search%text()==original.and.document_undo_stamp(w%document)==before)
                call invoke_command(w,project_rename_command)
                call view%rename%setText(original//' edited')
                call key(view%rename,Qt_Key_Return)
                ok=view%search%isVisible().and.view%search%text()==original.and. &
                    single_patch_name(3,box,catalog=w%document%patches)==original//' edited'
                if(document_undo_stamp(w%document)/=before)call invoke_command(w,undo_patch_command)
                call check('Renaming a filtered Scene row takes one Undo',ok.and.document_undo_stamp(w%document)==before.and. &
                    single_patch_name(3,box,catalog=w%document%patches)==original)
                call view%search%clear()
            end associate
        end subroutine

        subroutine ribbon_copies()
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
            call select_patch(box,3)
            call set_workspace_material(w,ok,problem,[10,20,30],140,metallic=100,roughness=28)
            before=document_undo_stamp(w%document)
            call duplicate%click()
            copy=active_patch_id(3,w%document%patches)
            call get_studio_material(w%document%scene,3,copy,rgb,opacity,metallic,roughness)
            ok=copy/=box.and.all(rgb==[10,20,30]).and.opacity==140.and.metallic==100.and.roughness==28
            call invoke_command(w,undo_patch_command)
            call check('Duplicate preserves the source appearance in one edit',ok.and.document_undo_stamp(w%document)==before)
            call select_patch(box,3)
            if(.not.offset%isEnabled())error stop 'No offset copy for the selected box'
            call w%window%resize(800,620)
            call QApplication_processEvents()
            panel_top=w%columns%y()
            call offset%click()
            call QApplication_processEvents()
            associate(t=>w%copy_tool)
                ok=t%active.and.t%bar%isVisible().and.t%kind==3.and.t%source%currentText()==single_patch_name(3,box,w%document%patches)
                ok=ok.and.w%columns%y()==panel_top.and.t%bar%height()<=w%tool_strip%height()
                call t%name%setText(' ')
                ok=ok.and..not.t%copy%isEnabled()
                call t%name%setText(t%source%currentText())
                call t%copy%click()
                ok=ok.and.t%active.and.document_undo_stamp(w%document)==before
                call key(t%name,Qt_Key_Escape)
                call check('Compact offset copy rejects invalid names and exits without an edit', &
                    ok.and..not.t%active.and.document_undo_stamp(w%document)==before)
                call offset%click()
                call read_single_patch_controls(3,source,box,w%document%patches)
                call t%name%setText('Offset box')
                call t%offset(3)%setValue(dz)
                call key(t%name,Qt_Key_Return)
                copy=active_patch_id(3,w%document%patches)
                call read_single_patch_controls(3,placed,copy,w%document%patches)
                delta=f%vector_to_local(placed%points(:,1)-source%points(:,1))
                call check('Enter copies along tilted local Z with display units and full precision', &
                    .not.t%active.and.single_patch_name(3,copy,w%document%patches)=='Offset box'.and. &
                    norm2(delta-[0.0_rk,0.0_rk,dz/10])<1.0e-12_rk)
            end associate
            call w%window%resize(1200,800)
            call QApplication_processEvents()
            call get_studio_material(w%document%scene,3,copy,rgb,opacity,metallic,roughness)
            ok=copy/=box.and.all(rgb==[10,20,30]).and.opacity==140.and.metallic==100.and.roughness==28
            call invoke_command(w,undo_patch_command)
            call check('Offset copy preserves the source appearance in one edit',ok.and.document_undo_stamp(w%document)==before)
            call invoke_command(w,undo_patch_command)
        end subroutine

        subroutine measure_and_isolate()
            type(qt_string),target :: result
            type(QToolButton) :: patch_pick,group_pick
            integer(int64) :: before
            logical :: ok

            call select_patch(box,3)
            before=document_undo_stamp(w%document)
            call QTimer_singleShot(0,read_measurement,result)
            call invoke_command(w,measure_geometry_command)
            call w%window%activateWindow()
            call QApplication_processEvents()
            ok=w%annotation%matches(w%document,[selection_target_t(selection_patch,box,3)])
            if(ok)ok=index(w%annotation%text,'Volume')>0.and.index(w%annotation%text,'mm³')>0
            call check('Measure pins the requested volume to the selected box',ok)
            w%document%display_unit=unit_cm
            ok=.not.w%annotation%matches(w%document,[selection_target_t(selection_patch,box,3)])
            w%document%display_unit=unit_mm
            ok=ok.and..not.w%annotation%matches(w%document,[selection_target_t(selection_patch,box+1,3)])
            call check('Measurement labels respect the current units and selection',ok)
            call w%widgets%project_browser%isolate%click()
            ok=w%isolation%count()==1.and.w%widgets%project_browser%isolate%isChecked()
            call w%widgets%project_browser%isolate%click()
            ok=ok.and.w%isolation%count()==0.and..not.w%widgets%project_browser%isolate%isChecked()
            call check('Scene isolation toggles in place without recording edits',ok.and.before==document_undo_stamp(w%document))
            call w%command_ribbon%findChild('studioPickPatchControlsButton',patch_pick)
            call w%command_ribbon%findChild('studioPickSharedControlsButton',group_pick)
            ok=.not.w%layers(4)
            call patch_pick%click()
            ok=ok.and.w%layers(4).and.group_pick%isChecked()
            call group_pick%click()
            ok=ok.and..not.w%layers(4).and..not.patch_pick%isChecked()
            call check('Patch and Multipatch share a temporary point picking mode',ok.and.before==document_undo_stamp(w%document))
        end subroutine

        subroutine check_ribbon_width()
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
            call check('All ribbon pages fit at compact desktop width',fits)
        end subroutine

        subroutine compact_workspace()
            type(QPoint) :: origin
            type(QPushButton) :: dismiss
            type(QTabBar) :: tabs
            type(QLabel) :: performance,caption
            type(QToolButton) :: parameters,measure
            type(QObject) :: group
            type(QWidget) :: quick,control
            type(QRect) :: last_tab
            real(rk) :: initial(3),bounds(4)
            type(viewport_camera) :: camera
            logical :: ok
            integer :: scene_width,mode_x,panel_top

            call w%window%resize(1180,740)
            call check_ribbon_width()
            call w%widgets%ribbon_tabs%setCurrentIndex(model_ribbon_tab)
            call select_patch(box,3)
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
            call check('Quality and cell layer inputs belong only to the tool row',ok.and..not.control%isNull())
            call w%command_ribbon%findChild('studioDesignParametersButton',parameters)
            call w%command_ribbon%findChild('studioMeasureButton',measure)
            group=parameters%parent()
            call group%findChild('ribbonCaption',caption)
            call check('Design has a full-size Parameters tile',caption%text()=='Design'.and.parameters%text()=='Parameters'.and. &
                .not.parameters%boolProperty('ribbonStacked').and.parameters%width()>=parameters%textWidth('Parameters'))
            group=measure%parent()
            call group%findChild('ribbonCaption',caption)
            origin=measure%mapTo(w%command_ribbon,QPoint(0,0))
            call check('Analysis keeps Measure in view at compact width',caption%text()=='Analysis'.and.measure%isVisible().and. &
                origin%x+measure%width()<=w%command_ribbon%width())
            call fit_around_panels(w)
            if(.not.prepare_camera(w,camera))error stop 'No camera to inspect box'
            initial=project_vertex(camera,f%point_to_world((lo+hi)/2))
            call mouse(QEvent_MouseButtonDblClick,initial(:2),Qt_LeftButton,Qt_LeftButton,w%surface)
            call QApplication_processEvents()
            call check('Double-clicking the tilted volume opens its Inspector',w%panels(8)%isVisible().and.w%live_scene%variant==box)
            call check('Inspector shows probe inputs for the selected volume',w%inspector%sections(1)%isVisible().and.w%probe_w%isVisible())
            call QApplication_processEvents()
            call w%probe_u%setValue(0.625_rk)
            call check('Moving the probe updates the overlay without invalidating the shaded frame', &
                abs(w%u-0.625_rk)<tol.and..not.w%surface%boolProperty('studioSceneNeedsPaint'))
            w%canvas_gesture%viewport_shared_hover=1
            call clear_viewport_hover(w)
            call check('Clearing a shared control hover preserves the shaded frame', &
                w%canvas_gesture%viewport_shared_hover==0.and..not.w%surface%boolProperty('studioSceneNeedsPaint'))
            w%canvas_gesture%viewport_hover=[3,box,1,1]
            call clear_viewport_hover(w)
            call check('Clearing a depth-tested hover still restores its surface',w%surface%boolProperty('studioSceneNeedsPaint'))
            call QApplication_processEvents()
            ok=.not.w%inspector%derivative_label%isVisible().and.index(w%probe_label%text(),'Patch')==0
            call w%inspector%derivative_toggle%click()
            call check('Probe shows the point once and expands to all volume derivatives on demand',ok.and. &
                w%inspector%derivative_label%isVisible().and.index(w%inspector%derivative_label%text(),'∂P/∂w')>0)
            call w%inspector%derivative_toggle%click()
            call w%widgets%interval_lower%setText('2')
            call w%widgets%interval_upper%setText('6')
            call invoke_command(w,apply_interval_command)
            ok=index(w%probe_label%text(),'Patch')>0.and.w%live_probe%parameters(w%knot_axis)>=2
            call invoke_command(w,undo_patch_command)
            call check('A nonunit patch shows its mapped probe parameter until Undo restores the unit interval', &
                ok.and.index(w%probe_label%text(),'Patch')==0.and..not.w%inspector%derivative_label%isVisible())
            call invoke_command(w,mesh_sizing_command)
            call QApplication_processEvents()
            if(.not.w%mesh_tool%bar%isVisible())error stop 'No live mesh toolbar'
            origin=w%mesh_tool%bar%mapTo(w%surface,QPoint(0,0))
            ok=w%mesh_tool%bar%width()>w%viewport_aperture%width().and.w%mesh_tool%idle%isActive()
            ok=ok.and..not.workspace_view_hit(w,real(origin%x+20,rk),real(origin%y+10,rk))
            call check('Compact mesh controls span the workspace and block canvas picking',ok)
            mode_x=w%mesh_tool%physical%x()
            call w%mesh_tool%physical%click()
            call QApplication_processEvents()
            ok=w%mesh_tool%size%isVisible().and..not.w%mesh_tool%counts(1)%isVisible()
            ok=ok.and.w%mesh_tool%physical%x()==mode_x.and.w%mesh_tool%physical%isChecked()
            call w%mesh_tool%by_cells%click()
            call QApplication_processEvents()
            ok=ok.and..not.w%mesh_tool%size%isVisible().and.w%mesh_tool%counts(1)%isVisible()
            call check('Switching mesh sizing keeps the mode control in place',ok.and.w%mesh_tool%physical%x()==mode_x)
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
            call check('Parameter tools keep the model centered and preserve Scene width',ok)
            call invoke_command(w,toggle_patch_inspection_command)
            call QApplication_processEvents()
            call QApplication_processEvents()
            ok=w%panels(8)%isVisible().and.w%panel_actions(8)%isChecked().and..not.w%panels(5)%isVisible()
            ok=ok.and.norm2(initial-[w%zoom,w%pan_x,w%pan_y])<tol
            call check('Closing parameter tools restores the Inspector and camera',ok)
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
            call check('Mesh sections only use the idle Mesh row without moving Scene',ok.and..not.w%widgets%canvas_mesh%panel%isVisible())
            call precise_knot()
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
            call check('Half-screen workspace makes room for the Inspector',ok.and.w%widgets%ribbon_tabs%tabText(model_ribbon_tab)=='')
            call check('The viewport controls fit on one row beside the Inspector', &
                w%viewport_controls%width()<=w%viewport_aperture%width().and.w%widgets%viewport_pick%y()==w%widgets%viewport_visibility%y().and. &
                w%widgets%viewport_visibility%isVisible().and.w%viewport_controls%height()<=36.and. &
                w%widgets%viewport_switch(3)%isVisible().and.w%widgets%viewport_switch(3)%y()==w%widgets%viewport_pick%y())
            call w%window%findChild('studioViewportPerformance',performance)
            call w%status%setPerformance(65,15.4_c_double,123.5_c_double)
            call check('The narrowest window keeps all three viewport metrics',performance%isVisible().and. &
                performance%text()=='65 fps · 15.4 ms · 123.5 MiB'.and.performance%textWidth(performance%text())+13<=performance%width().and. &
                performance%x()+performance%width()<=w%status%widget%width())
            call w%widgets%ribbon_tabs%findChild('qt_tabwidget_tabbar',tabs)
            call w%command_ribbon%findChild('studioRibbonQuickActions',quick)
            last_tab=tabs%tabRect(tabs%count()-1)
            origin=tabs%mapTo(w%command_ribbon,QPoint(last_tab%x+last_tab%width,0))
            call check('All ribbon tabs fit before the quick actions',origin%x<=quick%x())
            origin=parameters%mapTo(w%command_ribbon,QPoint(0,0))
            call parameters%click()
            call QApplication_processEvents()
            call check('The compact Design tile opens the shared project editor without scrolling', &
                origin%x>=0.and.origin%x+parameters%width()<=w%command_ribbon%width().and. &
                w%parameters%page%isVisible().and.w%parameters%feature==0)
            call w%parameters%inspect%click()
            w%pan_x=w%pan_x+30.0_rk
            initial=[w%zoom,w%pan_x,w%pan_y]
            call w%window%resize(1200,800)
            call QApplication_processEvents()
            call QApplication_processEvents()
            call check('Resizing preserves manual camera changes',norm2(initial-[w%zoom,w%pan_x,w%pan_y])<tol)
            call check('Widening the workspace restores Scene and ribbon labels', &
                w%panels(1)%isVisible().and.w%widgets%ribbon_tabs%tabText(model_ribbon_tab)=='Model')
        end subroutine

        subroutine precise_knot()
            type(QJsonObject) :: args,result,workspace
            integer(int64) :: before,inserted
            integer :: accepted
            real(rk) :: p(2)
            logical :: ok
            character(:),allocatable :: error

            before=document_undo_stamp(w%document)
            call edit_document_knots(w%document,3,box,w%knot_axis,0.5_c_double,1,.false.,accepted,error)
            if(accepted/=1)error stop 'Knot for the inline editor could not be inserted'
            inserted=document_undo_stamp(w%document)
            w%live_scene%valid=.false.
            call select_patch(box,3)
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
            call check('Assistant reads the active Split tool and switches back to Select Knot without an edit', &
                ok.and.result%boolValue('ok').and.w%domain_knot_tool==0.and.document_undo_stamp(w%document)==inserted)
            call args%delete()
            call result%delete()
            ! The ruler grows when the Split row closes. Resolve its anchor after Qt lays it out.
            call QApplication_processEvents()
            if(.not.domain_knot_anchor(w,w%knot_axis,0.5_rk,p(1),p(2)))error stop 'Missing editable knot'
            call mouse(QEvent_MouseButtonDblClick,p,Qt_LeftButton,Qt_LeftButton)
            ok=w%knot_exact%isVisible().and.w%knot_exact%text()=='0.5'
            call w%knot_exact%setText('0.4')
            ok=ok.and.allocated(w%knot_drag_grid%points).and.w%knot_drag_plot%valid
            call key(w%knot_exact,Qt_Key_Escape)
            ok=ok.and..not.w%knot_exact%isVisible().and..not.allocated(w%knot_drag_grid%points).and..not.w%knot_drag_plot%valid
            call check('Double-click previews the knot on the volume and basis and Esc cancels it',ok.and.document_undo_stamp(w%document)==inserted)
            call mouse(QEvent_MouseButtonDblClick,p,Qt_LeftButton,Qt_LeftButton)
            call w%knot_exact%setText('1')
            call key(w%knot_exact,Qt_Key_Return)
            ok=w%knot_exact%isVisible().and.w%knot_exact%text()=='1'.and.document_undo_stamp(w%document)==inserted
            call w%knot_exact%setText('0.375')
            call key(w%knot_exact,Qt_Key_Return)
            ok=ok.and.any(w%live_knot_groups==0.375_rk).and..not.w%knot_exact%isVisible()
            call invoke_command(w,undo_patch_command)
            ok=ok.and.document_undo_stamp(w%document)==inserted.and.any(w%live_knot_groups==0.5_rk)
            call invoke_command(w,undo_patch_command)
            call check('Exact knot input rejects a boundary collision and saves a valid move as one edit',ok.and.document_undo_stamp(w%document)==before)
            call invoke_command(w,domain_probe_command)
        end subroutine

        subroutine exact_patch_inputs()
            integer(int64) :: before,inserted
            integer :: volumes
            logical :: ok

            call select_patch(box,3)
            before=document_undo_stamp(w%document)
            call invoke_command(w,edit_interval_axis_base+3)
            call QApplication_processEvents()
            ok=w%panels(5)%isVisible().and.w%knot_axis==3.and.w%widgets%interval_lower%isVisible()
            call w%widgets%interval_lower%setText('2')
            call w%widgets%interval_upper%setText('6')
            call key(w%widgets%interval_upper,Qt_Key_Return)
            ok=ok.and.all(w%live_scene%bounds(:,3)==[2.0_rk,6.0_rk])
            call invoke_command(w,undo_patch_command)
            call check('Set domain edits the W bounds in Parameter Space with one Undo',ok.and.document_undo_stamp(w%document)==before)

            call select_patch(box,3)
            call invoke_command(w,insert_knot_command)
            call w%knot_buttons(2)%click()
            call QApplication_processEvents()
            associate(e=>w%widgets%knot_inputs)
                call e%value%setText('1')
                call key(e%value,Qt_Key_Return)
                ok=e%value%isVisible().and..not.e%action%isEnabled().and.document_undo_stamp(w%document)==before
                call e%value%setText('0.375')
                ok=ok.and.e%copies%maximum()==w%live_scene%degree(2)+1
                call key(e%value,Qt_Key_Return)
                inserted=document_undo_stamp(w%document)
                call check('Insert rejects endpoints and accepts an exact V knot on the ruler', &
                    ok.and.w%knot_axis==2.and.count(w%live_knots==0.375_rk)==1.and.inserted/=before)

                call w%knot_buttons(1)%click()
                call invoke_command(w,remove_knot_command)
                call QApplication_processEvents()
                ok=e%groups%isVisible().and.e%groups%currentText()=='0.375'.and.e%copies%maximum()==1.and.w%knot_axis==2
                call e%action%click()
                ok=ok.and..not.any(w%live_knots==0.375_rk)
                call invoke_command(w,undo_patch_command)
                ok=ok.and.document_undo_stamp(w%document)==inserted
                call invoke_command(w,undo_patch_command)
                call check('Remove finds the populated direction, limits copies and leaves one edit per action', &
                    ok.and.document_undo_stamp(w%document)==before)

                call select_patch(box,3)
                volumes=single_patch_count(3,w%document%patches)
                call invoke_command(w,split_patch_command)
                call QApplication_processEvents()
                ok=e%value%isVisible().and..not.e%copies%isVisible().and.e%action%text()=='Split'
                call e%value%setText('0.25')
                call key(e%value,Qt_Key_Return)
                ok=ok.and.single_patch_count(3,w%document%patches)==volumes+1
                call invoke_command(w,undo_patch_command)
                call check('Split accepts the exact ruler value and undoes both pieces together',ok.and.document_undo_stamp(w%document)==before)
            end associate
            call select_patch(box,3)
            call invoke_command(w,domain_probe_command)
        end subroutine

        subroutine patch_refinement()
            integer(int64) :: before,elevated
            integer :: degree(3),controls(3),panel_top
            logical :: ok

            call select_patch(box,3)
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
                call check('Elevate adjusts the selected degree without shifting the workspace',ok.and.elevated/=before.and. &
                    all(w%live_scene%degree==degree+[0,1,0]).and.w%columns%y()==panel_top.and..not.r%active)

                call select_patch(box,3)
                call invoke_command(w,reduce_degree_command)
                call r%direction(2)%click()
                call r%value%setText('-1')
                call key(r%value,Qt_Key_Return)
                ok=r%active.and.r%value%isVisible().and.document_undo_stamp(w%document)==elevated
                call r%value%setText('1e-8')
                call key(r%value,Qt_Key_Return)
                call check('Reduce keeps invalid tolerance editable and accepts a corrected value',ok.and..not.r%active.and. &
                    all(w%live_scene%degree==degree).and.document_undo_stamp(w%document)/=elevated)
                call invoke_command(w,undo_patch_command)
                ok=document_undo_stamp(w%document)==elevated.and.all(w%live_scene%degree==degree+[0,1,0])
                call invoke_command(w,undo_patch_command)
                call check('Elevation and reduction have distinct Undo steps',ok.and.document_undo_stamp(w%document)==before.and. &
                    all(w%live_scene%degree==degree))

                call select_patch(box,3)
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
                call check('Refine All combines elevation and subdivision in one Undo after a no-op',ok.and. &
                    document_undo_stamp(w%document)==before.and.all(w%live_scene%control_counts==controls))

                call select_patch(box,3)
                call invoke_command(w,reduce_degree_command)
                call r%value%setText('0')
                call key(r%value,Qt_Key_Escape)
                call check('Escape closes refinement without editing the patch',.not.r%active.and.document_undo_stamp(w%document)==before)
            end associate
        end subroutine

        subroutine ruler_sections()
            integer(int64) :: before
            real(rk) :: pos(3),a(2),b(2),section_at
            integer :: op,kind,i,old_count
            logical :: ok

            do op=1,2
                call select_patch(box,3)
                before=document_undo_stamp(w%document)
                kind=merge(2,3,op==1)
                old_count=single_patch_count(kind,w%document%patches)
                call invoke_command(w,merge(extract_section_command,extract_patch_command,op==1))
                call QApplication_processEvents()
                if(w%extraction%handles/=op)error stop 'Missing extraction ruler'
                if(.not.domain_knot_anchor(w,w%knot_axis,w%extraction%values(1),a(1),a(2)))error stop 'Missing ruler anchor'
                if(.not.domain_knot_anchor(w,w%knot_axis,0.33_rk,b(1),b(2)))error stop 'Missing ruler target'
                call mouse(QEvent_MouseButtonPress,a,Qt_LeftButton,Qt_LeftButton)
                call mouse(QEvent_MouseMove,b,Qt_NoButton,Qt_LeftButton)
                ok=abs(w%extraction%values(1)-0.33_rk)<0.02_rk.and.allocated(w%extraction%guides(1)%points)
                if(ok)then
                    section_at=lo(w%knot_axis)+w%extraction%values(1)*(hi(w%knot_axis)-lo(w%knot_axis))
                    do i=1,size(w%extraction%guides(1)%points,2)
                        pos=f%point_to_local(w%extraction%guides(1)%points(:,i))
                        ok=ok.and.abs(pos(w%knot_axis)-section_at)<tol
                    end do
                end if
                ok=ok.and.document_undo_stamp(w%document)==before
                call mouse(QEvent_MouseButtonRelease,b,Qt_LeftButton,Qt_NoButton)
                if(op==2)then
                    call w%extraction%field(2)%setText('0.1')
                    ok=ok.and..not.w%extraction%ready
                    call w%extraction%field(2)%setText('0.83')
                    ok=ok.and.document_undo_stamp(w%document)==before
                    call key(w%extraction%field(op),Qt_Key_Return)
                end if
                ok=ok.and.single_patch_count(kind,w%document%patches)==old_count+1
                call invoke_command(w,undo_patch_command)
                call check('Drag extraction ruler and commit one '//merge('section','range  ',op==1),ok.and.document_undo_stamp(w%document)==before)
            end do
        end subroutine

        subroutine lattice_drags()
            type(viewport_camera) :: camera
            integer(int64) :: before,first
            real(rk) :: pos(3),a(2),b(2)
            real(rk),allocatable :: handles(:,:)
            integer :: i
            logical :: ok

            call select_patch(box,3)
            call frame_workspace_scene(w)
            before=document_undo_stamp(w%document)
            call invoke_command(w,deform_command)
            call QApplication_processEvents()
            call set_viewport_orientation(w,1)
            do i=1,3
                if(.not.allocated(w%deformation%draft))error stop 'Lattice closed during editing'
                handles=w%deformation%handles
                if(.not.prepare_camera(w,camera))error stop 'Missing lattice camera'
                pos=project_vertex(camera,handles(1,:))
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
            call check('Two lattice drags keep their handles and undo separately after cancelling a third',ok.and.document_undo_stamp(w%document)==before)
        end subroutine

        subroutine circle_weight()
            type(single_patch_controls) :: c
            integer(int64) :: before
            real(rk),allocatable :: plot(:,:)
            real(rk) :: reference(3)
            integer :: circle,point
            logical :: ok

            call invoke_command(w,primitive_command+circle_shape)
            call construction_click(w,430.0_rk,370.0_rk)
            call w%tool%dimension_input(1)%setText('12')
            call key(w%tool%dimension_input(1),Qt_Key_Return)
            circle=w%live_scene%variant
            call read_single_patch_controls(1,c,circle,w%document%patches)
            if(.not.c%valid)error stop 'Exact rational circle was not created'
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
            call key(w%control_fields%field(4),Qt_Key_Escape)
            ok=ok.and..not.w%control_fields%editing.and.document_undo_stamp(w%document)==before
            ok=ok.and..not.w%control_fields%ready
            call w%control_fields%field(4)%setText('1.25')
            call w%strip%dismiss(exit_control)%click()
            call display_control_fields(w,point,c%points(:,point),c%weights(point),unit_mm)
            call check('Closing the point editor keeps the selection and discards an unfinished weight', &
                w%selected_control==point.and..not.w%control_fields%bar%isVisible().and.document_undo_stamp(w%document)==before)
            call apply_workspace_selection(w,selection_target_t(selection_control,circle,1,item=point),selection_replace)
            call QApplication_processEvents()
            call check('Picking the same point reopens its fields',w%control_fields%bar%isVisible())
            call w%control_fields%field(4)%setText('1.5')
            call key(w%control_fields%field(4),Qt_Key_Return)
            call read_single_patch_controls(1,c,circle,w%document%patches)
            ok=ok.and.abs(c%weights(point)-1.5_rk)<tol.and.all(c%points(:,point)==reference)
            if(allocated(plot))ok=ok.and.maxval(abs(w%live_plot%values-plot))<tol
            call invoke_command(w,undo_patch_command)
            call read_single_patch_controls(1,c,circle,w%document%patches)
            call check('Rational circle weight and basis update together, cancel and undo exactly',ok.and.c%weights(point)<1.and.document_undo_stamp(w%document)==before)
        end subroutine

        subroutine pattern_copies()
            type(viewport_camera) :: camera
            type(single_patch_controls) :: c
            integer(int64) :: before
            real(rk) :: center(3),pos(3),a(2),b(2)
            character(8),parameter :: pattern_label(3)=[character(8)::'mirror','linear','circular']
            integer :: op,old_count
            logical :: ok

            do op=mirror_command,circular_pattern_command
                call select_patch(box,3)
                before=document_undo_stamp(w%document)
                old_count=single_patch_count(3,w%document%patches)
                call invoke_command(w,op)
                if(op==mirror_command)then
                    call frame_workspace_scene(w)
                    if(.not.prepare_camera(w,camera))error stop 'Mirror camera'
                    call read_single_patch_controls(3,c,box,w%document%patches)
                    center=sum(c%points,dim=2)/size(c%points,2)
                    pos=project_vertex(camera,center)
                    call w%tool%reference%click()
                    call construction_click(w,pos(1),pos(2))
                    ok=.not.w%tool%picking_reference.and.maxval(abs(matmul(transpose(f%axes),w%tool%direction)))>1.0_rk-tol
                    call check('A picked box face supplies the mirror plane',ok)
                else
                    call w%tool%copies%setValue(2)
                end if
                if(op==linear_pattern_command)then
                    call w%tool%value%setText('-')
                    call w%tool%copies%setValue(3)
                    call check('Changing copies cannot revive a pattern with invalid spacing',.not.w%tool%ready)
                    call w%tool%copies%setValue(2)
                    call w%tool%spacing%setCurrentIndex(1)
                    call w%tool%axis%setCurrentIndex(3)
                    call w%tool%axis_vector(1)%setText('0')
                    call w%tool%value%setText('10')
                    call check('Custom pattern direction rejects a zero vector', &
                        .not.w%tool%ready.and.w%diagnostic%cause%get_code()==1287.and.document_undo_stamp(w%document)==before)
                    call w%tool%axis_vector(2)%setText('1')
                    call check('Correcting the direction clears the pattern error',w%tool%ready.and.w%diagnostic%cause%ok)
                end if
                call w%tool%value%setText('15')
                ok=w%tool%ready.and.document_undo_stamp(w%document)==before
                if(op==circular_pattern_command)then
                    call w%tool%value%setText('-180')
                    call check('The live bar identifies the copy returning to the source', &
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
                    call check('Compact pattern inputs keep the custom direction and point when widened', &
                        ok.and.w%tool%origin_row%isVisible().and.w%tool%vector_row%isVisible().and.w%tool%ready.and. &
                        w%tool%axis_vector(3)%text()=='1.000000001'.and.w%tool%axis_origin(2)%text()=='0.125'.and. &
                        document_undo_stamp(w%document)==before)
                    call w%tool%axis_origin(2)%setText('0')
                    call w%tool%axis%setCurrentIndex(2)
                    call w%tool%spacing%setCurrentIndex(2)
                    call w%tool%reverse%setChecked(.true.)
                    call check('Full circle works without a step angle',w%tool%ready.and..not.w%tool%value%isEnabled())
                    call w%tool%spacing%setCurrentIndex(0)
                    if(.not.prepare_camera(w,camera))error stop 'Pattern camera'
                    pos=project_vertex(camera,w%tool%reference_origin)
                    a=pos(:2)+42*[cosd(15.0_rk),-sind(15.0_rk)]
                    b=pos(:2)+42*[cosd(35.0_rk),-sind(35.0_rk)]
                    call construction_click(w,a(1),a(2))
                    call construction_move(w,b(1),b(2))
                    call check('The circular handle follows the pointer without recording an edit',w%tool%drag.and.abs(w%tool%amount-35.0_rk)<tol.and.document_undo_stamp(w%document)==before)
                    call construction_release(w,b(1),b(2))
                else
                    call finish_canvas_construction(w)
                end if
                ok=ok.and.single_patch_count(3,w%document%patches)==old_count+merge(1,2,op==mirror_command)
                call invoke_command(w,undo_patch_command)
                call check('Direct copies preserve one Undo for '//trim(pattern_label(op-mirror_command+1)),ok.and.document_undo_stamp(w%document)==before)
            end do
        end subroutine

        subroutine profile_corners()
            type(viewport_camera) :: camera
            integer(int64) :: before
            real(rk) :: pos(3)
            integer :: op,poly,old_count
            logical :: ok

            call add_corner_profile(w,poly)
            do op=fillet_command,chamfer_command
                call select_patch(poly,1)
                call frame_workspace_scene(w)
                before=document_undo_stamp(w%document)
                old_count=single_patch_count(1,w%document%patches)
                call invoke_command(w,op)
                if(.not.prepare_camera(w,camera))error stop 'Corner camera'
                pos=project_vertex(camera,w%tool%corner_points(:,1))
                call construction_click(w,pos(1),pos(2))
                call w%tool%value%setText('2')
                if(op==chamfer_command)then
                    call w%tool%asymmetric%setChecked(.true.)
                    call w%tool%outgoing%setText('-')
                    call check('Chamfer requires a valid outgoing setback',.not.w%tool%ready)
                    call w%tool%outgoing%setText('1.5')
                end if
                ok=w%tool%ready.and.document_undo_stamp(w%document)==before
                call finish_canvas_construction(w)
                ok=ok.and.single_patch_count(1,w%document%patches)==old_count+1
                call invoke_command(w,undo_patch_command)
                call check('Pick and finish a profile '//merge('fillet ','chamfer',op==fillet_command),ok.and.document_undo_stamp(w%document)==before)
            end do
        end subroutine

        subroutine key(field,code)
            type(QLineEdit),intent(inout) :: field
            integer,intent(in) :: code
            type(QKeyEvent) :: event
            logical :: delivered
            call field%setFocus()
            call QApplication_processEvents()
            event=QKeyEvent(QEvent_KeyPress,code)
            delivered=QCoreApplication_sendEvent(field,event)
            call event%delete()
        end subroutine
        subroutine mouse(t,p,button,buttons,receiver)
            integer,intent(in) :: t,button,buttons
            class(QWidget),optional,intent(in) :: receiver
            real(rk),intent(in) :: p(2)
            type(QMouseEvent) :: event
            logical :: delivered
            event=QMouseEvent(t,p(1),p(2),button,buttons=buttons)
            if(present(receiver))then
                delivered=QCoreApplication_sendEvent(receiver,event)
            else
                delivered=QCoreApplication_sendEvent(w%domain,event)
            end if
            call event%delete()
        end subroutine
        subroutine select_patch(id,rank)
            integer,intent(in) :: id,rank
            call apply_workspace_selection(w,selection_target_t(selection_patch,id,rank),selection_replace)
        end subroutine
        subroutine check(name,passed)
            character(*),intent(in) :: name
            logical,intent(in) :: passed
            call ut%test(ti)%check(name=name,group='studio_widgets',res=passed,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine

    subroutine check_direct_assembly(s)
        type(studio_t),intent(inout),target :: s
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        type(document_undo_result_t) :: undone
        integer(int64) :: before
        character(:),allocatable :: error
        before=document_undo_stamp(s%document)
        json=QJsonDocument_fromJson('{"assembly":"Pair","outputs":[1,2],"steps":['// &
            '{"op":"box","name":"Left","origin":[0,0,0],"values":[1,1,1]},'// &
            '{"op":"box","name":"Right","origin":[1,0,0],"values":[1,1,1]}], '// &
            '"expected":[{"patch_a":1,"side_a":2,"patch_b":2,"side_b":1}]}')
        args=json%object()
        result=QJsonObject()
        call build_model(s,args,result,error)
        if(len(error)>0)error stop error
        if(allocated(s%construction).or..not.result%contains('assembly'))error stop 'Direct assembly required another step'
        call undo_document_edit(s%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(s%document)/=before)error stop 'Direct assembly did not undo as one edit'
        call result%delete()
        call args%delete()
        call json%delete()

    end subroutine

    subroutine check_joined_knot_changes(ut,ti,s,first,second)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: first,second
        type(single_patch_scene) :: shape
        type(document_undo_result_t) :: undone
        integer(int64) :: before,after
        integer :: accepted,i
        integer :: ids(2)
        logical :: changed,ok
        character(:),allocatable :: error
        real(c_double),allocatable :: knots(:)

        ids=[first,second]
        before=document_undo_stamp(s%document)
        call edit_document_knots(s%document,3,first,2,0.5_c_double,1,.false.,accepted,error)
        ok=len(error)==0.and.accepted==1
        after=document_undo_stamp(s%document)
        do i=1,size(ids)
            call read_single_patch_scene(3,shape,ids(i),s%document%patches)
            knots=shape%axes(2)%knots
            ok=ok.and.count(knots==0.5_c_double)==1
        end do
        where(knots==0.5_c_double)knots=0.6_c_double
        call move_document_knots(s%document,3,second,2,knots,changed,error)
        ok=ok.and..not.changed.and.len(error)>0.and.document_undo_stamp(s%document)==after
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==before
        call ut%test(ti)%check(name='Knot insertion reaches both joined faces and an incompatible move is rejected',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_linked_refinement(ut,ti,s,group,ids)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer,intent(in) :: group,ids(2)
        type(studio_t),intent(inout),target :: s
        type(single_patch_scene) :: shape
        type(document_undo_result_t) :: undone
        integer(int64) :: before
        logical :: ok
        integer :: member,degree

        before=document_undo_stamp(s%document)
        call select_multipatch_group(s,group,reveal=.false.)
        call read_single_patch_scene(3,shape,ids(1),s%document%patches)
        degree=shape%degree(2)
        call invoke_command(s,insert_assembly_knot_command)
        associate(r=>s%refinement)
            ok=r%active.and.r%assembly==group.and.r%member%count()==2
            call r%member%setCurrentIndex(1)
            call r%direction(2)%click()
            call r%value%setText('1.5')
            call settle()
            call check('An invalid joined knot changes no patch and shows no affected members',ok.and.r%patch==ids(2).and. &
                .not.r%action%isEnabled().and.r%affected%count()==0.and.document_undo_stamp(s%document)==before)
            call r%value%setText('0.625')
            call settle()
            ok=r%affected%count()==3.and.allocated(s%refinement_preview_patches)
            if(ok)ok=all(s%refinement_preview_patches(ids)).and.index(r%affected%itemText(1),'V = 0.625')>0
            call check('The refinement bar lists both joined V directions before editing',ok.and.document_undo_stamp(s%document)==before)
            call r%action%click()
            ok=.not.r%active.and..not.allocated(s%refinement_preview_patches)
            do member=1,2
                call read_single_patch_scene(3,shape,ids(member),s%document%patches)
                ok=ok.and.count(shape%axes(2)%knots==0.625_c_double)==1
            end do
            call undo_document_edit(s%document,undone)
            call check('A single Undo restores the connected knot edit',ok.and.undone%changed.and.document_undo_stamp(s%document)==before)
            call select_multipatch_group(s,group,reveal=.false.)
            call invoke_command(s,elevate_assembly_degree_command)
            call r%direction(2)%click()
            call r%action%click()
            ok=.not.r%active.and..not.r%update_timer%isActive()
            do member=1,2
                call read_single_patch_scene(3,shape,ids(member),s%document%patches)
                ok=ok.and.shape%degree(2)==degree+1
            end do
            call undo_document_edit(s%document,undone)
            call check('Elevate works before the highlight timer fires and creates one edit',ok.and.undone%changed.and. &
                document_undo_stamp(s%document)==before)
            call select_multipatch_group(s,group,reveal=.false.)
            call invoke_command(s,insert_assembly_knot_command)
            call s%strip%dismiss_editor()
            call check('Leaving refinement cancels the queued highlight',.not.r%active.and..not.r%update_timer%isActive().and. &
                .not.allocated(s%refinement_preview_patches).and.document_undo_stamp(s%document)==before)
        end associate
    contains
        subroutine settle()
            integer :: i
            do i=1,200
                call QApplication_processEvents()
                if(.not.s%refinement%update_timer%isActive())return
                call QThread_msleep(5)
            end do
            error stop 'Refinement timer did not finish'
        end subroutine
        subroutine check(name,result)
            character(*),intent(in) :: name
            logical,intent(in) :: result
            call ut%test(ti)%check(name=name,group='studio_widgets',res=result,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine

    subroutine check_live_mesh(ut,ti,s,group)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer,intent(in) :: group
        type(studio_t),intent(inout),target :: s
        type(document_undo_result_t) :: undone
        integer(int64) :: initial,first,manual,shown
        logical :: ok
        integer :: i
        initial=document_undo_stamp(s%document)
        call select_multipatch_group(s,group,reveal=.false.)
        call invoke_command(s,mesh_sizing_command)
        if(.not.s%mesh_tool%active)error stop 'Mesh ribbon did not open the viewport controls'
        do i=1,3
            call s%mesh_tool%counts(i)%setValue(2)
        end do
        call s%mesh_tool%conforming%setChecked(.true.)
        call s%mesh_tool%member%setCurrentIndex(2)
        call s%mesh_tool%counts(1)%setValue(3)
        call s%mesh_tool%member%setCurrentIndex(0)
        if(s%mesh_tool%counts(1)%value()/=0)error stop 'Per-patch cell counts were lost when returning to the assembly'
        call s%mesh_tool%finer%click()
        ok=s%mesh_tool%counts_label%text()=='160 cells'.and.all(s%mesh_tool%count_range(:,1)==[4,6])
        ok=ok.and.document_undo_stamp(s%document)==initial
        call settle()
        if(.not.allocated(s%document%meshes))error stop 'Refined mesh did not publish'
        first=document_undo_stamp(s%document)
        ok=ok.and.s%document%meshes(1)%elements==160.and.allocated(s%document%meshes(1)%connected_cells)
        ok=ok.and.all(s%mesh_tool%cells(1,:)==[4,6]).and.all(s%mesh_tool%cells(2:,:)==4)
        call ut%test(ti)%check(name='Finer preserves individual patch counts and shared face connectivity',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call s%mesh_tool%coarser%click()
        call s%mesh_tool%finer%click()
        call settle()
        ok=document_undo_stamp(s%document)==first
        call invoke_command(s,mesh_edges_command)
        ok=ok.and.s%mesh_tool%active.and..not.s%document%meshes(1)%visible
        call s%mesh_tool%coarser%click()
        call invoke_command(s,mesh_edges_command)
        shown=document_undo_stamp(s%document)
        ok=ok.and.s%mesh_tool%active.and.s%document%meshes(1)%visible.and.shown/=first
        call settle()
        ok=ok.and.s%mesh_tool%active.and.s%document%meshes(1)%elements==20
        call ut%test(ti)%check(name='Mesh visibility preserves live sizing and pending changes',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        ok=size(s%document%meshes)==1.and.s%document%meshes(1)%elements==20.and.all(s%mesh_tool%cells(1,:)==[2,3])
        call s%mesh_tool%coarser%click()
        call settle()
        ok=ok.and.s%document%meshes(1)%elements==3.and.all(s%mesh_tool%cells(1,:)==[1,2])
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.s%document%meshes(1)%elements==20
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==shown.and.s%document%meshes(1)%elements==160
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and..not.s%document%meshes(1)%visible
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==first.and.s%document%meshes(1)%visible
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==initial
        call ut%test(ti)%check(name='Coarser rounds up with separate Undo for each remesh and visibility change',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call select_multipatch_group(s,group,reveal=.false.)
        call invoke_command(s,mesh_sizing_command)
        do i=1,3
            call s%mesh_tool%counts(i)%setValue(2)
        end do
        call s%mesh_tool%conforming%setChecked(.true.)
        call s%mesh_tool%physical%click()
        call s%mesh_tool%size%setText('6')
        call s%mesh_tool%finer%click()
        ok=s%mesh_tool%size%text()=='3'
        call s%mesh_tool%coarser%click()
        call settle()
        ok=ok.and.s%mesh_tool%size%text()=='6'.and.document_undo_stamp(s%document)/=initial
        call ut%test(ti)%check(name='Density buttons halve and double the target in display units',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        ok=allocated(s%mesh_tool%target_cells).and.s%document%meshes(1)%target_size>0
        ok=ok.and.all(s%mesh_tool%cells==s%mesh_tool%target_cells)
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==initial
        call select_multipatch_group(s,group,reveal=.false.)
        call invoke_command(s,mesh_sizing_command)
        do i=1,3
            call s%mesh_tool%counts(i)%setValue(2)
        end do
        call s%mesh_tool%conforming%setChecked(.true.)
        call s%mesh_tool%physical%click()
        ok=ok.and..not.s%mesh_tool%by_cells%isChecked()
        call s%mesh_tool%by_cells%click()
        call QApplication_processEvents()
        ok=ok.and.s%mesh_tool%by_cells%isChecked().and..not.s%mesh_tool%physical%isChecked()
        ok=ok.and.s%mesh_tool%counts_label%text()=='16 cells'
        call ut%test(ti)%check(name='Live target sizing creates a mesh with one Undo and cell inputs survive a mode switch',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call settle()
        if(.not.allocated(s%document%meshes))error stop 'Background mesh did not publish'
        ok=size(s%document%meshes)==1.and.s%document%meshes(1)%elements==16.and.allocated(s%document%meshes(1)%connected_cells)
        call ut%test(ti)%check(name='Viewport sizing builds one connected hex mesh',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        first=document_undo_stamp(s%document)
        call s%mesh_tool%counts(1)%setValue(3)
        call s%mesh_tool%counts(1)%setValue(4)
        ok=s%document%meshes(1)%elements==16.and.document_undo_stamp(s%document)==first
        call settle()
        ok=ok.and.s%document%meshes(1)%elements==32.and.size(s%document%meshes)==1
        manual=document_undo_stamp(s%document)
        call s%mesh_tool%physical%setChecked(.true.)
        call s%mesh_tool%size%setText('6')
        call settle()
        ok=ok.and.s%document%meshes(1)%target_size>0.and.allocated(s%document%meshes(1)%connected_cells)
        ok=ok.and.all(s%document%meshes(1)%parts(1)%samples-1==s%mesh_tool%cells(:,1))
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==manual.and.s%document%meshes(1)%elements==32
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.s%document%meshes(1)%elements==16.and.document_undo_stamp(s%document)==first
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==initial
        call ut%test(ti)%check(name='Two quick size changes replace the displayed mesh in one Undo',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call select_multipatch_group(s,group,reveal=.false.)
    contains
        subroutine settle()
            integer(int64) :: start,now,rate
            call system_clock(start,rate)
            do
                call QApplication_processEvents()
                if(.not.associated(s%mesh_tool%job).and..not.s%mesh_tool%idle%isActive())exit
                call system_clock(now)
                if(now-start>15*rate)error stop 'Mesh job did not finish in the Qt event loop'
                call QThread_msleep(5)
            end do
        end subroutine
    end subroutine

    subroutine check_canvas_primitives(ut,ti,s)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        integer(int64) :: stamp,profile_stamp
        integer :: op,i,profile
        integer,parameter :: shapes(*)=[point_shape,line_shape,circle_shape,arc_shape,rectangle_shape,box_shape,cylinder_shape,tube_shape]
        logical :: ok,transformed

        call s%surface%resize(960,720)
        call look_normal_to_frame(s)
        s%snap_enabled=.false.
        ok=.true.
        transformed=.false.
        stamp=document_undo_stamp(s%document)
        do i=1,size(shapes)
            op=shapes(i)
            call invoke_command(s,primitive_command+op)
            call construction_click(s,400.0_rk,330.0_rk)
            if(op/=point_shape)then
                call construction_move(s,432.0_rk,346.0_rk)
                call construction_click(s,432.0_rk,346.0_rk)
            end if
            if(op==tube_shape)call construction_click(s,464.0_rk,362.0_rk)
            if(any(op==[arc_shape,box_shape,cylinder_shape,tube_shape]))then
                call s%tool%value%setText('5')
                call finish_canvas_construction(s)
            end if
            if(s%tool%command/=0.or.document_undo_stamp(s%document)==stamp)then
                ok=.false.
                exit
            end if
            if(op==line_shape)then
                profile=s%live_scene%variant
                profile_stamp=document_undo_stamp(s%document)
                transformed=.true.
                call check_profile(extrude_operation)
                call check_profile(revolve_operation)
            end if
            call invoke_command(s,undo_patch_command)
            ok=ok.and.document_undo_stamp(s%document)==stamp
        end do
        call ut%test(ti)%check(name='All eight viewport primitives can start an empty project',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Inline extrusion and revolution each commit the picked profile once',group='studio_widgets',res=transformed,expected=.true.)
        ti=ti+1
    contains
        subroutine check_profile(operation)
            integer,intent(in) :: operation
            call apply_workspace_selection(s,selection_target_t(selection_patch,profile,1),selection_replace)
            call invoke_command(s,construction_command+operation-1)
            call s%tool%value%setText('35')
            transformed=transformed.and.allocated(s%tool%candidate%geometry).and.s%tool%kind==2
            transformed=transformed.and.document_undo_stamp(s%document)==profile_stamp
            call finish_canvas_construction(s)
            transformed=transformed.and.document_undo_stamp(s%document)/=profile_stamp
            call invoke_command(s,undo_patch_command)
            transformed=transformed.and.document_undo_stamp(s%document)==profile_stamp
        end subroutine
    end subroutine

    subroutine check_canvas_construction(ut,ti,s)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        type(document_undo_result_t) :: undone
        integer(int64) :: stamp
        type(coordinate_frame) :: work,plane
        integer :: saved_plane
        logical :: ok
        saved_plane=s%grid_plane
        s%grid_plane=plane_yz
        work=s%document%frames%current()
        plane=work%on_plane(plane_yz)
        call look_normal_to_frame(s)
        s%snap_enabled=.false.
        stamp=document_undo_stamp(s%document)
        call invoke_command(s,primitive_command+rectangle_shape)
        call construction_click(s,400.0_rk,330.0_rk)
        call construction_move(s,460.0_rk,375.0_rk)
        ok=allocated(s%tool%grid%points).and.document_undo_stamp(s%document)==stamp
        ok=ok.and.all(s%tool%frame%axes==plane%axes)
        call cancel_canvas_construction(s)
        ok=ok.and..not.allocated(s%tool%grid%points).and.document_undo_stamp(s%document)==stamp
        call ut%test(ti)%check(name='The live rectangle follows the pointer and cancels without history',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call invoke_command(s,primitive_command+box_shape)
        call construction_click(s,400.0_rk,330.0_rk)
        call construction_move(s,460.0_rk,375.0_rk)
        ok=allocated(s%tool%grid%points).and.s%tool%kind==2.and..not.allocated(s%tool%candidate%geometry)
        call construction_click(s,460.0_rk,375.0_rk)
        call s%tool%value%setText('5')
        ok=ok.and.s%tool%kind==3.and.document_undo_stamp(s%document)==stamp
        call finish_canvas_construction(s)
        ok=ok.and.s%tool%command==0.and.document_undo_stamp(s%document)/=stamp
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==stamp
        call ut%test(ti)%check(name='The box footprint and exact height create one undoable volume',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        s%grid_plane=saved_plane
    end subroutine

    subroutine check_transform_coordinates(ut,ti,s,group,frame,ids)
        type(nurbs_volume) :: solid
        logical :: matched
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: group,ids(2)
        type(coordinate_frame),intent(in) :: frame
        type(single_patch_controls) :: before(2),current
        type(document_undo_result_t) :: undone
        type(viewport_camera) :: camera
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
            call read_single_patch_controls(3,before(member),ids(member),s%document%patches)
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
                if(.not.prepare_camera(s,camera))error stop 'No camera for transform test'
                axis=merge(1,3,op==3)
                select case(route)
                case(1,5)
                    if(op==1)then
                        anchor=project_vertex(camera,before(1)%points(:,1))
                        call zoom_live_viewport(s,1.0_rk,anchor(1),anchor(2))
                        ok=prepare_camera(s,camera)
                        moved=project_vertex(camera,before(1)%points(:,1))
                        call check('Cursor zoom holds a tilted control at the pointer in '// &
                            merge('perspective ','orthographic',route==5),ok.and.norm2(moved-anchor)<tolerance)
                        call zoom_live_viewport(s,-1.0_rk,anchor(1),anchor(2))
                        if(.not.prepare_camera(s,camera))error stop 'No camera after cursor zoom'
                    end if
                    ok=transform_gizmo_point(s,axis,0.15_rk,start(1),start(2))
                    if(op/=2)ok=transform_gizmo_point(s,axis,0.8_rk,start(1),start(2))
                    if(.not.ok)error stop 'Tilted transform handle is outside the viewport'
                    axes=gizmo_screen_axes(camera,frame)
                    select case(op)
                    case(1)
                        anchor=project_vertex(camera,center)
                        moved=project_vertex(camera,center+0.5_rk*frame%axes(:,axis))
                        finish=start+(moved(:2)-anchor(:2))
                    case(2); ok=transform_gizmo_point(s,axis,0.4_rk,finish(1),finish(2))
                    case default; finish=start+67.0_rk*axes(:,axis)/norm2(axes(:,axis))
                    end select
                    call mouse(QEvent_MouseButtonPress,start,Qt_LeftButton,Qt_LeftButton)
                    if(s%transform_drag%axis/=axis)error stop 'Mouse did not acquire the tilted transform handle'
                    call mouse(QEvent_MouseMove,finish,Qt_NoButton,Qt_LeftButton)
                    if(document_undo_stamp(s%document)/=stamp)error stop 'Mouse preview recorded Undo'
                    call mouse(QEvent_MouseButtonRelease,finish,Qt_LeftButton,Qt_NoButton)
                case(2,3)
                    ! The numeric command and Ctrl+T must focus the same bar.
                    call invoke_command(s,merge(transform_exact_base+op,transform_command,route==2))
                    if(s%transform_mode/=op)error stop 'Exact command closed the live transform'
                    values=0.0_rk
                    if(op==1.and.route==2)then
                        call s%widgets%transform_inputs(3)%setValue(5.123456789_rk)
                        call ut%test(ti)%check(name='Compact transform inputs retain nine decimal places',group='studio_widgets', &
                            res=abs(s%widgets%transform_inputs(3)%value()-5.123456789_rk)<1.0e-11_rk,expected=.true.)
                        ti=ti+1
                    end if
                    if(op==1)values(3)=5.0_rk
                    if(op==2)values(3)=90.0_rk
                    if(op==3)values=[2,1,1]
                    do i=1,3
                        call s%widgets%transform_inputs(i)%setValue(values(i))
                    end do
                    if(.not.s%transform_drag%numeric.or.document_undo_stamp(s%document)/=stamp)error stop 'Exact transform did not update live'
                    call invoke_command(s,transform_apply_command)
                case default
                    select case(op)
                    case(1); call request('{"op":"move","offset":[0,0,5],"unit":"mm","working_frame":true}')
                    case(2); call request('{"op":"rotate","angles":[0,0,90],"pivot":"selection_center","working_frame":true}')
                    case default; call request('{"op":"scale","factors":[2,1,1],"pivot":"selection_center","working_frame":true}')
                    end select
                    if(len(error)>0)error stop error
                end select
                do member=1,2
                    call read_single_patch_controls(3,current,ids(member),s%document%patches)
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
                    call read_single_patch_controls(3,current,ids(member),s%document%patches)
                    pass=pass.and.all(current%points==before(member)%points)
                end do
                call refresh_studio_scene(s%document%scene,s%document%patches)
            end do
            call check(trim(names(op))//' agrees for Qt drag, live inputs, Ctrl+T and Assistant with one assembly Undo',pass)
        end do
        call request('{"op":"rotate","angles":[0,0,360],"working_frame":true}')
        call check('A full turn in a tilted frame preserves the Undo history',len(error)==0.and.document_undo_stamp(s%document)==stamp)
        call select_multipatch_group(s,group,reveal=.false.)
        call set_viewport_orientation(s,6)
        call frame_workspace_scene(s)
        if(s%transform_mode/=3)call invoke_command(s,translate_geometry_command+2)
        ok=transform_gizmo_point(s,1,0.8_rk,start(1),start(2))
        if(.not.ok)error stop 'No scale handle for canceled drag'
        call mouse(QEvent_MouseButtonPress,start,Qt_LeftButton,Qt_LeftButton)
        s%document%frames%active=0
        call mouse(QEvent_MouseButtonRelease,start+[65,0],Qt_LeftButton,Qt_NoButton)
        call check('Changing the frame during a drag cancels the edit',s%transform_drag%axis==0.and.document_undo_stamp(s%document)==stamp)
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
        call check('The handles use the chosen custom pivot in display units or the frame origin',pass)
        call s%widgets%transform_pivot%setCurrentIndex(0)
        call solid%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call solid%transform(reshape(real([1,0,0,0,0,0,0,0,1],rk),[3,3]),invertible=.true.)
        if(.not.prepare_camera(s,camera))error stop 'No camera for scale rejection'
        axes=gizmo_screen_axes(camera,frame)
        ok=transform_gizmo_point(s,1,0.8_rk,start(1),start(2))
        if(.not.ok)error stop 'Missing tilted scale handle'
        finish=start-67.0_rk*axes(:,1)/norm2(axes(:,1))
        call mouse(QEvent_MouseButtonPress,start,Qt_LeftButton,Qt_LeftButton)
        call mouse(QEvent_MouseMove,finish,Qt_NoButton,Qt_LeftButton)
        call mouse(QEvent_MouseButtonRelease,finish,Qt_LeftButton,Qt_NoButton)
        call check('A snapped zero scale reports the core cause on mouse release', &
            s%diagnostic%cause%get_code()==1024.and.document_undo_stamp(s%document)==stamp)
        call s%diagnostic%cause%reset()
        call s%widgets%transform_inputs(2)%setValue(0.0_rk)
        call invoke_command(s,transform_apply_command)
        call check('An exact zero scale reports the core cause and keeps Undo',solid%err%get_code()==1024.and. &
            s%diagnostic%cause%get_code()==solid%err%get_code().and.s%diagnostic%cause%get_message()==solid%err%get_message().and. &
            document_undo_stamp(s%document)==stamp)
        call s%widgets%transform_inputs(2)%setValue(1.0_rk)
        call request('{"op":"scale","factors":[1,0,1]}',same_cause=matched)
        call check('A singular Assistant scale returns all six core fields without changing Undo',matched.and. &
            error==solid%err%get_message().and.document_undo_stamp(s%document)==stamp)
        call request('{"steps":[{"op":"move","axis":"Z","value":5},{"op":"scale","axis":"X","value":0}],'// &
            '"unit":"mm","working_frame":true}',scene=.true.,same_cause=matched)
        pass=matched.and.index(error,'Step 2')==1.and.document_undo_stamp(s%document)==stamp.and.s%diagnostic%cause%get_code()==1024
        do member=1,2
            call read_single_patch_controls(3,current,ids(member),s%document%patches)
            pass=pass.and.all(current%points==before(member)%points)
        end do
        call check('A failed second step keeps both original members and returns the core cause',pass)
        call request('{"steps":[{"op":"scale","axis":"X","value":2},{"op":"move","axis":"Z","value":5}],'// &
            '"unit":"mm","working_frame":true,"pivot":[10,-20,30]}',scene=.true.)
        if(len(error)>0)error stop error
        center=frame%point_to_world([1,-2,3]*1.0_rk)
        pass=s%diagnostic%cause%ok
        do member=1,2
            call read_single_patch_controls(3,current,ids(member),s%document%patches)
            do i=1,size(current%weights)
                expected=before(member)%points(:,i)
                delta=frame%vector_to_local(expected-center)
                expected=expected+delta(1)*frame%axes(:,1)+0.5_rk*frame%axes(:,3)
                pass=pass.and.norm2(current%points(:,i)-expected)<tolerance
            end do
        end do
        call undo_document_edit(s%document,undone)
        call check('Ordered Assistant scene scale and move use one custom pivot and one Undo', &
            pass.and.undone%changed.and.document_undo_stamp(s%document)==stamp)
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call invoke_command(s,transform_done_command)
        call select_multipatch_group(s,group,reveal=.false.)
        call set_camera_reference(s,.false.)
        call set_viewport_orientation(s,1)
        s%snap_enabled=.false.
        s%grid_spacing=1.0_rk
    contains
        subroutine mouse(event_type,point,button,buttons)
            integer,intent(in) :: event_type,button,buttons
            real(rk),intent(in) :: point(2)
            type(QMouseEvent) :: event
            logical :: delivered
            event=QMouseEvent(event_type,point(1),point(2),button,buttons=buttons)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            call event%delete()
        end subroutine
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
        end subroutine
        subroutine check(label,success)
            character(*),intent(in) :: label
            logical,intent(in) :: success
            call ut%test(ti)%check(name=label,group='studio_widgets',res=success,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine

    subroutine check_affine_alignment(ut,ti,s,group,frame,ids)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: group,ids(2)
        type(coordinate_frame),intent(in) :: frame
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
            '{"op":"affine","matrix":[[1,0.5,0],[0,1,0],[0,0,1]],"offset":[0,0,5],"pivot":[10,-20,30],"working_frame":true,"unit":"mm"}', &
            '{"op":"align","destination":"World"}','{"op":"align","destination":"Flange"}', &
            '{"op":"align","source":"World","destination":"Flange"}']
        character(*),parameter :: labels(*)=[character(78):: &
            'Shear and move 5 mm about a local pivot in the bar and Assistant', &
            'Align the tilted multipatch to World in the bar and Assistant', &
            'Self-alignment preserves all controls and records no Undo in either route', &
            'Explicit source overrides the working frame in both routes']
        do member=1,2
            call read_single_patch_controls(3,before(member),ids(member),s%document%patches)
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
                        if(len(error)>0)error stop error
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
                    if(len(error)>0)error stop error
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
                    call read_single_patch_controls(3,current,ids(member),s%document%patches)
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
                        call read_single_patch_controls(3,current,ids(member),s%document%patches)
                        ok=ok.and.all(current%points==before(member)%points).and.all(current%weights==before(member)%weights)
                    end do
                    call refresh_studio_scene(s%document%scene,s%document%patches)
                end if
                ok=ok.and.document_undo_stamp(s%document)==stamp.and.s%document%frames%name_at(s%document%frames%active)=='Flange'
            end do
            call ut%test(ti)%check(name=trim(labels(mode)),group='studio_widgets',res=ok,expected=.true.)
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
            call read_single_patch_controls(3,current,ids(member),s%document%patches)
            ok=ok.and.all(current%points==before(member)%points)
        end do
        call ut%test(ti)%check(name='Redefining an alignment frame while the bar is open cancels the edit', &
            group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call apply_workspace_selection_batch(s,[selection_target_t(selection_patch,ids(1),3), &
            selection_target_t(selection_patch,ids(2),3)],selection_replace)
        doc=QJsonDocument_fromJson(trim(requests(1)))
        args=doc%object()
        result=QJsonObject()
        call transform_selection(s,args,result,error)
        ok=len(error)>0.and.document_undo_stamp(s%document)==stamp.and..not.s%widgets%ribbon%align_frames%isEnabled()
        call ut%test(ti)%check(name='A multiple selection cannot transform just its last member',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call result%delete()
        call args%delete()
        call doc%delete()
        call select_multipatch_group(s,group,reveal=.false.)
    end subroutine check_affine_alignment

    subroutine check_quality_finding(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(assistant_transcript_t),target :: chat
        type(QScrollArea) :: view
        type(QScrollBar) :: bar
        type(QTimer) :: timer
        type(QPushButton) :: button
        type(QJsonDocument) :: json
        type(QJsonObject) :: result
        view=QScrollArea()
        bar=view%verticalScrollBar()
        timer=QTimer(view)
        call chat%attach(view,bar,timer)
        call chat%append_tool('Mesh quality','One finding')
        json=QJsonDocument_fromJson('{"mesh_id":7,"finding_revision":"test","findings":[{"cell":17,"patch_id":2,"issue":"inverted"}]}')
        result=json%object()
        call chat%add_cell_findings(result,record_finding)
        call view%findChild('studioMeshFinding17',button)
        if(.not.button%isNull())call button%click()
        call ut%test(ti)%check(name="Click mesh finding in conversation",group="studio_widgets",res=[finding_mesh,finding_cell],expected=[7,17])
        ti=ti+1
        call chat%release()
        call view%delete()
        call result%delete()
        call json%delete()
    end subroutine

    subroutine record_finding(mesh,cell,revision)
        integer,intent(in) :: mesh,cell
        character(*),intent(in) :: revision
        if(revision/='test')return
        finding_mesh=mesh
        finding_cell=cell
    end subroutine

    subroutine check_assistant_timeline(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(assistant_transcript_t),target :: chat
        type(QScrollArea) :: view
        type(QTimer) :: timer
        type(QPushButton) :: button
        type(QTextEdit) :: detail
        character(:),allocatable :: saved,body
        character,parameter :: lf=new_line('a')
        logical :: disabled

        view=QScrollArea()
        call view%resize(310,500)
        timer=QTimer(view)
        call chat%attach(view,view%verticalScrollBar(),timer)
        call chat%set_edit_handler(record_edit)
        call chat%append_message('You','Refine this mesh'//lf//'Selection · Block',editable_text='Refine this mesh')
        call view%findChild('assistantEditMessage',button)
        if(button%isNull())error stop 'No Assistant edit action'
        call button%click()
        call check('Editing a previous message copies only the question',edited_prompt=='Refine this mesh')

        call chat%append_activity('Running','Reviewer')
        call chat%append_plan('Check joins','Reviewer')
        call chat%append_activity('Check sizing','Planner')
        call chat%append_tool('Inspect mesh','No conflicts','Reviewer')
        call chat%set_elapsed('00:05')
        call view%findChild('assistantActivityDisclosure',button)
        if(button%isNull())error stop 'No activity disclosure'
        call button%click()
        call view%findChild('assistantTimelineActivity',detail)
        if(detail%isNull())error stop 'No activity details'
        body=detail%toPlainText()
        call check('Expanded activity contains plans and tools for one team member', &
            index(body,'Check joins')>0.and.index(body,'No conflicts')>0.and.index(body,'Check sizing')==0)
        call chat%append_tool('Remesh','Done')
        call chat%add_actions([character(6)::'Locate','Undo'],7,record_result,summary='8 patches')
        call view%findChild('assistantResultAction2',button)
        if(button%isNull())error stop 'No Assistant result action'
        call chat%set_undo_token(0)
        disabled=.not.button%isEnabled()
        call chat%set_undo_token(7)
        call check('Undo is enabled only for the current edit',disabled.and.button%isEnabled())
        call button%click()
        call check('Result actions preserve their token and index',all(result_link==[7,2]))
        call chat%append_tool('Set material · Failed','Choose one volume')
        call chat%add_actions([character(7)::'Explain','Fix'],8,record_result,summary='Choose one volume')
        call chat%recover_result(8)
        body=chat%plain_text()
        call check('Recovery keeps the original diagnostic in the transcript', &
            index(body,'Set material · Recovered')>0.and.index(body,'Choose one volume')>0)
        call chat%append_reply_chunk('Mesh **updated**')
        call chat%append_reply_chunk(' with 8 patches.')
        call chat%finish_follow()
        saved=chat%serialized()
        call chat%restore(saved)
        body=chat%plain_text()
        call check('Restoring a grouped timeline retains every event and streamed reply', &
            chat%serialized()==saved.and.index(body,'Mesh **updated** with 8 patches.')>0.and.index(body,'Check sizing')>0)
        call view%findChild('assistantResultAction2',button)
        call check('Restoring a chat does not reactivate old edit buttons',button%isNull())
        body=assistant_html('| Key | Value |'//lf//'|---|---|'//lf//'| Area | $r^2$ |'//lf//'<img src="local">')
        call check('Assistant formatting renders tables and powers but escapes HTML', &
            index(body,'<table')>0.and.index(body,'<sup>2</sup>')>0.and.index(body,'<img')==0)
        call chat%release()
        call view%delete()
    contains
        subroutine check(name,passed)
            character(*),intent(in) :: name
            logical,intent(in) :: passed
            call ut%test(ti)%check(name=name,group='studio_widgets',res=passed,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine

    subroutine record_edit(text)
        character(*),intent(in) :: text
        edited_prompt=text
    end subroutine

    subroutine record_result(token,action)
        integer,intent(in) :: token,action
        result_link=[token,action]
    end subroutine

    subroutine check_edge_preferences(ut, ti, path)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        type(workspace_preferences_t) :: prefs, loaded
        type(studio_t) :: reopened
        type(QSettings) :: settings
        logical :: restored

        call initialize_state(reopened)
        settings = QSettings(path)
        call settings%beginGroup('workspace-v1')
        call settings%setValue('version', 1)
        call settings%setValue('viewport-style', 2)
        call settings%delete()
        call read_preferences(prefs, restored, path)
        call ut%test(ti)%check(name="Saved shaded-with-edges mode opens as Shaded with Edges enabled", group="studio_widgets", &
            res=restored .and. prefs%viewport_style==viewport_shaded .and. prefs%geometry_edges, expected=.true.)
        ti = ti + 1

        prefs%viewport_style = viewport_wireframe
        prefs%geometry_edges = .false.
        prefs%options%value(opt_orbit) = 0.125_c_double
        prefs%options%value(opt_top) = int(z'112233')
        prefs%viewport_quality%spacing = 2.25_c_double
        prefs%viewport_quality%tolerance = 0.075_c_double
        prefs%viewport_quality%samples = 8
        prefs%viewport_quality%render_samples = 16
        prefs%viewport_quality%target_fps = 45.0_c_double
        prefs%viewport_quality%auto_fps = .true.
        prefs%viewport_quality%adaptive = .false.
        call write_preferences(prefs, path)
        call read_preferences(loaded, restored, path)
        call ut%test(ti)%check(name="Wireframe retains the shaded edge preference when reopened", group="studio_widgets", &
            res=restored .and. loaded%viewport_style==viewport_wireframe .and. .not.loaded%geometry_edges, expected=.true.)
        ti = ti + 1
        call apply_viewport_preferences(reopened,loaded)
        call ut%test(ti)%check(name="Numeric viewport values survive a settings round trip", group="studio_widgets", &
            res=reopened%viewport_quality%spacing==2.25_c_double .and. &
            reopened%options%value(opt_orbit)==0.125_c_double.and.reopened%options%value(opt_top)==int(z'112233').and. &
            reopened%viewport_quality%tolerance==0.075_c_double .and. reopened%viewport_quality%samples==8 .and. &
            reopened%viewport_quality%render_samples==16.and.reopened%viewport_quality%target_fps==45.0_c_double.and. &
            reopened%viewport_quality%auto_fps.and..not.reopened%viewport_quality%adaptive, expected=.true.)
        ti = ti + 1
    end subroutine check_edge_preferences

    subroutine check_viewport_pixels(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(viewport_depth_t) :: buffer
        type(QImage) :: image
        type(QPainter) :: painter
        type(QColor) :: pixel
        real(c_double) :: quad(3,4)
        integer :: samples, edge_alpha(2)
        logical :: opaque, translucent

        opaque = .true.
        translucent = .true.
        do samples = 1, 2
            call buffer%initialize(16, 8, multisample=samples==2)
            quad(1,:) = [2.6_c_double, 7.0_c_double, 7.0_c_double, 2.6_c_double]
            quad(2,:) = [1, 1, 6, 6]
            quad(3,:) = 1
            call buffer%flat_quad(quad, [255.0_c_double, 0.0_c_double, 0.0_c_double], 128)
            quad(1,:) = quad(1,:) + 7
            call buffer%flat_quad(quad, [17.0_c_double, 90.0_c_double, 201.0_c_double], 255)
            image = QImage(16, 8)
            call image%fill(QColor(0, 0, 0, 0))
            painter = QPainter(image)
            call buffer%paint(painter)
            call painter%end()
            pixel = image%pixelColor(11, 3)
            opaque = opaque .and. all([pixel%r,pixel%g,pixel%b,pixel%a]==[17,90,201,255])
            pixel = image%pixelColor(4, 3)
            translucent = translucent .and. all([pixel%r,pixel%g,pixel%b,pixel%a]==[255,0,0,128])
            pixel = image%pixelColor(8, 3)
            translucent = translucent .and. pixel%a==0
            pixel = image%pixelColor(2, 3)
            edge_alpha(samples) = pixel%a
            call image%delete()
        end do
        call ut%test(ti)%check(name="Viewport preserves opaque RGB channels", group="studio_widgets", &
            res=opaque, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Viewport preserves translucency and empty pixels", group="studio_widgets", &
            res=translucent, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Viewport resolves partial coverage at a translucent edge", group="studio_widgets", &
            res=all(edge_alpha==[0,64]), expected=.true.)
        ti = ti + 1
        call check_sample_bounds(ut,ti)
        call check_mapped_opacity(ut,ti)
    end subroutine check_viewport_pixels

    subroutine check_mapped_opacity(ut,ti)
        use studio_viewport_geometry, only: paint_viewport_geometry
        use studio_viewport_scene, only: projected_patch
        use studio_viewport_mesh, only: projected_mesh_part
        use studio_textures, only: intern_texture
        use forcad_texture, only: raster_texture
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t) :: s
        type(projected_patch) :: face(1),layers(3)
        type(projected_mesh_part) :: parts(0)
        type(viewport_camera) :: camera
        type(raster_texture) :: tile
        type(QPainter) :: painter
        type(QImage) :: image
        type(QColor) :: pixel
        character(:),allocatable :: error
        integer :: i,alpha(0:2),reflection(2),layer_alpha(3)
        integer(int64) :: quads,layer_quads

        call initialize_state(s)
        s%viewport_style=viewport_shaded
        s%geometry_edges=.false.
        associate(scene=>s%document%scene,p=>face(1))
            if(allocated(scene%catalog(2)%entries))deallocate(scene%catalog(2)%entries)
            allocate(scene%catalog(2)%entries(3),scene%library%items(1))
            scene%catalog(2)%entries(1)%material_id=1
            associate(finish=>scene%library%items(1))
                finish%name='Layer'
                finish%value%rgb=255
                allocate(tile%pixels(1,1),source=int(z'800000'))
                call intern_texture(scene%textures,tile,finish%texture,error)
                if(len(error)>0)error stop error
                finish%detail%channel(3)=1
                finish%detail%albedo=.false.
                p%material=finish%value
            end associate
            ! A fully opaque base must still route mapped alpha through the sorted pass.
            p%kind=2
            p%variant=1
            p%counts=[2,2,1]
            p%source_counts=p%counts
            p%selected=.false.
            p%selection_marked=.false.
            p%group_member=.false.
            p%feature=0
            p%feature_number=0
            p%is_point=.false.
            allocate(p%points(3,4))
            p%points(1,:)=[2,14,2,14]
            p%points(2,:)=[2,2,14,14]
            p%points(3,:)=1
            image=QImage(16,16)
            do i=0,2
                s%display%render=i>0
                scene%light%hdr=i==2
                call image%fill(QColor(0,0,0,0))
                painter=QPainter(image)
                call paint_viewport_geometry(painter,s,camera,face,parts,16,16,display_quads=quads)
                call painter%end()
                pixel=image%pixelColor(8,8)
                alpha(i)=pixel%a
            end do
            ! A live surface in front of the mirror is absent from the primary
            ! draw list. Moving it outside the reflected path leaves a dark sky.
            scene%library%items(1)%texture=0
            scene%library%items(1)%detail%channel=0
            scene%library%items(1)%detail%albedo=.true.
            scene%library%items(1)%detail%reflection=1
            s%tool%kind=2
            s%tool%grid%counts=[2,2,1]
            s%tool%grid%points=p%points
            s%tool%grid%points(2,:)=-p%points(2,:)
            s%tool%grid%points(3,:)=3
            do i=1,2
                call image%fill(QColor(0,0,0,0))
                painter=QPainter(image)
                call paint_viewport_geometry(painter,s,camera,face,parts,16,16,display_quads=quads)
                call painter%end()
                pixel=image%pixelColor(8,8)
                reflection(i)=pixel%r+pixel%g+pixel%b
                s%tool%grid%points(1,:)=s%tool%grid%points(1,:)+30
            end do
            call image%delete()

            ! The opaque grid between translucent faces has no vertex color slot.
            s%viewport_quality=quality_settings_t(samples=1,render_samples=1,adaptive=.false.)
            scene%library%items(1)%detail%reflection=0
            do i=1,3
                layers(i)=p
                layers(i)%variant=i
                layers(i)%points(1,:)=p%points(1,:)+16*(i-1)
                layers(i)%opaque=i==2
                layers(i)%material%opacity=merge(255,64*i,i==2)
            end do
            image=QImage(48,16)
            call image%fill(QColor(0,0,0,0))
            painter=QPainter(image)
            call paint_viewport_geometry(painter,s,camera,layers,parts,48,16,display_quads=layer_quads)
            call painter%end()
            do i=1,3
                pixel=image%pixelColor(8+16*(i-1),8)
                layer_alpha(i)=pixel%a
            end do
            call image%delete()
        end associate
        call ut%test(ti)%check(name='Navigation keeps the opacity of sparse translucent faces around an opaque grid', &
            group='studio_widgets',res=all(layer_alpha==[64,255,192]).and.layer_quads==3,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Render enables the mapped opacity once in both standard and HDR lighting', &
            group='studio_widgets',res=alpha(0)==255.and.all(alpha(1:)==128).and.quads==1,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='A live surface appears in a mirror without a shadow light and moves out of the ray', &
            group='studio_widgets',res=reflection(1)>0.and.reflection(2)==0,expected=.true.)
        ti=ti+1
    end subroutine check_mapped_opacity

    subroutine check_sample_bounds(ut,ti)
        use studio_viewport_camera,only: viewport_quad_intersects
        use forcad_camera,only: project_view
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(viewport_depth_t) :: buffer
        type(viewport_camera) :: camera
        real(c_double),parameter :: clip(4)=[0,0,320,240]
        real(c_double) :: quad(3,4),offset,x,y
        integer :: samples,step,i
        logical :: ok

        ok=.true.
        do samples=1,2
            do step=1,3
                call buffer%initialize(19,15,7,11,multisample=samples==2,pixel_step=step)
                do i=1,samples
                    offset=0.5_c_double
                    if(samples==2)offset=0.25_c_double+0.5_c_double*(i-1)
                    x=7+(1+offset)*step
                    y=11+(2+offset)*step
                    quad(1,:)=[x,x+0.05_c_double,x+0.05_c_double,x]
                    quad(2,:)=[y-0.05_c_double,y-0.05_c_double,y,y]
                    quad(3,:)=0
                    ok=ok.and.quad_may_cover_sample(buffer,quad)
                    quad(1,:)=quad(1,:)+0.1_c_double
                    ok=ok.and..not.quad_may_cover_sample(buffer,quad)
                    quad(1,:)=x
                    quad(2,:)=quad(2,:)-0.1_c_double
                    ok=ok.and..not.quad_may_cover_sample(buffer,quad)
                end do
            end do
        end do
        call ut%test(ti)%check(name='Subpixel faces retain sample boundaries on shifted and scaled raster grids', &
            group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1

        camera%screen=[160,120]
        camera%distance=10
        camera%near=2
        do i=1,2
            x=merge(240,10,i==1)
            quad(:,1)=project_view(camera,[x,-5.0_c_double,0.0_c_double])
            quad(:,2)=project_view(camera,[x, 5.0_c_double,0.0_c_double])
            quad(:,3)=project_view(camera,[x, 5.0_c_double,12.0_c_double])
            quad(:,4)=project_view(camera,[x,-5.0_c_double,12.0_c_double])
            if(i==1)ok=.not.viewport_quad_intersects(camera,quad,[1,2,3,4],clip)
            if(i==2)ok=ok.and.viewport_quad_intersects(camera,quad,[1,2,3,4],clip)
        end do
        call ut%test(ti)%check(name='Near clipping rejects offscreen mesh and CAD faces but keeps visible crossings', &
            group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
    end subroutine check_sample_bounds

    subroutine check_camera_settle(ut, ti, studio)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), intent(inout) :: studio

        type(viewport_camera) :: camera
        type(QImage) :: image
        type(QPainter) :: painter
        type(QColor) :: pixel
        type(viewport_workload_t) :: workload
        logical :: ok,empty
        integer :: x,y,i

        studio%surface%QtfWidget = QtfWidget()
        call studio%surface%resize(320,240)
        studio%world_grid=.true.
        ok=.not.prepare_camera(studio,camera)
        if(.not.prepare_camera(studio,camera,empty))error stop 'Empty grid camera'
        x=nint(camera%screen(1)); y=nint(camera%screen(2))
        image=QImage(320,240)
        call image%fill(QColor(0,0,0))
        painter=QPainter(image)
        studio%tool%kind=3
        studio%tool%grid%counts=[3,2,2]
        allocate(studio%tool%grid%points(3,12))
        do i=0,11
            studio%tool%grid%points(:,i+1)=real([mod(i,3),mod(i/3,2),i/6],c_double)
        end do
        call paint_live_viewport(painter,studio,320.0_c_double,240.0_c_double,workload=workload)
        call ut%test(ti)%check(name='Volume face copies reuse 12 projections for 10 display quads',group='studio_widgets', &
            res=workload%projected_points==12.and.workload%display_quads==10,expected=.true.)
        ti=ti+1
        deallocate(studio%tool%grid%points)
        studio%tool%grid%counts=1
        studio%tool%kind=0
        call painter%end()
        call image%fill(QColor(0,0,0))
        painter=QPainter(image)
        call paint_live_viewport(painter,studio,320.0_c_double,240.0_c_double,workload=workload)
        call painter%end()
        call ut%test(ti)%check(name='Empty frame resets both display counts',group='studio_widgets', &
            res=workload%projected_points==0.and.workload%display_quads==0,expected=.true.)
        ti=ti+1
        pixel=image%pixelColor(x,y)
        ok=ok.and.empty.and.max(pixel%r,pixel%g,pixel%b)>0
        call image%delete()
        call ut%test(ti)%check(name='Empty project shows its working grid without a pickable model',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call studio%surface%setProperty('studioSceneNeedsPaint', .false.)
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling a full-quality camera frame reuses it", group="studio_widgets", &
            res=studio%surface%boolProperty('studioSceneNeedsPaint'), expected=.false.)
        ti = ti + 1
        call studio%surface%update()
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling keeps an unpainted camera change", group="studio_widgets", &
            res=studio%surface%boolProperty('studioSceneNeedsPaint'), expected=.true.)
        ti = ti + 1
        call studio%surface%setProperty('studioSceneNeedsPaint', .false.)
        studio%viewport_frame_is_preview = .true.
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling a navigation preview requests full quality", group="studio_widgets", &
            res=studio%surface%boolProperty('studioSceneNeedsPaint'), expected=.true.)
        ti = ti + 1
        call studio%surface%delete()
    end subroutine check_camera_settle

    subroutine check_panel_scroll(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target :: studio
        type(QScrollArea) :: panel
        type(QScrollBar) :: bar
        logical :: deferred

        call initialize_state(studio)
        panel = QScrollArea()
        studio%viewport_quality = quality_settings_t(spacing=1.5_rk,tolerance=0.021875_rk,samples=4)
        studio%display_cache%panel_scroll_timer = QTimer(panel)
        studio%display_cache%redraw_requested = .true.
        call watch_panel_scroll(studio, panel)
        bar = panel%verticalScrollBar()
        call bar%setRange(0, 100)
        call bar%setValue(12)
        deferred = .not.refined_frame_ready(studio)
        call studio%display_cache%panel_scroll_timer%stop()
        call ut%test(ti)%check(name="Panel scrolling defers a pending refined frame until idle", &
            group="studio_widgets", res=deferred.and.refined_frame_ready(studio), expected=.true.)
        ti = ti + 1
        call panel%delete()
    end subroutine check_panel_scroll

    subroutine check_refinement_batches(ut, ti)
        use studio_viewport_scene,only: prepare_display_index,project_scene,projected_patch
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        ! Cover multiple assessment ranges as well as asynchronous sampling batches.
        integer, parameter :: n = 137
        type(studio_t), target :: studio
        type(studio_native_patch) :: members(n)
        type(nurbs_curve) :: curve
        character(16) :: names(n)
        character(:), allocatable :: error
        integer :: i, kind, last, hidden, resolutions(3,n), rank, side
        integer(int64) :: started, now, rate, bytes
        logical :: complete, replaced
        type(viewport_camera) :: camera
        type(projected_patch),allocatable :: indexed(:),reference(:)

        call initialize_state(studio)
        call curve%set(knot=[0,0,0,1,1,1]*1.0_rk, Xc=reshape([0,1,2,0,2,0]*1.0_rk,[3,2]), degree=2)
        do i=1,n
            write(names(i),'(a,i0)') 'Curve ',i
            allocate(members(i)%geometry,source=curve)
        end do
        resolutions=1
        resolutions(1,:)=2
        call publish_native_patches(members,names,kind,last,error,record=.false.,resolutions=resolutions,catalog=studio%document%patches)
        if(len(error)>0)error stop error
        call refresh_studio_scene(studio%document%scene,studio%document%patches)
        studio%window=QMainWindow()
        studio%widgets%ribbon_tabs=QTabWidget(studio%window)
        studio%surface%QtfWidget=QtfWidget(studio%window)
        call studio%surface%resize(640,480)
        studio%viewport_quality=quality_settings_t(spacing=1.5_rk,tolerance=0.021875_rk,samples=4)
        call connect_display_refinement(studio)
        call request_display_refinement(studio)
        hidden=last-n+1
        replaced=.false.
        call system_clock(started,rate)
        do
            call QApplication_processEvents()
            if(.not.replaced.and.associated(studio%display_cache%batch))then
                studio%document%document_revision=studio%document%document_revision+1
                studio%document%scene%catalog(kind)%entries(hidden)%visible=.false.
                call request_display_refinement(studio)
                replaced=.true.
            end if
            ! A fast frame can be displayed between batches. Wait for the final grid.
            if(studio%display_cache%redraw_requested.and..not.associated(studio%display_cache%batch).and. &
                .not.studio%display_cache%timer%isActive())exit
            call system_clock(now)
            if(now-started>=10*rate)exit
            call QThread_msleep(1)
        end do
        complete=replaced.and.studio%display_cache%redraw_requested.and..not.display_grid_current(studio,kind,hidden)
        do i=hidden+1,last
            if(.not.display_grid_current(studio,kind,i))then
                complete=.false.
                exit
            end if
            associate(entry=>studio%display_cache%ranks(kind)%entries(i))
                complete=complete.and.entry%base(1)==2.and.entry%counts(1)>2.and.entry%error(1)>0.0_c_double
            end associate
        end do
        call ut%test(ti)%check(name="Adaptive sampling refines every visible coarse curve after replacing an in-flight batch", &
            group="studio_widgets",res=complete,expected=.true.)
        ti=ti+1
        bytes=0
        do rank=1,size(studio%display_cache%ranks)
            if(.not.allocated(studio%display_cache%ranks(rank)%entries))cycle
            associate(entries=>studio%display_cache%ranks(rank)%entries)
                do i=1,size(entries)
                    do side=1,size(entries(i)%grids)
                        if(.not.allocated(entries(i)%grids(side)%points))cycle
                        bytes=bytes+size(entries(i)%grids(side)%points,kind=int64)*(storage_size(0.0_c_double)/8)
                    end do
                end do
            end associate
        end do
        call ut%test(ti)%check(name="Viewport memory counts only installed refinement grids", &
            group="studio_widgets",res=bytes>0.and.studio%display_cache%grid_bytes==bytes,expected=.true.)
        ti=ti+1
        call prepare_display_index(studio)
        if(.not.prepare_camera(studio,camera))error stop 'Curve display camera'
        call project_scene(studio,camera,reference,clip=[0,0,640,480]*1.0_rk,display=.true.)
        call project_scene(studio,camera,indexed,clip=[0,0,640,480]*1.0_rk,display=.true.,indexed=.true.)
        complete=size(indexed)==size(reference).and.size(reference)>0
        if(complete)complete=all(indexed%variant==reference%variant)
        call ut%test(ti)%check(name='Display groups preserve visible patch order across a partial last group', &
            group='studio_widgets',res=complete,expected=.true.)
        ti=ti+1
        call finish_display_refinement(studio)
        call studio%window%delete()
    end subroutine check_refinement_batches

    subroutine check_edge_bands(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(viewport_depth_t) :: buffer
        type(QImage) :: images(2)
        type(QPainter) :: painter
        type(QColor) :: a,b
        real(c_double) :: points(3,4)
        real(c_double), parameter :: ink(3)=[65,145,217]
        integer(int8), parameter :: edges(2,4)=reshape([integer(int8) :: 1,1,0,1,1,0,0,0],[2,4])
        integer :: step,pass,y,x,height,node
        logical :: equal, painted

        points(1,:)=[3,19,4,18]
        points(2,:)=[2,18,19,3]
        points(3,:)=[1,2,2,1]
        equal=.true.
        do step=1,3
            height=(20+step-1)/step
            do pass=1,2
                call buffer%initialize(20,20,multisample=step==1,pixel_step=step)
                call buffer%cover_full_frame()
                if(pass==1)then
                    call buffer%grid_edges(points,edges,[1,2],ink,[180],1.4_c_double,0.0_c_double)
                    call buffer%line(points(:,1),points(:,1),ink,160,1.8_c_double,0.0_c_double)
                    do node=1,size(points,2)-1
                        call buffer%line(points(:,node),points(:,node+1),ink,160,1.8_c_double,0.0_c_double)
                    end do
                else
                    do y=1,height,3
                        call buffer%grid_edges(points,edges,[1,2],ink,[180],1.4_c_double,0.0_c_double,[y,y+2])
                        call buffer%polyline(points(:,:1),ink,160,1.8_c_double,0.0_c_double,[y,y+2])
                        call buffer%polyline(points,ink,160,1.8_c_double,0.0_c_double,[y,y+2])
                    end do
                end if
                images(pass)=QImage(20,20)
                call images(pass)%fill(QColor(0,0,0,0))
                painter=QPainter(images(pass))
                call buffer%paint(painter)
                call painter%end()
            end do
            painted=.false.
            do y=0,19
                do x=0,19
                    a=images(1)%pixelColor(x,y)
                    b=images(2)%pixelColor(x,y)
                    equal=equal.and.all([a%r,a%g,a%b,a%a]==[b%r,b%g,b%b,b%a])
                    painted=painted.or.a%a>0
                end do
            end do
            equal=equal.and.painted
            call images(1)%delete()
            call images(2)%delete()
        end do
        call ut%test(ti)%check(name="Mesh and patch strokes match across raster bands at full and navigation detail", &
            group="studio_widgets",res=equal,expected=.true.)
        ti=ti+1
    end subroutine check_edge_bands

    subroutine check_connection(button, studio, command)
        class(QAbstractButton), intent(inout) :: button
        type(studio_t), intent(inout), target :: studio
        integer, intent(in) :: command
        integer :: i
        do i=1, size(studio_samples)
            if (command == studio_samples(i)%command) wired(i) = .not.studio%home_page%isNull().and.button%text()==studio_samples(i)%title
        end do
    end subroutine check_connection

    subroutine count_changes(data)
        class(*), intent(inout), optional :: data
        select type (data)
        type is (integer)
            data = data + 1
        end select
    end subroutine count_changes

    subroutine check_fill_bars(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: s
        type(construction_draft),allocatable :: draft
        integer :: i,id,kind,mode,n,before
        integer,parameter :: order(6)=[1,4,2,3,6,5],sources(6)=[1,3,4,2,6,5]
        integer(int64) :: stamp
        character(:),allocatable :: error
        logical :: ready,committed,rejected

        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call set_document_project_directory(s%document,directory)
        call s%window%resize(800,620)
        call s%window%show()
        call QApplication_processEvents()
        ready=.true.
        committed=.true.
        rejected=.true.
        do mode=1,2
            call construct_studio_primitive(merge(rectangle_shape,box_shape,mode==1),merge('Face','Body',mode==1), &
                [0,0,0]*1.0_rk,[3,2,1]*1.0_rk,kind,id,error,s%document%patches)
            if(len(error)>0)error stop error
            call rebuild_project_tree(s)
            call s%selection%clear()
            n=2*kind
            do i=1,n
                call s%selection%change(selection_target_t(selection_patch,id,kind,item=order(i), &
                    feature=merge(pick_edge,pick_face,mode==1)),selection_add)
            end do
            stamp=document_undo_stamp(s%document)
            before=single_patch_count(kind,s%document%patches)
            ready=ready.and.command_enabled(fill_surface_command+mode-1,workspace_command_context(s))
            call invoke_command(s,fill_surface_command+mode-1)
            call QApplication_processEvents()
            associate(t=>s%fill_tool)
                ready=ready.and.t%active.and.t%bar%isVisible().and.t%automatic%isChecked().and.t%source%accessibleName()=='U min'
                call t%automatic%setChecked(.false.)
                call t%create%click()
                rejected=rejected.and.t%active.and.s%diagnostic%cause%get_code()==1280.and. &
                    s%status%currentMessage()==s%diagnostic%cause%get_message().and.document_undo_stamp(s%document)==stamp
                call t%side%setCurrentIndex(n-1)
                ready=ready.and.t%source%currentIndex()==n-1.and.t%source%accessibleName()==merge('V max','W max',n==4)
                call t%automatic%setChecked(.true.)
                call t%side%setCurrentIndex(1)
                call t%source%setCurrentIndex(0)
                call t%create%click()
                ready=ready.and.t%active.and..not.t%create%isEnabled()
                call t%source%setCurrentIndex(1)
                call t%side%setCurrentIndex(0)
                ready=ready.and.t%source%currentIndex()==0.and.t%create%isEnabled()
                call prepare_boundary_fill(s,draft,error)
                if(len(error)>0)error stop error
                if(.not.allocated(draft))error stop 'No fill result'
                ready=ready.and.draft%ready.and.all(draft%outlines(1)%side_sources(:n)==sources(:n)).and.document_undo_stamp(s%document)==stamp
                call t%create%click()
                committed=committed.and..not.t%active.and.s%diagnostic%cause%ok.and.single_patch_count(kind,s%document%patches)==before+1
                call invoke_command(s,undo_patch_command)
                committed=committed.and.document_undo_stamp(s%document)==stamp.and.single_patch_count(kind,s%document%patches)==before
            end associate
        end do
        call ut%test(ti)%check(name='Surface and volume fills map unordered edges and faces before publishing',group='studio_widgets',res=ready,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Ordered fills retain the core mismatch and the source geometry',group='studio_widgets',res=rejected,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Boundary fill bar creates one patch in one Undo',group='studio_widgets',res=committed,expected=.true.)
        ti=ti+1
        call s%window%delete()
    end subroutine check_fill_bars

    subroutine add_corner_profile(w,id)
        type(studio_t),intent(inout) :: w
        integer,intent(out) :: id
        type(studio_native_patch) :: source(1)
        type(nurbs_curve) :: curve
        integer :: kind
        character(:),allocatable :: error
        real(rk) :: xyz(4,3)

        xyz(1,:)=[0,0,0]
        xyz(2,:)=[5,0,0]
        xyz(3,:)=[5,5,0]
        xyz(4,:)=[5,5,5]
        call curve%set([0.0_rk,0.0_rk,0.3_rk,0.7_rk,1.0_rk,1.0_rk],xyz,degree=1)
        allocate(source(1)%geometry,source=curve)
        call publish_native_patches(source,['Bent profile'],kind,id,error,catalog=w%document%patches)
        if(len(error)>0)error stop error
        call refresh_studio_scene(w%document%scene,w%document%patches)
    end subroutine

    subroutine check_construction_inputs(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: w
        type(coordinate_frame) :: f
        integer :: kind,id,first,second,line,other,box,i,before
        integer(int64) :: stamp
        character(:),allocatable :: error
        real(rk),parameter :: zero(3)=0.0_rk
        real(rk),allocatable :: a(:),b(:)
        logical :: ready

        call initialize_state(w)
        call build_ui(w,empty_document=.true.)
        call set_document_project_directory(w%document,directory)
        call w%window%resize(1200,800)
        call w%window%show()
        call QApplication_processEvents()
        w%document%model_unit=unit_mm
        w%document%display_unit=unit_mm
        w%snap_enabled=.false.

        call add_line('First section',[0,1,0],[1,1,0],first)
        call add_line('Second section',[1,2,0],[0,2,0],second)
        call add_line('Axis',[0,0,0],[1,0,0],id)
        call add_line('Direction',[0,-4,0],[0,-1,4],id)
        call add_line('First source',[2,0,0],[2,0,1],line)
        call add_line('Second source',[4,0,0],[4,0,1],other)
        call refresh_studio_scene(w%document%scene,w%document%patches)
        call set_viewport_orientation(w,6)
        call frame_workspace_scene(w)
        stamp=document_undo_stamp(w%document)
        call apply_workspace_selection(w,selection_target_t(selection_patch,first,1),selection_replace)
        call invoke_command(w,revolve_command)
        call w%tool%pick_points%click()
        call pick(zero)
        call pick([1,0,0]*1.0_rk)
        ready=w%tool%ready.and..not.w%tool%picking_reference
        if(ready)then
            a=evaluate_patch(w%tool%candidate%geometry,[0,1,0]*1.0_rk,[0,0,0])
            ready=norm2(a-[0,0,1])<1.0e-10_rk
        end if
        call check_live('Revolve resolves two picked vertices as its axis',ready)

        call select_pair(first,second)
        call invoke_command(w,loft_command)
        call w%tool%custom_spacing%setChecked(.true.)
        call w%tool%section_value%setText('3.5')
        call w%tool%orientation%setCurrentIndex(1)
        ready=w%tool%ready
        if(ready)then
            a=evaluate_patch(w%tool%candidate%geometry,[0.0_rk,3.5_rk,0.0_rk],[0,0,0])
            ready=norm2(a-[0,2,0])<1.0e-10_rk
        end if
        call check_live('Loft honors a reversed section and a custom parameter',ready)
        call invoke_command(w,sweep_command)
        associate(t=>w%tool)
            ready=.not.t%axis%isVisible().and.t%sweep_mode%currentIndex()==0
            call t%sweep_mode%setCurrentIndex(1)
            ready=ready.and..not.t%axis%isVisible().and.t%tolerance%isVisible()
            call t%sweep_mode%setCurrentIndex(2)
            ready=ready.and.t%axis%isVisible().and..not.t%vector_row%isVisible()
            call t%axis%setCurrentIndex(t%axis%count()-1)
            ready=ready.and.t%vector_row%isVisible()
        end associate
        call check_live('Sweep exposes the applicable settings for each orientation',ready)

        call apply_workspace_selection(w,selection_target_t(selection_patch,line,1),selection_replace)
        call invoke_command(w,linear_pattern_command)
        call w%tool%pick_points%click()
        call pick([0,-4,0]*1.0_rk)
        call pick([0,-1,4]*1.0_rk)
        call w%tool%spacing%setCurrentIndex(1)
        call w%tool%copies%setValue(2)
        call w%tool%value%setText('-2e-6')
        ready=w%tool%ready.and..not.w%tool%picking_reference
        if(ready)then
            a=evaluate_patch(w%tool%feature_draft%patches(2)%geometry,zero,[0,0,0])
            ready=norm2(a-[2.0_rk,-1.2e-6_rk,-1.6e-6_rk])<1.0e-14_rk
        end if
        call check_live('Linear pattern uses two picked points and a signed extent in scientific notation',ready)

        call select_pair(line,other)
        call invoke_command(w,circular_pattern_command)
        call w%tool%spacing%setCurrentIndex(2)
        call w%tool%copies%setValue(3)
        ready=w%tool%ready
        if(ready)then
            ready=size(w%tool%feature_draft%patches)==6
            do i=1,size(w%tool%feature_draft%patches)
                a=evaluate_patch(w%tool%feature_draft%patches(i)%geometry,zero,[0,0,0])
                ready=ready.and.(a(1)<-1.0_rk.or.abs(a(2))>1.0_rk)
            end do
        end if
        call check_live('Full circle gives three new stations per source without duplicating the seam',ready)

        call make_coordinate_frame([1,0,5]*1.0_rk,[0,0,1]*1.0_rk,[1,1,0]*1.0_rk,f,ready)
        if(.not.ready)error stop 'Tilted mirror fixture'
        call construct_studio_primitive(box_shape,'Tilted block',zero,[2,2,2]*1.0_rk,kind,box,error,w%document%patches,frame=f)
        if(len(error)>0)error stop error
        call refresh_studio_scene(w%document%scene,w%document%patches)
        call set_viewport_orientation(w,7)
        w%camera_frame=f
        call frame_workspace_scene(w)
        stamp=document_undo_stamp(w%document)
        call apply_workspace_selection(w,selection_target_t(selection_patch,line,1),selection_replace)
        call invoke_command(w,mirror_command)
        call w%tool%reference%click()
        call pick(f%point_to_world([1,1,0]*1.0_rk))
        ready=w%tool%ready.and..not.w%tool%picking_reference
        if(ready)then
            a=evaluate_patch(w%tool%feature_draft%patches(1)%geometry,zero,[0,0,0])
            ready=norm2(a-[1,-1,0])<1.0e-12_rk
        end if
        call check_live('Mirror reflects a line about the picked tilted face',ready)

        call apply_workspace_selection(w,selection_target_t(selection_patch,box,3,item=6,feature=pick_face),selection_replace)
        before=single_patch_count(3,w%document%patches)
        call invoke_command(w,extrude_command)
        ready=w%tool%ready.and.w%tool%kind==3.and.document_undo_stamp(w%document)==stamp
        if(ready)ready=w%tool%sources(1)%item==6.and.single_patch_count(3,w%document%patches)==before
        call check('Extrude uses a selected face without changing the model while editing',ready)
        call finish_canvas_construction(w)
        ready=single_patch_count(3,w%document%patches)==before+1
        call invoke_command(w,undo_patch_command)
        call check('Face extrusion creates one undoable volume',ready.and.document_undo_stamp(w%document)==stamp)

        call apply_workspace_selection(w,selection_target_t(selection_patch,box,3,item=2,feature=pick_face),selection_replace)
        call invoke_command(w,primitive_command+rectangle_shape)
        call w%tool%plane%setCurrentIndex(w%tool%plane%count()-1)
        call w%tool%dimension_input(1)%setText('2')
        call w%tool%dimension_input(2)%setText('3')
        ready=w%tool%ready.and.w%tool%plane%currentText()=='Selection'
        if(ready)then
            a=f%point_to_local(evaluate_patch(w%tool%candidate%geometry,zero,[0,0,0]))
            b=f%point_to_local(evaluate_patch(w%tool%candidate%geometry,[1,1,0]*1.0_rk,[0,0,0]))
            ready=norm2(a-[2,1,1])<1.0e-12_rk.and.abs(b(1)-2)<1.0e-12_rk
        end if
        call check_live('A rectangle follows the selected face of a tilted volume',ready)

        call add_corner_profile(w,id)
        stamp=document_undo_stamp(w%document)
        call apply_workspace_selection_batch(w,[selection_target_t(selection_control,id,1,item=2), &
            selection_target_t(selection_control,id,1,item=3)],selection_replace)
        call invoke_command(w,chamfer_command)
        call w%tool%asymmetric%setChecked(.true.)
        call w%tool%value%setText('0.5')
        call w%tool%outgoing%setText('4.75')
        call check('Overlapping chamfers report the shared span without a publication', &
            .not.w%tool%ready.and..not.allocated(w%tool%feature_draft).and.w%diagnostic%cause%get_code()==1252.and. &
            w%status%currentMessage()==w%diagnostic%cause%get_message().and.document_undo_stamp(w%document)==stamp)
        call w%tool%outgoing%setText('2.5e-9')
        ready=w%tool%ready.and.w%diagnostic%cause%ok
        if(ready)then
            associate(points=>w%tool%feature_draft%outlines(1)%trim_points)
                ready=size(points,3)==2.and.abs(points(1,1,1)-4.5_rk)<1.0e-14_rk.and.abs(points(2,2,1)-2.5e-9_rk)<1.0e-20_rk
            end associate
        end if
        call check('Chamfer uses both selected controls with independent setbacks',ready.and.document_undo_stamp(w%document)==stamp)
        before=single_patch_count(1,w%document%patches)
        call finish_canvas_construction(w)
        ready=single_patch_count(1,w%document%patches)==before+1
        call invoke_command(w,undo_patch_command)
        call check('One Undo restores the original profile after correcting the chamfer',ready.and. &
            single_patch_count(1,w%document%patches)==before.and.document_undo_stamp(w%document)==stamp)
        call w%window%delete()
    contains
        subroutine add_line(label,start,finish,patch)
            character(*),intent(in) :: label
            integer,intent(in) :: start(3),finish(3)
            integer,intent(out) :: patch
            call construct_studio_primitive(line_shape,label,start*1.0_rk,finish*1.0_rk,kind,patch,error,w%document%patches)
            if(len(error)>0)error stop error
        end subroutine
        subroutine select_pair(left,right)
            integer,intent(in) :: left,right
            call apply_workspace_selection_batch(w,[selection_target_t(selection_patch,left,1),selection_target_t(selection_patch,right,1)],selection_replace)
        end subroutine
        subroutine pick(point)
            real(rk),intent(in) :: point(3)
            real(rk) :: x,y
            call live_viewport_point(w,point,x,y)
            call construction_click(w,x,y)
        end subroutine
        subroutine check_live(label,ok)
            character(*),intent(in) :: label
            logical,intent(in) :: ok
            call cancel_canvas_construction(w)
            call check(label,ok.and.document_undo_stamp(w%document)==stamp)
        end subroutine
        subroutine check(label,ok)
            character(*),intent(in) :: label
            logical,intent(in) :: ok
            call ut%test(ti)%check(name=label,group='studio_widgets',res=ok,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine check_construction_inputs

    subroutine check_tilted_mesh_cut(ut,ti,directory)
        use studio_viewport_mesh,only: prepare_mesh_display,project_visible_meshes,projected_mesh_part
        use studio_state,only: mesh_exterior,mesh_lattice
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: state
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: published
        type(coordinate_frame) :: f
        character(:),allocatable :: error
        real(rk) :: x,y,point(3)
        integer :: kind,id,copy,mesh,part,cell,face
        logical :: ok
        type(QImage) :: image
        type(QPainter) :: painter
        type(QColor) :: fill(3),edge(3)
        type(projected_mesh_part),allocatable :: parts(:)
        type(viewport_camera) :: camera
        real(rk) :: u,v
        integer :: mode
        call initialize_state(state)
        call reset_project_document(state%document,.false.)
        call set_document_project_directory(state%document,directory)
        call make_coordinate_frame([3.0_rk,4.0_rk,5.0_rk],[1.0_rk,0.0_rk,1.0_rk],[-1.0_rk,0.0_rk,1.0_rk],f,ok)
        ok=state%document%frames%append('Fixture',f)
        if(.not.ok)error stop 'Tilted fixture frame'
        call construct_studio_primitive(box_shape,'Fixture',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,2.0_rk,2.0_rk],kind,id,error,state%document%patches,frame=f)
        if(len(error)>0)error stop error
        call construct_studio_primitive(box_shape,'Offset fixture',[0,0,3]*1.0_rk,[2,2,2]*1.0_rk,kind,copy,error,state%document%patches,frame=f)
        if(len(error)>0)error stop error

        source=read_document_mesh_source(state%document,3,id,0,0)
        call generate_document_mesh(state%document,source,[2,2,2],.false.,0,published,error)
        if(len(error)>0)error stop error
        state%surface%QtfWidget=QtfWidget()
        call state%surface%resize(800,600)
        state%display%meshes=.true.
        state%section%mode=3
        state%section%exact=.true.
        state%section%distance=0.75_rk
        call look_normal_to_frame(state)
        point=f%point_to_world([0.5_rk,0.5_rk,0.75_rk])
        call live_viewport_point(state,point,x,y)
        call pick_mesh_cell(state,x,y,mesh,part,cell,face)
        ok=mesh==published%id.and.part==1.and.cell==1.and.face==0
        state%section%exact=.false.
        state%section%fraction=0.75_rk
        call pick_mesh_cell(state,x,y,mesh,part,cell,face)
        ok=ok.and.mesh==published%id.and.cell==5.and.face==0
        call ut%test(ti)%check(name='Tilted exact and percentage cuts pick the exposed hex at each depth', &
            group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call studio_scene_set_visible(state%document%scene,3,id,.true.,state%document%patches)
        call studio_scene_set_visible(state%document%scene,3,copy,.false.,state%document%patches)
        state%section%mode=0
        call set_grid_plane(state,2)
        call look_normal_to_frame(state)
        call orbit_live_viewport(state,4.0_rk,-3.0_rk)
        point=f%point_to_world([0.5_rk,0.0_rk,0.5_rk])
        call live_viewport_point(state,point,x,y)
        call pick_mesh_cell(state,x,y,mesh,part,cell,face)
        ok=mesh==published%id.and.part==1.and.cell==1.and.face>0
        call pick_scene_patch(state,x,y,kind,copy)
        ok=ok.and.kind==3.and.copy==id
        call ut%test(ti)%check(name='An orbited local XZ view picks the original patch and exact hex',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        state%viewport_quality=quality_settings_t(spacing=1.5_rk,tolerance=0.021875_rk,samples=4)
        state%mesh_view=mesh_exterior
        state%mesh_shaded=.true.
        call prepare_mesh_display(state)
        if(.not.prepare_camera(state,camera))error stop 'Tilted mesh camera'
        call project_visible_meshes(state,camera,.false.,parts,display=.true.)
        ok=size(parts)==1
        if(ok)ok=parts(1)%exterior.and.size(parts(1)%points,2)==26
        call pick_mesh_cell(state,x,y,mesh,part,cell,face)
        call ut%test(ti)%check(name='Exterior skips the interior vertex and retains the tilted hex pick', &
            group='studio_widgets',res=ok.and.mesh==published%id.and.cell==1.and.face>0,expected=.true.)
        ti=ti+1
        state%mesh_view=mesh_lattice
        call project_visible_meshes(state,camera,.false.,parts,display=.true.)
        ok=.not.parts(1)%exterior.and.size(parts(1)%points,2)==27
        state%mesh_view=mesh_exterior
        state%section%mode=3
        call project_visible_meshes(state,camera,.false.,parts,display=.true.)
        call ut%test(ti)%check(name='Sections and full lattice bypass compact exterior nodes', &
            group='studio_widgets',res=ok.and..not.parts(1)%exterior.and.allocated(parts(1)%section_faces),expected=.true.)
        ti=ti+1
        state%section%mode=0
        associate(piece=>state%document%meshes(published%id))
            piece%content_revision=piece%content_revision+1
            call prepare_mesh_display(state)
            ok=state%display_cache%meshes(published%id)%revision==piece%content_revision
        end associate
        call ut%test(ti)%check(name='Mesh content changes replace the cached exterior', &
            group='studio_widgets',res=ok.and.state%display_cache%mesh_bytes>0,expected=.true.)
        ti=ti+1
        ! Compare a cell interior and its shared edge in all three views.
        call live_viewport_point(state,f%point_to_world([1.0_rk,0.0_rk,0.5_rk]),u,v)
        image=QImage(800,600)
        do mode=1,3
            state%display%geometry=btest(mode,0)
            state%display%meshes=btest(mode,1)
            call image%fill(QColor(0,0,0))
            painter=QPainter(image)
            call paint_live_viewport(painter,state,800.0_rk,600.0_rk,indexed=.true.)
            call painter%end()
            fill(mode)=image%pixelColor(floor(x),floor(y))
            edge(mode)=image%pixelColor(floor(u),floor(v))
        end do
        call image%delete()
        ok=all([fill(3)%r,fill(3)%g,fill(3)%b]==[fill(1)%r,fill(1)%g,fill(1)%b]).and. &
            any([fill(3)%r,fill(3)%g,fill(3)%b]/=[fill(2)%r,fill(2)%g,fill(2)%b]).and. &
            any([edge(3)%r,edge(3)%g,edge(3)%b]/=[edge(1)%r,edge(1)%g,edge(1)%b])
        call ut%test(ti)%check(name='Mesh edges overlay the original shaded volume without replacing its faces', &
            group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call state%surface%delete()
    end subroutine check_tilted_mesh_cut

    subroutine check_multipatch_sections(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: s
        type(coordinate_frame) :: f,plane
        type(multipatch_draft) :: group
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: mesh
        type(QJsonObject) :: result,camera,args,display
        type(QJsonArray) :: values
        type(selection_target_t),allocatable :: targets(:)
        character(:),allocatable :: error
        real(rk) :: x,y,point(3),box(2,2),lasso(2,4),offset,screen(2),corner(2),z
        integer :: kind,id,other,g,side,member,picked,part,cell,face,mode,i
        integer(int64) :: stamp
        logical :: exact,area,ok
        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call set_document_project_directory(s%document,directory)
        s%document%model_unit=unit_cm
        s%document%display_unit=unit_mm
        call make_coordinate_frame([3,4,5]*1.0_rk,[1,0,1]*1.0_rk,[-1,0,1]*1.0_rk,f,ok)
        if(.not.s%document%frames%append('Tilted block',f))error stop 'Section frame unavailable'
        call construct_studio_primitive(box_shape,'Block',[0,0,0]*1.0_rk,[2,1,1]*1.0_rk,kind,id,error,s%document%patches,frame=f)
        if(len(error)>0)error stop error
        call commit_single_patch_split(kind,1,0.5_rk,other,error,catalog=s%document%patches,patch_id=id)
        if(len(error)>0)error stop error
        group%kind=kind
        group%name='Joined blocks'
        group%members=[id,other]
        group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
        g=0
        call save_multipatch(s%document%multipatches,g,group,error,s%document%patches)
        if(len(error)>0)error stop error
        source=read_document_mesh_source(s%document,kind,id,g,0)
        call generate_document_mesh(s%document,source,[2,2,2],.true.,0,mesh,error)
        if(len(error)>0)error stop error
        stamp=document_undo_stamp(s%document)
        associate(button=>s%widgets%viewport_switch)
            call check('A new viewport starts with geometry and simple shading', &
                button(1)%isChecked().and..not.button(2)%isChecked().and..not.button(3)%isChecked())
            args=QJsonObject()
            display=QJsonObject()
            result=QJsonObject()
            call display%insert('meshes',.true.)
            call display%insert('render',.true.)
            call args%insert('display',display)
            call set_workspace(s,args,result,error)
            call check('Assistant layer controls match all three viewport buttons',len(error)==0.and. &
                s%display%geometry.and.s%display%meshes.and.s%display%render.and. &
                button(1)%isChecked().and.button(2)%isChecked().and.button(3)%isChecked())
            call result%delete()
            call display%delete()
            call args%delete()
            call button(1)%click()
            call button(3)%click()
            call check('Mesh inspection preserves the mesh eye and edit history', &
                .not.s%display%geometry.and.s%display%meshes.and..not.s%display%render.and. &
                s%document%meshes(mesh%id)%visible.and.document_undo_stamp(s%document)==stamp)
        end associate
        call s%surface%resize(960,720)
        call set_camera_reference(s,.true.)
        call frame_workspace_scene(s)
        stamp=document_undo_stamp(s%document)
        call request('{"section_axis":"Z","section_offset":0.5}')
        if(len(error)>0)error stop error
        exact=.true.
        area=.true.
        do side=0,1
            if(side==1)call s%widgets%canvas_mesh%section_flip%click()
            call set_viewport_orientation(s,6+side)
            call frame_workspace_scene(s)
            do member=1,2
                point=f%point_to_world([member-0.75_rk,0.25_rk,0.5_rk])
                call live_viewport_point(s,point,x,y)
                call pick_mesh_cell(s,x,y,picked,part,cell,face)
                exact=exact.and.picked==mesh%id.and.part==member.and.cell==1+4*side.and.face==0
            end do
            call set_viewport_orientation(s,2)
            call frame_workspace_scene(s)
            do i=0,1
                z=0.25_rk+0.5_rk*i
                call live_viewport_point(s,f%point_to_world([0.75_rk,0.0_rk,z]),x,y)
                box(:,1)=[x+3,y-3]
                box(:,2)=[x-3,y+3]
                call collect_viewport_region(s,box,area_box,targets)
                area=area.and.(size(targets)==merge(1,0,i==side))
                lasso=reshape([x-3,y-3,x+4,y-2,x+3,y+3,x-3,y+4],[2,4])
                call collect_viewport_region(s,lasso,area_lasso,targets)
                area=area.and.(size(targets)==merge(1,0,i==side))
            end do
            z=0.5_rk*side
            call live_viewport_point(s,f%point_to_world([0.0_rk,0.0_rk,z]),screen(1),screen(2))
            call live_viewport_point(s,f%point_to_world([2.0_rk,0.0_rk,z+0.5_rk]),corner(1),corner(2))
            box(:,1)=min(screen,corner)-2
            box(:,2)=max(screen,corner)+2
            call collect_viewport_region(s,box,area_box,targets)
            area=area.and.size(targets)==1
            box(1,2)=0.5_rk*(screen(1)+corner(1))
            call collect_viewport_region(s,box,area_box,targets)
            area=area.and.size(targets)==0
        end do
        call check('A 5 mm cut picks the original hex on each retained side of both tilted patches',exact)
        call check('Crossing boxes, enclosing boxes and lassos follow the retained mesh on both sides',area)
        call request('{"section_plane":{"point":[0,0,5],"normal":[0,0,2],"working_frame":true,"unit":"mm"},"keep_side":"negative"}')
        if(len(error)>0)error stop error
        camera=result%objectValue('camera')
        values=camera%arrayValue('mesh_section_point')
        point=[(values%doubleAt(i),i=0,2)]
        ok=norm2(point-f%point_to_world([0.0_rk,0.0_rk,0.5_rk]))<1.0e-10_rk
        call values%delete()
        values=camera%arrayValue('mesh_section_normal')
        ok=ok.and.norm2([(values%doubleAt(i),i=0,2)]-f%axes(:,3))<1.0e-10_rk
        call values%delete()
        call camera%delete()
        s%document%frames%active=0
        call mesh_section_position(s,plane,mode,offset)
        ok=ok.and.norm2(plane%origin-point)<1.0e-10_rk
        call check('Assistant returns the fixed World plane after converting the local millimetre point',ok)
        call request('{"mode":"lattice","section_plane":{"point":[0,0,0],"normal":[0,0,0]}}')
        ok=len(error)>0.and.s%section%mode==5.and.s%mesh_view==0
        call request('{"section_axis":"off","keep_side":"positive"}')
        call check('Invalid section requests preserve the presentation and cut',ok.and.len(error)>0.and.s%section%mode==5)
        s%document%frames%active=s%document%frames%index_of('Tilted block')
        call request('{"section_axis":"grid","section_offset":0.5}')
        if(len(error)>0)error stop error
        call set_grid_plane(s,2)
        call mesh_section_position(s,plane,mode,offset)
        call check('Grid cut follows XZ and retains the signed 5 mm offset',norm2(plane%axes(:,3)+f%axes(:,2))<1.0e-10_rk.and.offset==0.5_rk)
        call s%selection%change(selection_target_t(selection_patch,id,3,item=6,feature=pick_face),selection_replace)
        call s%widgets%canvas_mesh%section_axis%setCurrentIndex(5)
        call mesh_section_position(s,plane,mode,offset)
        call check('A native face cut uses the selected face midpoint and outward normal',mode==5.and.offset==0.and. &
            norm2(plane%origin-f%point_to_world([0.5_rk,0.5_rk,1.0_rk]))<1.0e-10_rk.and.norm2(plane%axes(:,3)-f%axes(:,3))<1.0e-10_rk)
        call s%selection%change(selection_target_t(selection_patch,id,3,item=2,feature=pick_face),selection_replace)
        call request('{"section_axis":"face","keep_side":"negative"}')
        if(len(error)>0)error stop error
        exact=.true.
        do side=0,1
            if(side==1)call request('{"keep_side":"positive"}')
            call set_viewport_orientation(s,5-side)
            call frame_workspace_scene(s)
            point=f%point_to_world([1.0_rk,0.25_rk,0.25_rk])
            call live_viewport_point(s,point,x,y)
            call pick_mesh_cell(s,x,y,picked,part,cell,face)
            exact=exact.and.len(error)==0.and.picked==mesh%id.and.part==1+side.and.cell==2-side.and.face==2-side
        end do
        call check('A cut on the common face picks only the retained member and its native face',exact)
        call s%widgets%viewport_switch(2)%click()
        call pick_mesh_cell(s,x,y,picked,part,cell,face)
        call collect_viewport_region(s,box,area_box,targets)
        ok=picked==0.and.size(targets)==0.and.s%document%meshes(mesh%id)%visible
        call s%widgets%viewport_switch(2)%click()
        call s%widgets%viewport_switch(3)%click()
        call pick_mesh_cell(s,x,y,picked,part,cell,face)
        call check('Hidden layers cannot be picked and Render restores the exact cell and face', &
            ok.and.picked==mesh%id.and.part==2.and.cell==1.and.face==1)
        s%document%meshes(mesh%id)%visible=.false.
        call request('{"section_axis":"off"}')
        call check('Clear a hidden mesh cut without adding an Undo step',len(error)==0.and.s%section%mode==0.and.document_undo_stamp(s%document)==stamp)
        call result%delete()
        call s%window%delete()
    contains
        subroutine request(json)
            character(*),intent(in) :: json
            type(QJsonDocument) :: doc
            type(QJsonObject) :: args
            doc=QJsonDocument_fromJson(json)
            args=doc%object()
            call result%delete()
            result=QJsonObject()
            call set_mesh_view(s,args,result,error)
            call args%delete()
            call doc%delete()
        end subroutine
        subroutine check(label,pass)
            character(*),intent(in) :: label
            logical,intent(in) :: pass
            call ut%test(ti)%check(name=label,group='studio_widgets',res=pass,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine check_multipatch_sections

    subroutine check_frame_bar(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: w
        type(coordinate_frame) :: f,after
        integer(int64) :: before
        logical :: ok
        call initialize_state(w)
        call build_ui(w,empty_document=.true.)
        call set_document_project_directory(w%document,directory)
        call w%window%resize(640,600)
        call w%window%show()
        call QApplication_processEvents()
        call invoke_command(w,frame_create_command)
        associate(c=>w%coordinates)
            call ut%test(ti)%check(name='Frame bar starts with compact unit vectors',group='studio_widgets', &
                res=c%active.and.c%field(1,2)%text()=='1'.and.c%field(3,3)%text()=='1',expected=.true.)
            ti=ti+1
            call c%title%setText('Flange')
            call c%field(1,1)%setText('3')
            call c%selector%setCurrentIndex(2)
            call c%field(1,3)%setText('-1')
            call c%selector%setCurrentIndex(0)
            ok=c%field(1,1)%text()=='3'
            call c%apply%click()
            f=w%document%frames%current()
            call ut%test(ti)%check(name='Switching rows preserves the tilted axes and origin',group='studio_widgets', &
                res=ok.and..not.c%active.and.w%document%frames%index_of('Flange')==1.and.abs(f%origin(1)-3.0_rk)<epsilon(1.0_rk) &
                .and.abs(f%axes(1,3)+sqrt(0.5_rk))<64*epsilon(1.0_rk),expected=.true.)
            ti=ti+1
            before=document_undo_stamp(w%document)
            call w%widgets%edit_frame%click()
            ok=c%active.and.c%editing
            call c%apply%click()
            after=w%document%frames%current()
            call ut%test(ti)%check(name='Reopening the tilted frame keeps the exact axes without another edit',group='studio_widgets', &
                res=ok.and.document_undo_stamp(w%document)==before.and.all(after%axes==f%axes),expected=.true.)
            ti=ti+1
        end associate
        call w%window%delete()
    end subroutine check_frame_bar

    subroutine read_about(data)
        class(*), intent(inout), optional :: data
        type(QWidget) :: modal
        type(QLabel) :: version
        modal = QApplication_activeModalWidget()
        call modal%findChild('studioAboutVersion', version)
        select type (data)
        type is (qt_string)
            data%s = ''
            if (.not.version%isNull()) data%s = version%text()
        end select
        call modal%close()
    end subroutine read_about

    subroutine read_measurement(data)
        class(*), intent(inout), optional :: data
        type(QCheckBox) :: pin
        type(QWidget) :: modal
        type(QLineEdit) :: value
        modal = QApplication_activeModalWidget()
        call modal%findChild('studioMeasureResult', value)
        call modal%findChild('studioShowMeasurement',pin)
        if(.not.pin%isNull())call pin%setChecked(.true.)
        select type (data)
        type is (qt_string)
            data%s = ''
            if (.not.value%isNull()) data%s = value%text()
        end select
        call modal%close()
    end subroutine read_measurement

    subroutine check_shared_control_table(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_document_t),target :: document
        type(coordinate_frame) :: frame
        type(multipatch_draft) :: joined
        type(multipatch_controls_t) :: shared
        type(single_patch_controls) :: controls
        type(document_undo_result_t) :: undone
        type(QWidget) :: parent
        character(:),allocatable :: error
        real(rk) :: expected(3)
        integer :: kind,id,second,assembly,member
        integer,target :: handle
        integer(int64) :: before
        logical :: ok,changed

        call set_document_project_directory(document,directory)
        document%model_unit=unit_cm
        document%display_unit=unit_mm
        call make_coordinate_frame([11,23,37]*1.0_rk,[1,0,0]*1.0_rk,[0,3,4]*1.0_rk,frame,ok)
        if(.not.ok.or..not.document%frames%append('Flange',frame))error stop 'Control table frame'
        call construct_studio_primitive(box_shape,'Flange block',[0,0,0]*1.0_rk,[4,2,3]*1.0_rk,kind,id,error,document%patches,frame=frame)
        if(len(error)>0)error stop error
        call commit_single_patch_split(kind,1,0.5_rk,second,error,catalog=document%patches,patch_id=id)
        if(len(error)>0)error stop error
        joined%name='Joined flange'
        joined%kind=kind
        joined%members=[id,second]
        joined%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=second,side_b=1)]
        assembly=0
        call save_multipatch(document%multipatches,assembly,joined,error,document%patches)
        if(len(error)>0)error stop error
        call read_document_multipatch_controls(document,assembly,shared)
        handle=assembly_control_id(shared,id,2)
        if(handle<1.or.handle/=assembly_control_id(shared,second,1))error stop 'Shared control unavailable'
        before=document_undo_stamp(document)
        expected=shared%points(:,handle)+0.5_rk*frame%axes(:,3)
        parent=QWidget()
        call QTimer_singleShot(0,raise_table_control,handle)
        changed=edit_multipatch_controls(parent,document,assembly,handle,unit_mm)
        ok=changed
        do member=1,2
            call read_single_patch_controls(kind,controls,joined%members(member),document%patches)
            ok=ok.and.norm2(controls%points(:,3-member)-expected)<1.0e-11_rk
        end do
        call ut%test(ti)%check(name='The control table moves both copies 5 mm along the tilted local Z axis', &
            group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call undo_document_edit(document,undone)
        ok=undone%changed.and.document_undo_stamp(document)==before
        do member=1,2
            call read_single_patch_controls(kind,controls,joined%members(member),document%patches)
            ok=ok.and.all(controls%points(:,3-member)==shared%points(:,handle))
        end do
        call ut%test(ti)%check(name='One Undo restores both control-table edits on the joined face', &
            group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1
        call parent%delete()
    end subroutine check_shared_control_table

    subroutine raise_table_control(data)
        class(*),optional,intent(inout) :: data
        type(QWidget) :: dialog
        type(QTableWidget) :: table
        type(QTableWidgetItem) :: cell
        type(QPushButton) :: apply
        character(:),allocatable :: text
        real(c_double) :: z
        dialog=QApplication_activeModalWidget()
        select type(data)
        type is(integer)
            call dialog%findChild('studioControlTable',table)
            call dialog%findChild('studioControlApply',apply)
            if(.not.table%isNull().and..not.apply%isNull())then
                cell=table%item(data-1,3)
                text=cell%text()
                read(text,*)z
                call cell%setText(number_text(z+5.0_c_double))
                call apply%click()
            end if
        end select
        if(dialog%isVisible())call dialog%close()
    end subroutine raise_table_control

end module forcad_test_studio_widgets
