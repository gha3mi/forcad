module forcad_test_studio_widgets
    use studio_state, only: studio_t, initialize_state, area_box, area_lasso
    use qt, only: QtfWidget, QScrollArea, QScrollBar, QTimer, QWidget, QStackedWidget, QToolButton, QAbstractButton, QImage, QColor, &
        QPainter, QLabel, QLineEdit, QTimer_singleShot, QApplication_activeModalWidget, qt_string, QApplication_processEvents, &
        QMouseEvent, QCoreApplication_sendEvent, QEvent_MouseButtonPress, QEvent_MouseMove, QEvent_MouseButtonRelease, &
        Qt_LeftButton, Qt_NoButton, QKeyEvent, Qt_Key_Return, Qt_Key_Escape, QEvent_KeyPress, QProgressBar, QJsonObject, QPoint, &
        QPushButton, QEvent_MouseButtonDblClick, QTabBar, QRect, QJsonDocument, QJsonDocument_fromJson, QThread_msleep, QJsonArray, &
        QComboBox, QDoubleSpinBox, QMainWindow, QTabWidget, QCheckBox, QSpinBox, QTableWidget, QTableWidgetItem
    use studio_construction, only: construct_studio_primitive
    use studio_edit_history, only: document_undo_stamp, undo_document_edit, document_undo_result_t
    use studio_single_patch, only: commit_single_patch_split, single_patch_controls, read_single_patch_controls, &
        publish_native_patches, single_patch_count, single_patch_name, single_patch_scene, read_single_patch_scene, &
        studio_native_patch, copy_single_patch_geometry, active_patch_id
    use studio_document, only: set_document_project_directory, studio_document_t
    use studio_ui, only: build_ui, invoke_command, select_multipatch_group, rebuild_project_tree, apply_workspace_selection, &
        set_panel_visibility, open_project_tab, apply_workspace_selection_batch
    use forunittest, only: unit_tests
    use forcad_test_studio_working_frames, only: check_control_drag_coordinates
    use, intrinsic :: iso_fortran_env, only: int8
    use studio_viewport_camera, only: settle_camera_frame
    use studio_display_refinement, only: watch_panel_scroll, refined_frame_ready
    use, intrinsic :: iso_c_binding, only: c_double
    use studio_signals, only: connect_notification
    use studio_canvas_construction,only: finish_canvas_construction
    use studio_commands, only: studio_samples, viewport_shaded, viewport_wireframe, quality_presentation, quality_custom
    use studio_preferences, only: workspace_preferences_t, read_preferences, write_preferences
    use qt_core_classes, only: QSettings
    use studio_storage_paths, only: studio_sample_path
    use studio_project_widgets, only: build_project_home
    use studio_measure_dialog, only: show_geometry_measure
    use studio_measurements, only: measurement_t
    use studio_help_dialog, only: show_about_dialog
    use studio_presentation_text, only: studio_version
    use studio_units, only: unit_mm
    use studio_viewport_depth, only: viewport_depth_t,quad_may_cover_sample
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
        type(QLineEdit) :: field
        type(QToolButton) :: tile
        type(QImage) :: image
        type(measurement_t) :: measures(3)
        integer :: i
        logical :: present_tiles, thumbnails, captions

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

        call check_frame_dialog(ut,ti,studio%home_page,output_dir)
        call check_tilted_mesh_cut(ut,ti,studio%home_page,output_dir)
        call check_multipatch_sections(ut,ti,output_dir)
        call check_boundary_dialogs(ut,ti,studio%home_page,output_dir)
        call check_pattern_dialogs(ut,ti,studio%home_page,output_dir)
        call check_face_extrusion_dialog(ut,ti,studio%home_page,output_dir)
        call check_section_directions(ut,ti,studio%home_page,output_dir)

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
        studio%document%display_unit = unit_mm
        studio%document%model_unit = unit_mm
        measures(3)%count = 1
        measures(3)%value = 24
        measures(3)%error = ''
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
        call check_join_display(ut,ti,output_dir)
        call check_live_viewport_edits(ut,ti,output_dir)
        call studio%pages%delete()
    end subroutine run_studio_widgets_tests

    subroutine check_command_registry(ut,ti,s)
        use studio_command_registry, only: registered_command
        use studio_commands, only: find_command
        use studio_operations, only: execute_operation
        use, intrinsic :: iso_fortran_env, only: int64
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

    subroutine check_join_display(ut,ti,directory)
        use studio_operations, only: execute_operation
        use, intrinsic :: iso_fortran_env,only: int64
        use forcad,only: rk
        use studio_commands,only: multipatch_ribbon_tab,interface_guides_command,interface_issues_command,undo_patch_command
        use studio_forcad,only: line_shape,rectangle_shape,box_shape
        use studio_interface_display,only: join_category,join_labels,position_join,first_join,tangent_join,second_join, &
            curvature_join,higher_join,free_join,invalid_join,ambiguous_join,unjoined_pair,show_issues,interface_display,prepare_interfaces
        use studio_multipatch,only: multipatch_draft,multipatch_join
        use studio_multipatch_collection,only: save_multipatch
        use studio_scene,only: refresh_studio_scene,studio_scene_set_visible
        use studio_viewport_camera,only: frame_workspace_scene,workspace_view_hit
        use studio_viewport_interfaces,only: interface_hit,interface_description,legend_boxes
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
            use studio_commands,only: show_inspector_command,toggle_panel_command_base,toggle_inspector_command,canvas_command
            use studio_ui,only: generate_workspace_mesh,select_project_mesh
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

        subroutine check_scene_search()
            use qt,only: QTreeWidgetItem
            use studio_project_tree,only: scene_filter_multipatches,scene_filter_all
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
        use forcad,only: coordinate_frame,make_coordinate_frame,rk
        use studio_commands,only: deform_command
        use studio_forcad,only: box_shape
        use studio_multipatch,only: multipatch_draft,multipatch_join
        use studio_multipatch_collection,only: save_multipatch
        use studio_presentation_text,only: number_text
        use studio_scene,only: refresh_studio_scene
        use studio_units,only: unit_cm
        use studio_viewport_camera,only: frame_workspace_scene,prepare_camera,project_vertex,viewport_camera,look_normal_to_frame
        use studio_viewport_deformation,only: press_lattice,drag_lattice,close_deformation_controls
        use, intrinsic :: iso_fortran_env,only: int64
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

    subroutine check_live_viewport_edits(ut,ti,directory)
        use forcad,only: coordinate_frame,make_coordinate_frame,rk,nurbs_curve
        use studio_commands,only: primitive_command,undo_patch_command,redo_patch_command,extract_patch_command,extract_section_command, &
            mirror_command,linear_pattern_command,circular_pattern_command,fillet_command,chamfer_command,deform_command
        use studio_selection,only: selection_patch,selection_control,selection_target_t,selection_replace
        use studio_forcad,only: box_shape,circle_shape,rectangle_shape,studio_native_patch
        use studio_scene,only: refresh_studio_scene
        use studio_canvas_controls,only: display_control_fields
        use studio_canvas_construction,only: construction_click,construction_move,construction_release
        use studio_viewport_camera,only: look_normal_to_frame,frame_workspace_scene,prepare_camera,project_vertex,viewport_camera,set_viewport_orientation
        use studio_viewport_deformation,only: press_lattice,drag_lattice,finish_lattice_drag,cancel_lattice_drag
        use studio_knot_interaction,only: domain_knot_anchor
        use studio_units,only: unit_cm
        use,intrinsic :: iso_fortran_env,only:int64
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
        call make_coordinate_frame([3,4,5]*1.0_rk,[1,0,1]*1.0_rk,[-1,0,1]*1.0_rk,f,valid_frame)
        if(.not.valid_frame.or..not.w%document%frames%append('Tilted',f))error stop 'Viewport working frame'
        w%document%frames%active=w%document%frames%index_of('Tilted')
        call look_normal_to_frame(w)
        w%snap_enabled=.false.
        call quality_controls()
        call compact_tool_row()
        call linked_dimensions()
        call inline_rectangle()
        call inline_sections()
        call exact_box()
        call ribbon_copies()
        call measure_and_isolate()
        call compact_workspace()
        call ruler_sections()
        call lattice_drags()
        call circle_weight()
        call pattern_copies()
        call profile_corners()
        call project_loading()
        call viewport_actions()
        call compact_status()
        call w%window%delete()
    contains
        subroutine viewport_actions()
            use qt,only: QAction
            use studio_status_hints,only: status_hint_text
            use studio_commands,only: select_tool_command,clear_selection_command,fit_scene_command,fit_around_panels_command, &
                project_show_all_command,grid_snap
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
            use qt,only: QPlainTextEdit
            use studio_status_bar,only: studio_status_log
            use studio_presentation_text,only: integer_text
            type(QLabel) :: guidance,summary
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
                call s%setProgress('Reading project geometry and connected meshes',42)
                call QApplication_processEvents()
                call check('A compact progress update preserves the percentage and performance position', &
                    index(guidance%text(),'42%')>0.and.guidance%textWidth(guidance%text())<=guidance%width().and.s%performance%x()==anchor)
                call s%setProgress('')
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
            use studio_commands,only: home_command,resume_project_command
            use studio_forcad,only: stage_studio_primitive
            use studio_project_file,only: reset_project_document,save_project_document
            use studio_scene,only: studio_scene_set_visible
            integer,parameter :: n=143
            type(QProgressBar) :: progress
            type(QLabel) :: performance
            type(QToolButton) :: messages
            type(studio_document_t) :: source
            type(studio_native_patch) :: patches(n)
            character(16) :: names(n)
            character(:),allocatable :: path,error
            integer :: i,kind,last,tab,unit,anchor
            integer(int64) :: before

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
            call w%status%setProgress('Opening project',37)
            call check('Opening progress occupies the existing status bar',progress%isVisible().and.progress%value()==37.and. &
                w%status%currentMessage()=='Opening project · 37%')
            call w%status%setAssistantActivity('Assistant · Editing the project',elapsed='1:32')
            call QApplication_processEvents()
            call check('Progress and Assistant activity keep performance anchored on the right', &
                performance%isVisible().and.performance%x()==anchor.and.performance%x()>w%status%assistant%x())
            call w%status%setAssistantActivity('',elapsed='')
            call w%status%setProgress('Reading meshes')
            call check('Unknown work has no estimated percentage',progress%maximum()==0.and.w%status%currentMessage()=='Reading meshes')
            call w%status%setProgress('')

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
                .not.w%opening_project.and..not.progress%isVisible())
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
            use studio_forcad, only: line_shape
            use studio_tool_style, only: exit_construction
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

        subroutine quality_controls()
            use studio_commands,only: view_ribbon_tab,project_ribbon_tab,quality_balanced
            use studio_viewport_camera,only: viewport_sample_count
            use studio_mcp_view,only: set_workspace
            type(QJsonObject) :: args,result,workspace
            character(:),allocatable :: error
            integer(int64) :: before
            integer :: top,height
            logical :: ok

            before=document_undo_stamp(w%document)
            call w%widgets%ribbon_tabs%setCurrentIndex(view_ribbon_tab)
            call QApplication_processEvents()
            top=w%columns%y()
            height=w%columns%height()
            associate(c=>w%widgets%ribbon)
                call c%quality_button%click()
                call c%quality_slider%setValue(quality_presentation)
                call QApplication_processEvents()
                call check('Viewport settings use the existing row without shifting panels', &
                    c%quality_preset%text()=='Presentation'.and.c%quality_bar%isVisible().and..not.w%frame_row%isVisible().and.w%columns%y()==top.and.w%columns%height()==height)
                call c%spacing%setText('2.25')
                call c%tolerance%setText('0.075')
                call c%antialiasing%setCurrentIndex(3)
                call check('Editing quality switches to Custom and applies numeric values', &
                    c%quality_preset%text()=='Custom'.and.w%viewport_quality==quality_custom.and. &
                    c%quality_slider%value()==quality_custom.and. &
                    w%custom_quality%spacing==2.25_rk.and.w%custom_quality%tolerance==0.075_rk.and.viewport_sample_count(w)==8)
                call c%adaptive%click()
                call c%quality_slider%setValue(quality_balanced)
                ok=c%adaptive%isChecked().and.viewport_sample_count(w)==4
                call c%quality_slider%setValue(quality_custom)
                call check('Custom survives preset changes and respects Adaptive', &
                    ok.and..not.c%adaptive%isChecked().and..not.c%tolerance%isEnabled().and.viewport_sample_count(w)==8.and.c%tolerance%text()=='0.075')
                call c%spacing%setText('0')
                call check('Invalid spacing leaves the previous quality intact',w%custom_quality%spacing==2.25_rk)
                args=QJsonObject()
                result=QJsonObject()
                call args%insert('spacing_px',3.5_rk)
                call args%insert('samples_per_pixel',3)
                call set_workspace(w,args,result,error)
                call check('Unsupported antialiasing rejects the entire workspace edit', &
                    len(error)>0.and.w%custom_quality%spacing==2.25_rk.and.viewport_sample_count(w)==8)
                call args%insert('samples_per_pixel',16)
                call args%insert('adaptive',.true.)
                call set_workspace(w,args,result,error)
                workspace=result%objectValue('workspace')
                call check('Assistant returns the same custom quality as the ribbon',len(error)==0.and. &
                    workspace%stringValue('viewport_quality')=='custom'.and.workspace%intValue('samples_per_pixel')==16.and. &
                    c%tolerance%isEnabled().and.c%spacing%text()=='3.5'.and.viewport_sample_count(w)==16)
                call workspace%delete()
                call result%delete()
                call args%delete()
                if(.not.w%interactive_quality)call c%navigation_detail%click()
                w%control_dragging=.true.
                ok=viewport_sample_count(w)==1
                w%control_dragging=.false.
                call check('Fast navigation restores the selected antialiasing',ok.and.viewport_sample_count(w)==16)
                call c%quality_slider%setValue(quality_balanced)
                call w%widgets%ribbon_tabs%setCurrentIndex(project_ribbon_tab)
                call QApplication_processEvents()
                call check('Leaving View restores the working frame without an Undo step', &
                    w%frame_row%isVisible().and..not.c%quality_bar%isVisible().and.document_undo_stamp(w%document)==before)
            end associate
        end subroutine

        subroutine linked_dimensions()
            use studio_commands,only: construction_command,inspect_design_command
            use qt,only: QHeaderView
            use studio_project_tree,only: scene_feature_row
            use studio_forcad,only: extrude_operation
            type(single_patch_controls) :: controls
            integer(int64) :: before,created,edited,unrelated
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
                call w%tool%value%setText('Depth = 5')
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
                call invoke_command(w,undo_patch_command)
                call invoke_command(w,undo_patch_command)
                call invoke_command(w,undo_patch_command)
                call invoke_command(w,undo_patch_command)
                call check('Undoing creation releases the parameter names', &
                    document_undo_stamp(w%document)==before.and.c%design%model%definition_count()==0)
            end associate
        end subroutine

        real(rk) function volume_of(id)
            use forcad,only: nurbs_volume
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
            use studio_commands,only: fit_scene_command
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
            use studio_commands,only: loft_command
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

        subroutine ribbon_copies()
            use studio_scene,only: set_studio_material,get_studio_material
            use studio_commands,only: model_ribbon_tab
            type(QToolButton) :: duplicate,offset
            type(qt_string),target :: input
            integer :: copy,rgb(3),opacity,original(3),alpha
            integer(int64) :: before
            logical :: ok

            call w%widgets%ribbon_tabs%setCurrentIndex(model_ribbon_tab)
            call w%command_ribbon%findChild('studioModelDuplicateButton',duplicate)
            call w%command_ribbon%findChild('studioCopyPatchButton',offset)
            call select_patch(box,3)
            call get_studio_material(w%document%scene,3,box,original,alpha)
            call set_studio_material(w%document%scene,3,box,[10,20,30],140)
            before=document_undo_stamp(w%document)
            call duplicate%click()
            copy=active_patch_id(3,w%document%patches)
            call get_studio_material(w%document%scene,3,copy,rgb,opacity)
            ok=copy/=box.and.all(rgb==[10,20,30]).and.opacity==140
            call invoke_command(w,undo_patch_command)
            call check('Duplicate preserves the source appearance in one edit',ok.and.document_undo_stamp(w%document)==before)
            call select_patch(box,3)
            input%s='copy'
            if(.not.offset%isEnabled())error stop 'No offset copy for the selected box'
            call QTimer_singleShot(0,apply_frame_copy,input)
            call offset%click()
            copy=active_patch_id(3,w%document%patches)
            call get_studio_material(w%document%scene,3,copy,rgb,opacity)
            ok=copy/=box.and.all(rgb==[10,20,30]).and.opacity==140
            call invoke_command(w,undo_patch_command)
            call check('Offset copy preserves the source appearance in one edit',ok.and.document_undo_stamp(w%document)==before)
            call set_studio_material(w%document%scene,3,box,original,alpha)
        end subroutine

        subroutine measure_and_isolate()
            use studio_commands,only: measure_geometry_command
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
            use qt,only: QSize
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
                if(hint%width>w%command_ribbon%width())fits=.false.
            end do
            call check('All ribbon pages fit at compact desktop width',fits)
        end subroutine

        subroutine compact_workspace()
            use qt,only: QObject
            use studio_commands,only: apply_interval_command
            use studio_commands,only: open_mesh_dialog_command,toggle_patch_inspection_command,model_ribbon_tab,mesh_ribbon_tab
            use studio_viewport_camera,only: workspace_view_hit,clear_fit_bounds,fit_around_panels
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
            call w%command_ribbon%findChild('studioViewportQuality',control)
            ok=control%isNull()
            call w%command_ribbon%findChild('studioVolumeMeshLayer',control)
            ok=ok.and.control%isNull()
            call w%tool_strip%findChild('studioViewportQuality',control)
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
            call invoke_command(w,open_mesh_dialog_command)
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
            call invoke_command(w,open_mesh_dialog_command)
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
            call check('The six viewport controls fit on one row beside the Inspector', &
                w%viewport_controls%width()<=w%viewport_aperture%width().and.w%widgets%viewport_pick%y()==w%widgets%viewport_visibility%y().and. &
                w%widgets%viewport_visibility%isVisible().and.w%viewport_controls%height()<=36)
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
            use studio_commands,only: show_knots_command,domain_probe_command,domain_split_command
            use studio_operations,only: execute_operation
            use studio_multipatch_refinement,only: edit_document_knots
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
            use studio_tool_style,only: exit_control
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
                    call check('Custom pattern direction rejects a zero vector',.not.w%tool%ready)
                    call w%tool%axis_vector(2)%setText('1')
                end if
                call w%tool%value%setText('15')
                ok=w%tool%ready.and.document_undo_stamp(w%document)==before
                if(op==circular_pattern_command)then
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
            type(nurbs_curve) :: profile
            type(studio_native_patch) :: source(1)
            type(viewport_camera) :: camera
            integer(int64) :: before
            real(rk) :: xyz(4,3),pos(3)
            integer :: op,kind,poly,old_count
            character(:),allocatable :: error
            logical :: ok

            xyz(1,:)=[0,0,0]
            xyz(2,:)=[5,0,0]
            xyz(3,:)=[5,5,0]
            xyz(4,:)=[5,5,5]
            call profile%set([0.0_rk,0.0_rk,0.3_rk,0.7_rk,1.0_rk,1.0_rk],xyz,degree=1)
            allocate(source(1)%geometry,source=profile)
            call publish_native_patches(source,['Bent profile'],kind,poly,error,catalog=w%document%patches)
            if(len(error)>0)error stop error
            call refresh_studio_scene(w%document%scene,w%document%patches)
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
        use studio_mcp_construction,only: build_model
        use,intrinsic :: iso_fortran_env,only: int64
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
        use studio_multipatch_refinement,only: edit_document_knots,move_document_knots
        use,intrinsic :: iso_fortran_env,only:int64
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

    subroutine check_live_mesh(ut,ti,s,group)
        use studio_commands,only: open_mesh_dialog_command,mesh_edges_command
        use,intrinsic :: iso_fortran_env,only: int64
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
        call invoke_command(s,open_mesh_dialog_command)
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
        call invoke_command(s,open_mesh_dialog_command)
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
        call invoke_command(s,open_mesh_dialog_command)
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
        use studio_commands,only: primitive_command,undo_patch_command,construction_command
        use studio_forcad,only: rk,point_shape,line_shape,circle_shape,arc_shape,rectangle_shape,box_shape,cylinder_shape,tube_shape, &
            extrude_operation,revolve_operation
        use studio_canvas_construction,only: construction_click,construction_move
        use studio_selection,only: selection_patch,selection_target_t,selection_replace
        use studio_viewport_camera,only: look_normal_to_frame
        use,intrinsic :: iso_fortran_env,only:int64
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
        use forcad,only: rk,plane_yz,coordinate_frame
        use studio_commands,only: primitive_command
        use studio_forcad,only: rectangle_shape,box_shape
        use studio_canvas_construction,only: construction_click,construction_move,cancel_canvas_construction
        use studio_viewport_camera,only: look_normal_to_frame
        use,intrinsic :: iso_fortran_env,only: int64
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
        use forcad,only: coordinate_frame,rk
        use studio_commands,only: translate_geometry_command,transform_exact_base,transform_apply_command,transform_done_command
        use studio_mcp_transforms,only: transform_selection,transform_scene
        use studio_scene,only: refresh_studio_scene,geometry_center
        use studio_viewport_camera,only: set_camera_reference,set_viewport_orientation,frame_workspace_scene, &
            viewport_camera,prepare_camera,gizmo_screen_axes
        use studio_viewport_transform,only: transform_gizmo_point,transform_gizmo_pivot
        use, intrinsic :: iso_fortran_env,only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: group,ids(2)
        type(coordinate_frame),intent(in) :: frame
        type(single_patch_controls) :: before(2),current
        type(document_undo_result_t) :: undone
        type(viewport_camera) :: camera
        real(rk) :: center(3),expected(3),delta(3),axes(2,3),start(2),finish(2),values(3)
        integer :: op,route,member,i,axis
        integer,target :: dialog_mode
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
            do route=1,4
                call select_multipatch_group(s,group,reveal=.false.)
                call set_viewport_orientation(s,merge(2,6,op==1))
                call frame_workspace_scene(s)
                if(s%transform_mode/=op)call invoke_command(s,translate_geometry_command+op-1)
                if(.not.prepare_camera(s,camera))error stop 'No camera for transform test'
                axis=merge(1,3,op==3)
                select case(route)
                case(1)
                    ok=transform_gizmo_point(s,axis,0.15_rk,start(1),start(2))
                    if(op/=2)ok=transform_gizmo_point(s,axis,0.8_rk,start(1),start(2))
                    if(.not.ok)error stop 'Tilted transform handle is outside the viewport'
                    axes=gizmo_screen_axes(camera,frame)
                    select case(op)
                    case(1); finish=start+0.5_rk*camera%scale*axes(:,axis)
                    case(2); ok=transform_gizmo_point(s,axis,0.4_rk,finish(1),finish(2))
                    case default; finish=start+67.0_rk*axes(:,axis)/norm2(axes(:,axis))
                    end select
                    call mouse(QEvent_MouseButtonPress,start,Qt_LeftButton,Qt_LeftButton)
                    if(s%transform_drag%axis/=axis)error stop 'Mouse did not acquire the tilted transform handle'
                    call mouse(QEvent_MouseMove,finish,Qt_NoButton,Qt_LeftButton)
                    if(document_undo_stamp(s%document)/=stamp)error stop 'Mouse preview recorded Undo'
                    call mouse(QEvent_MouseButtonRelease,finish,Qt_LeftButton,Qt_NoButton)
                case(2)
                    values=0.0_rk
                    if(op==1)then
                        call s%widgets%transform_inputs(3)%setValue(5.123456789_rk)
                        call ut%test(ti)%check(name='Compact transform inputs retain nine decimal places',group='studio_widgets', &
                            res=abs(s%widgets%transform_inputs(3)%value()-5.123456789_rk)<1.0e-11_rk,expected=.true.)
                        ti=ti+1
                        values(3)=5.0_rk
                    end if
                    if(op==2)values(3)=90.0_rk
                    if(op==3)values=[2,1,1]
                    do i=1,3
                        call s%widgets%transform_inputs(i)%setValue(values(i))
                    end do
                    if(.not.s%transform_drag%numeric.or.document_undo_stamp(s%document)/=stamp)error stop 'Exact transform did not update live'
                    call invoke_command(s,transform_apply_command)
                case(3)
                    dialog_mode=op
                    call QTimer_singleShot(0,fill_exact_transform,dialog_mode)
                    call invoke_command(s,transform_exact_base+op)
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
            call check(trim(names(op))//' agrees for Qt drag, quick inputs, exact dialog and Assistant with one assembly Undo',pass)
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
        call request('{"op":"scale","factors":[1,0,1]}')
        call check('A singular scale is rejected without changing Undo',len(error)>0.and.document_undo_stamp(s%document)==stamp)
        call request('{"steps":[{"op":"scale","axis":"X","value":2},{"op":"move","axis":"Z","value":5}],'// &
            '"unit":"mm","working_frame":true,"pivot":[10,-20,30]}',scene=.true.)
        if(len(error)>0)error stop error
        center=frame%point_to_world([1,-2,3]*1.0_rk)
        pass=.true.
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
        subroutine request(json,scene)
            character(*),intent(in) :: json
            logical,optional,intent(in) :: scene
            type(QJsonDocument) :: doc
            type(QJsonObject) :: args,result
            doc=QJsonDocument_fromJson(json)
            args=doc%object()
            result=QJsonObject()
            if(present(scene))then
                call transform_scene(s,args,result,error)
            else
                call transform_selection(s,args,result,error)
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
        use forcad,only: coordinate_frame,rk
        use studio_commands,only: affine_geometry_command,frame_align_command
        use studio_selection,only: selection_target_t,selection_patch,selection_replace
        use studio_mcp_transforms,only: transform_selection
        use studio_mcp_view,only: inspect_view
        use studio_scene,only: refresh_studio_scene
        use, intrinsic :: iso_fortran_env,only: int64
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
        integer,target :: dialog_mode
        logical :: ok
        character(:),allocatable :: error
        character(*),parameter :: requests(*)=[character(150):: &
            '{"op":"affine","matrix":[[1,0.5,0],[0,1,0],[0,0,1]],"offset":[0,0,5],"pivot":[10,-20,30],"working_frame":true,"unit":"mm"}', &
            '{"op":"align","destination":"World"}','{"op":"align","destination":"Flange"}', &
            '{"op":"align","source":"World","destination":"Flange"}']
        character(*),parameter :: labels(*)=[character(78):: &
            'Shear and move 5 mm about a local pivot in the exact dialog and Assistant', &
            'Align the tilted multipatch to World in the dialog and Assistant', &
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
                    dialog_mode=mode
                    call QTimer_singleShot(0,fill_affine_alignment,dialog_mode)
                    call invoke_command(s,merge(affine_geometry_command,frame_align_command,mode==1))
                    if(mode==1)then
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
        call QTimer_singleShot(0,change_alignment_destination,s)
        call invoke_command(s,frame_align_command)
        s%document%frames%entries(1)%placement=frame
        ok=document_undo_stamp(s%document)==stamp
        do member=1,2
            call read_single_patch_controls(3,current,ids(member),s%document%patches)
            ok=ok.and.all(current%points==before(member)%points)
        end do
        call ut%test(ti)%check(name='Redefining an alignment frame while the dialog is open cancels the edit', &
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

    subroutine change_alignment_destination(data)
        class(*),optional,intent(inout) :: data
        type(QWidget) :: dialog
        type(QComboBox) :: options
        type(QPushButton) :: apply
        select type(s=>data)
        type is(studio_t)
            dialog=QApplication_activeModalWidget()
            call dialog%findChild('studioAlignFrom',options)
            call options%setCurrentIndex(0)
            call dialog%findChild('studioAlignTo',options)
            call options%setCurrentIndex(1)
            s%document%frames%entries(1)%placement%origin(1)=s%document%frames%entries(1)%placement%origin(1)+1
            call dialog%findChild('studioFrameApply',apply)
            call apply%click()
        end select
    end subroutine change_alignment_destination

    subroutine fill_affine_alignment(data)
        class(*),optional,intent(inout) :: data
        type(QWidget) :: dialog
        type(QComboBox) :: options
        type(QDoubleSpinBox) :: field
        type(QPushButton) :: apply
        character(*),parameter :: keys(*)=[character(8)::'MatrixXY','OffsetZ','PivotX','PivotY','PivotZ']
        real(c_double),parameter :: values(*)=[0.5_c_double,5.0_c_double,10.0_c_double,-20.0_c_double,30.0_c_double]
        integer :: i
        dialog=QApplication_activeModalWidget()
        select type(mode=>data)
        type is(integer)
            if(mode==1)then
                call dialog%findChild('studioTransformPivotMode',options)
                call options%setCurrentIndex(2)
                do i=1,size(keys)
                    call dialog%findChild('studioTransform'//trim(keys(i)),field)
                    call field%setValue(values(i))
                end do
                call dialog%findChild('studioTransformApply',apply)
            else
                call dialog%findChild('studioAlignFrom',options)
                if(options%currentText()/='Flange')error stop 'Expected the active source frame'
                if(mode==4)call options%setCurrentIndex(0)
                call dialog%findChild('studioAlignTo',options)
                call options%setCurrentIndex(merge(0,1,mode==2))
                call dialog%findChild('studioFrameApply',apply)
            end if
            call apply%click()
        end select
    end subroutine fill_affine_alignment

    subroutine fill_exact_transform(data)
        class(*),optional,intent(inout) :: data
        type(QWidget) :: dialog
        type(QDoubleSpinBox) :: field
        type(QPushButton) :: apply
        dialog=QApplication_activeModalWidget()
        select type(op=>data)
        type is(integer)
            select case(op)
            case(1); call dialog%findChild('studioTransformOffsetZ',field); call field%setValue(5.0_c_double)
            case(2); call dialog%findChild('studioTransformAngleZ',field); call field%setValue(90.0_c_double)
            case default; call dialog%findChild('studioTransformScaleX',field); call field%setValue(2.0_c_double)
            end select
            call dialog%findChild('studioTransformApply',apply)
            call apply%click()
        end select
    end subroutine

    subroutine check_quality_finding(ut,ti)
        use studio_assistant_transcript, only: assistant_transcript_t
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
        use studio_assistant_transcript, only: assistant_transcript_t
        use studio_assistant_markup, only: assistant_html
        use qt, only: QTextEdit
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
        use studio_workspace_preferences, only: apply_viewport_preferences
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        type(workspace_preferences_t) :: prefs, loaded
        type(studio_t) :: reopened
        type(QSettings) :: settings
        logical :: restored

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
        prefs%viewport_quality = quality_custom
        prefs%custom_quality%spacing = 2.25_c_double
        prefs%custom_quality%tolerance = 0.075_c_double
        prefs%custom_quality%samples = 8
        prefs%custom_quality%adaptive = .false.
        call write_preferences(prefs, path)
        call read_preferences(loaded, restored, path)
        call ut%test(ti)%check(name="Wireframe retains the shaded edge preference when reopened", group="studio_widgets", &
            res=restored .and. loaded%viewport_style==viewport_wireframe .and. .not.loaded%geometry_edges, expected=.true.)
        ti = ti + 1
        call apply_viewport_preferences(reopened,loaded)
        call ut%test(ti)%check(name="Custom viewport values survive a settings round trip", group="studio_widgets", &
            res=reopened%viewport_quality==quality_custom .and. reopened%custom_quality%spacing==2.25_c_double .and. &
            reopened%custom_quality%tolerance==0.075_c_double .and. reopened%custom_quality%samples==8 .and. &
            .not.reopened%custom_quality%adaptive, expected=.true.)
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
    end subroutine check_viewport_pixels

    subroutine check_sample_bounds(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(viewport_depth_t) :: buffer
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
    end subroutine check_sample_bounds

    subroutine check_camera_settle(ut, ti, studio)
        use studio_live_viewport,only: paint_live_viewport
        use studio_state,only: viewport_workload_t
        use studio_viewport_camera,only: viewport_camera,prepare_camera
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

        panel = QScrollArea()
        studio%viewport_quality = quality_presentation
        studio%display_cache%panel_scroll_timer = QTimer(panel)
        studio%display_cache%redraw_requested = .true.
        call watch_panel_scroll(studio, panel)
        bar = panel%verticalScrollBar()
        call bar%setRange(0, 100)
        call bar%setValue(12)
        deferred = .not.refined_frame_ready(studio)
        call studio%display_cache%panel_scroll_timer%stop()
        call ut%test(ti)%check(name="Panel scrolling defers a pending Presentation frame until idle", &
            group="studio_widgets", res=deferred.and.refined_frame_ready(studio), expected=.true.)
        ti = ti + 1
        call panel%delete()
    end subroutine check_panel_scroll

    subroutine check_refinement_batches(ut, ti)
        use forcad, only: nurbs_curve, rk
        use studio_display_refinement, only: connect_display_refinement, request_display_refinement, finish_display_refinement, display_grid_current
        use studio_scene, only: refresh_studio_scene
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: n = 41
        type(studio_t), target :: studio
        type(studio_native_patch) :: members(n)
        type(nurbs_curve) :: curve
        character(16) :: names(n)
        character(:), allocatable :: error
        integer :: i, kind, last, hidden, resolutions(3,n), rank, side
        integer(int64) :: started, now, rate, bytes
        logical :: complete, replaced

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
        studio%viewport_quality=quality_presentation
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
            if(studio%display_cache%redraw_requested)exit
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
        call ut%test(ti)%check(name="Presentation refines every visible coarse curve after replacing an in-flight batch", &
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

    subroutine check_boundary_dialogs(ut,ti,parent,directory)
        use forcad,only: nurbs_curve,rk
        use studio_project_file,only: reset_project_document
        use studio_construction_draft,only: construction_draft
        use studio_forcad,only: studio_native_patch,rectangle_shape
        use studio_boundary_dialog,only: edit_boundary_feature
        use studio_selection,only: selection_set_t,selection_target_t,selection_add,selection_patch,selection_control,pick_edge
        use, intrinsic :: iso_fortran_env,only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: directory
        type(studio_document_t),target :: project
        type(selection_set_t) :: selection
        type(construction_draft),allocatable :: draft
        type(studio_native_patch) :: source(1)
        type(nurbs_curve) :: curve
        type(qt_string),target :: mode
        real(rk) :: xyz(4,3)
        integer :: i,id,kind,before
        integer,parameter :: order(4)=[1,4,2,3]
        integer(int64) :: stamp
        character(:),allocatable :: error
        logical :: ready

        call reset_project_document(project,.false.)
        call set_document_project_directory(project,directory)
        xyz(1,:)=[0,0,0]
        xyz(2,:)=[5,0,0]
        xyz(3,:)=[5,5,0]
        xyz(4,:)=[5,5,5]
        call curve%set([0.0_rk,0.0_rk,0.3_rk,0.7_rk,1.0_rk,1.0_rk],xyz,degree=1)
        allocate(source(1)%geometry,source=curve)
        call publish_native_patches(source,['Bent profile'],kind,id,error,catalog=project%patches)
        if(len(error)>0)error stop error
        do i=2,3
            call selection%change(selection_target_t(selection_control,id,1,item=i),selection_add)
        end do
        stamp=document_undo_stamp(project)
        before=single_patch_count(1,project%patches)
        mode%s='corners'
        call QTimer_singleShot(0,preview_boundaries,mode)
        call edit_boundary_feature(parent,project%patches,4,3,id,unit_mm,unit_mm,selection,draft,error)
        ready=allocated(draft)
        if(ready)ready=allocated(draft%outlines(1)%trim_points)
        if(ready)ready=size(draft%outlines(1)%trim_points,3)==2.and.draft%ready
        if(ready)ready=abs(draft%outlines(1)%trim_points(1,1,1)-4.5_rk)<1.0e-14_rk.and. &
            abs(draft%outlines(1)%trim_points(2,2,1)-2.5e-9_rk)<1.0e-20_rk
        call ut%test(ti)%check(name='Native corner preview uses both selected controls without editing the project',group='studio_widgets', &
            res=ready.and.single_patch_count(1,project%patches)==before.and.document_undo_stamp(project)==stamp,expected=.true.)
        ti=ti+1

        call construct_studio_primitive(rectangle_shape,'Face',[0.0_rk,0.0_rk,0.0_rk],[3.0_rk,2.0_rk,0.0_rk],kind,id,error,project%patches)
        if(len(error)>0)error stop error
        call selection%clear()
        do i=1,4
            call selection%change(selection_target_t(selection_patch,id,2,item=order(i),feature=pick_edge),selection_add)
        end do
        mode%s='fill'
        call QTimer_singleShot(0,preview_boundaries,mode)
        call edit_boundary_feature(parent,project%patches,1,3,0,unit_mm,unit_mm,selection,draft,error)
        ready=allocated(draft)
        if(ready)ready=all(draft%outlines(1)%side_sources(:4)==[1,3,4,2]).and.draft%ready
        call ut%test(ti)%check(name='Native fill preview maps picked edges in arbitrary order',group='studio_widgets',res=ready,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine preview_boundaries(data)
        class(*),optional,intent(inout) :: data
        type(QWidget) :: dialog
        type(QPushButton) :: button
        type(QComboBox) :: order
        type(QCheckBox) :: asymmetric
        type(QLineEdit) :: incoming,outgoing
        dialog=QApplication_activeModalWidget()
        select type(data)
        type is(qt_string)
            if(data%s=='fill')then
                call dialog%findChild('studioFillOrder',order)
                if(order%isNull())error stop 'Missing automatic boundary order control'
                if(order%currentIndex()/=0)error stop 'Automatic ordering should be the default'
            else
                call dialog%findChild('studioCornerSize',incoming)
                call dialog%findChild('studioOutgoingSetback',outgoing)
                call dialog%findChild('studioAsymmetricSetback',asymmetric)
                if(incoming%isNull().or.outgoing%isNull().or.asymmetric%isNull())error stop 'Missing chamfer setback fields'
                call asymmetric%setChecked(.true.)
                call incoming%setText('0.5')
                call outgoing%setText('2.5e-9')
            end if
        end select
        call dialog%findChild('studioBoundaryPreview',button)
        if(button%isNull())error stop 'Missing boundary preview button'
        call button%click()
    end subroutine

    subroutine check_pattern_dialogs(ut,ti,parent,directory)
        use forcad,only: rk,coordinate_frame,make_coordinate_frame,mirror_copy,linear_pattern,circular_pattern,nurbs_curve
        use studio_project_file,only: reset_project_document
        use studio_forcad,only: line_shape,box_shape,point_shape
        use studio_construction_draft,only: construction_draft
        use studio_pattern_dialog,only: edit_geometry_pattern
        use studio_selection,only: selection_set_t,selection_target_t,selection_add,selection_patch,pick_face
        use, intrinsic :: iso_fortran_env,only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: directory
        type(studio_document_t),target :: project
        type(selection_set_t) :: selected
        type(construction_draft),allocatable :: draft
        type(coordinate_frame) :: f
        integer,target :: operation
        integer :: kind,line,other,face,point1,point2,i,before
        integer(int64) :: stamp
        character(:),allocatable :: error
        real(rk),parameter :: zero(3)=0.0_rk
        real(rk) :: xyz(3)
        logical :: ready

        call reset_project_document(project,.false.)
        call set_document_project_directory(project,directory)
        project%model_unit=unit_mm
        before=project%patches%patch_count(1)
        call construct_studio_primitive(line_shape,'First',[2.0_rk,0.0_rk,0.0_rk],[2.0_rk,0.0_rk,1.0_rk],kind,line,error,project%patches)
        if(len(error)>0)error stop error
        call make_coordinate_frame([1.0_rk,0.0_rk,0.0_rk],[0.0_rk,0.0_rk,1.0_rk],[1.0_rk,1.0_rk,0.0_rk],f,ready)
        if(.not.ready)error stop 'Tilted mirror fixture'
        call construct_studio_primitive(box_shape,'Tilted block',zero,[2.0_rk,2.0_rk,2.0_rk],kind,face,error,project%patches,frame=f)
        if(len(error)>0)error stop error
        call selected%change(selection_target_t(selection_patch,line,1),selection_add)
        call selected%change(selection_target_t(selection_patch,face,3,item=5,feature=pick_face),selection_add)
        stamp=document_undo_stamp(project)
        operation=mirror_copy
        call QTimer_singleShot(0,preview_pattern,operation)
        call edit_geometry_pattern(parent,project,selected,operation,unit_mm,draft,error)
        ready=allocated(draft)
        if(ready)ready=draft%ready.and.size(draft%patches)==1
        if(ready)then
            select type(g=>draft%patches(1)%geometry)
            type is(nurbs_curve)
                ready=norm2(g%cmp_Xg(0.0_rk)-[1.0_rk,-1.0_rk,0.0_rk])<1.0e-12_rk
            class default
                ready=.false.
            end select
        end if
        operation=0
        call QTimer_singleShot(0,preview_pattern,operation)
        call edit_geometry_pattern(parent,project,selected,mirror_copy,unit_mm,draft,error)
        ready=ready.and..not.allocated(draft).and.len(error)==0
        call ut%test(ti)%check(name='Native Mirror previews the selected line about a tilted face without editing either',group='studio_widgets', &
            res=ready.and.document_undo_stamp(project)==stamp.and.project%patches%patch_count(1)==before+1,expected=.true.)
        ti=ti+1

        call construct_studio_primitive(line_shape,'Second',[4.0_rk,0.0_rk,0.0_rk],[4.0_rk,0.0_rk,1.0_rk],kind,other,error,project%patches)
        if(len(error)>0)error stop error
        call selected%clear()
        call selected%change(selection_target_t(selection_patch,line,1),selection_add)
        call selected%change(selection_target_t(selection_patch,other,1),selection_add)
        operation=circular_pattern
        call QTimer_singleShot(0,preview_pattern,operation)
        call edit_geometry_pattern(parent,project,selected,operation,unit_mm,draft,error)
        ready=allocated(draft)
        if(ready)ready=draft%ready.and.size(draft%patches)==6
        if(ready)then
            do i=1,size(draft%patches)
                select type(g=>draft%patches(i)%geometry)
                type is(nurbs_curve)
                    xyz=g%cmp_Xg(0.0_rk)
                    ready=ready.and.(xyz(1)<-1.0_rk.or.abs(xyz(2))>1.0_rk)
                class default
                    ready=.false.
                end select
            end do
        end if
        call ut%test(ti)%check(name='Native Full circle previews three extra stations per source and leaves the seam open',group='studio_widgets', &
            res=ready.and.project%patches%patch_count(1)==before+2,expected=.true.)
        ti=ti+1

        call construct_studio_primitive(point_shape,'Start',zero,zero,kind,point1,error,project%patches)
        if(len(error)>0)error stop error
        call construct_studio_primitive(point_shape,'End',[0.0_rk,3.0_rk,4.0_rk],zero,kind,point2,error,project%patches)
        if(len(error)>0)error stop error
        call selected%clear()
        call selected%change(selection_target_t(selection_patch,line,1),selection_add)
        call selected%change(selection_target_t(selection_patch,point1,1),selection_add)
        call selected%change(selection_target_t(selection_patch,point2,1),selection_add)
        operation=linear_pattern
        call QTimer_singleShot(0,preview_pattern,operation)
        call edit_geometry_pattern(parent,project,selected,operation,unit_mm,draft,error)
        ready=allocated(draft)
        if(ready)ready=draft%ready.and.size(draft%patches)==2
        if(ready)then
            select type(g=>draft%patches(2)%geometry)
            type is(nurbs_curve)
                ready=norm2(g%cmp_Xg(0.0_rk)-[2.0_rk,-1.2e-6_rk,-1.6e-6_rk])<1.0e-14_rk
            class default
                ready=.false.
            end select
        end if
        call ut%test(ti)%check(name='Native Linear pattern resolves two reference points and a signed extent in scientific notation', &
            group='studio_widgets',res=ready.and.project%patches%patch_count(1)==before+4,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine preview_pattern(data)
        use forcad,only: mirror_copy,linear_pattern,circular_pattern
        class(*),optional,intent(inout) :: data
        type(QWidget) :: dialog
        type(QComboBox) :: reference,spacing
        type(QSpinBox) :: copies
        type(QLineEdit) :: distance
        type(QPushButton) :: preview
        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioPatternReference',reference)
        call dialog%findChild('studioPatternPreview',preview)
        if(reference%isNull().or.preview%isNull())error stop 'Missing pattern placement or preview control'
        select type(data)
        type is(integer)
            if(data==0)then
                call dialog%close()
                return
            end if
            if(data/=mirror_copy)then
                call dialog%findChild('studioPatternSpacing',spacing)
                call dialog%findChild('studioPatternCopies',copies)
                if(spacing%isNull().or.copies%isNull())error stop 'Missing pattern spacing or copies control'
            end if
            select case(data)
            case(mirror_copy)
                call reference%setCurrentIndex(4)
            case(circular_pattern)
                call reference%setCurrentIndex(3)
                call spacing%setCurrentIndex(2)
                call copies%setValue(3)
            case(linear_pattern)
                call reference%setCurrentIndex(reference%count()-1)
                call spacing%setCurrentIndex(1)
                call copies%setValue(2)
                call dialog%findChild('studioPatternDistance',distance)
                if(distance%isNull())error stop 'Missing pattern distance'
                call distance%setText('-2e-6')
            case default
                error stop 'Unknown pattern dialog fixture'
            end select
        end select
        call preview%click()
        if(dialog%isVisible())call dialog%close()
    end subroutine

    subroutine check_face_extrusion_dialog(ut,ti,parent,directory)
        use studio_project_file,only: reset_project_document
        use studio_construction_draft,only: construction_draft
        use, intrinsic :: iso_fortran_env,only: int64
        use studio_construction_dialog,only: create_studio_construction
        use studio_forcad,only: box_shape,rectangle_shape,extrude_operation,evaluate_patch,rk
        use studio_primitive_dialog,only: create_studio_primitive
        use studio_selection,only: selection_set_t,selection_target_t,selection_patch,selection_replace,pick_face
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: directory
        type(studio_document_t),target :: project
        type(selection_set_t) :: selection
        character(:),allocatable :: error
        type(qt_string),target :: picked
        type(construction_draft),allocatable :: draft
        integer(int64) :: before
        class(*),allocatable :: rectangle
        real(rk),allocatable :: corner(:),opposite(:)
        logical :: ready
        integer :: kind,id,original
        call reset_project_document(project,.false.)
        call set_document_project_directory(project,directory)
        call construct_studio_primitive(box_shape,'Picked box',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,2.0_rk,3.0_rk],kind,id,error,project%patches)
        if(len(error)>0)error stop error
        original=single_patch_count(3,project%patches)
        call selection%change(selection_target_t(selection_patch,id,3,item=6,feature=pick_face),selection_replace)
        picked%s=''
        call QTimer_singleShot(0,apply_face_extrusion,picked)
        kind=create_studio_construction(parent,extrude_operation,3,id,first_variant=3,document=project,selection=selection)
        call ut%test(ti)%check(name='Extrude uses the picked volume face directly in the native dialog',group='studio_widgets', &
            res=kind==3.and.index(picked%s,'Face 6')>0.and.single_patch_count(3,project%patches)==original+1,expected=.true.)
        ti=ti+1

        picked%s='preview'
        before=document_undo_stamp(project)
        call QTimer_singleShot(0,apply_face_extrusion,picked)
        kind=create_studio_construction(parent,extrude_operation,3,id,first_variant=3,document=project,selection=selection,preview=draft)
        ready=allocated(draft).and.kind==0.and.document_undo_stamp(project)==before
        if(ready)ready=draft%ready.and.size(draft%patches)==1.and.size(draft%outlines)==1
        call ut%test(ti)%check(name='Preview a selected face in the native dialog without committing',group='studio_widgets', &
            res=ready,expected=.true.)
        ti=ti+1
        call selection%change(selection_target_t(selection_patch,id,3,item=2,feature=pick_face),selection_replace)
        call QTimer_singleShot(0,apply_selected_placement,picked)
        kind=create_studio_primitive(parent,rectangle_shape,catalog=project%patches,selection=selection)
        ready=kind==2
        if(ready)then
            call copy_single_patch_geometry(kind,active_patch_id(kind,catalog=project%patches),rectangle,project%patches)
            corner=evaluate_patch(rectangle,[0.0_rk,0.0_rk,0.0_rk],[0,0,0])
            opposite=evaluate_patch(rectangle,[1.0_rk,1.0_rk,0.0_rk],[0,0,0])
            ready=maxval(abs(corner-[1.0_rk,1.0_rk,1.5_rk]))<1.0e-12_rk.and.abs(opposite(1)-1.0_rk)<1.0e-12_rk
        end if
        call ut%test(ti)%check(name='Create rectangle on picked volume face in native dialog',group='studio_widgets', &
            res=ready,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_tilted_mesh_cut(ut,ti,parent,directory)
        use forcad,only: coordinate_frame,make_coordinate_frame,rk,nurbs_volume
        use studio_project_file,only: reset_project_document
        use studio_forcad,only: box_shape
        use studio_create_patch,only: create_studio_patch
        use studio_mesh_operations,only: read_document_mesh_source,generate_document_mesh,mesh_source_t,mesh_publication_t
        use studio_viewport_camera,only: look_normal_to_frame,live_viewport_point,set_grid_plane,orbit_live_viewport
        use studio_viewport_scene,only: pick_scene_patch
        use studio_scene,only: studio_scene_set_visible
        use studio_viewport_mesh,only: pick_mesh_cell
        use studio_units,only: unitless
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: directory
        type(studio_t),target :: state
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: published
        type(coordinate_frame) :: f
        class(*),allocatable :: geom
        character(:),allocatable :: error
        real(rk) :: x,y,point(3)
        integer :: kind,id,copy,mesh,part,cell,face
        logical :: ok
        type(qt_string),target :: input
        call reset_project_document(state%document,.false.)
        call set_document_project_directory(state%document,directory)
        call make_coordinate_frame([3.0_rk,4.0_rk,5.0_rk],[1.0_rk,0.0_rk,1.0_rk],[-1.0_rk,0.0_rk,1.0_rk],f,ok)
        ok=state%document%frames%append('Fixture',f)
        if(.not.ok)error stop 'Tilted fixture frame'
        call construct_studio_primitive(box_shape,'Fixture',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,2.0_rk,2.0_rk],kind,id,error,state%document%patches,frame=f)
        if(len(error)>0)error stop error
        input%s='copy'
        call QTimer_singleShot(0,apply_frame_copy,input)
        kind=create_studio_patch(parent,3,unitless,unitless,state%document%patches,f,'Fixture')
        copy=active_patch_id(3,state%document%patches)
        call copy_single_patch_geometry(3,copy,geom,state%document%patches)
        ok=.false.
        select type(geom)
        type is(nurbs_volume)
            point=f%point_to_local(geom%cmp_Xg([0.0_rk,0.0_rk,0.0_rk]))
            ok=kind==3.and.copy/=id.and.norm2(point-[0,0,3])<1.0e-9_rk
        end select
        call ut%test(ti)%check(name='Copy patch dialog displaces along local Z',group='studio_widgets',res=ok,expected=.true.)
        ti=ti+1

        source=read_document_mesh_source(state%document,3,id,0,0)
        call generate_document_mesh(state%document,source,[2,2,2],.false.,0,.false.,published,error)
        if(len(error)>0)error stop error
        state%surface%QtfWidget=QtfWidget()
        call state%surface%resize(800,600)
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
        call state%surface%delete()
    end subroutine check_tilted_mesh_cut

    subroutine check_multipatch_sections(ut,ti,directory)
        use forcad,only: coordinate_frame,make_coordinate_frame,rk
        use studio_forcad,only: box_shape
        use studio_multipatch,only: multipatch_draft,multipatch_join
        use studio_multipatch_collection,only: save_multipatch
        use studio_mesh_operations,only: read_document_mesh_source,generate_document_mesh,mesh_source_t,mesh_publication_t
        use studio_viewport_camera,only: set_viewport_orientation,set_camera_reference,frame_workspace_scene,live_viewport_point,set_grid_plane
        use studio_viewport_mesh,only: pick_mesh_cell,mesh_section_position
        use studio_viewport_selection,only: collect_viewport_region
        use studio_selection,only: selection_target_t,selection_patch,pick_face,selection_replace
        use studio_mcp_view,only: set_mesh_view
        use studio_units,only: unit_cm
        use, intrinsic :: iso_fortran_env,only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: s
        type(coordinate_frame) :: f,plane
        type(multipatch_draft) :: group
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: mesh
        type(QJsonObject) :: result,camera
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
        call generate_document_mesh(s%document,source,[2,2,2],.true.,0,.false.,mesh,error)
        if(len(error)>0)error stop error
        s%mesh_only=.true.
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

    subroutine apply_frame_copy(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QDoubleSpinBox) :: offset
        type(QPushButton) :: apply
        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioCreatePatchOffsetZ',offset)
        call dialog%findChild('studioCreatePatchApply',apply)
        if(present(data).and..not.offset%isNull().and..not.apply%isNull())then
            call offset%setValue(3.0_c_double)
            call apply%click()
        end if
        if(dialog%isVisible())call dialog%close()
    end subroutine apply_frame_copy

    subroutine check_frame_dialog(ut,ti,parent,directory)
        use studio_frame_dialog,only: define_frame,choose_frame
        use studio_selection,only: selection_set_t
        use studio_project_file,only: reset_project_document
        use studio_units,only: unitless
        use forcad,only: coordinate_frame,rk
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: directory
        type(studio_document_t) :: project
        type(selection_set_t) :: selection
        type(coordinate_frame) :: f
        type(qt_string),target :: choice
        logical :: changed
        integer :: index
        call reset_project_document(project,.false.)
        call set_document_project_directory(project,directory)
        call selection%clear()
        choice%s='create'
        call QTimer_singleShot(0,apply_frame_dialog,choice)
        call define_frame(parent,project,selection,unitless,changed)
        f=project%frames%current()
        call ut%test(ti)%check(name='Native coordinate frame editor creates tilted axes at the entered origin',group='studio_widgets', &
            res=changed.and.project%frames%index_of('Flange')==1.and.abs(f%origin(1)-3.0_rk)<epsilon(1.0_rk) &
            .and.abs(f%axes(1,3)+sqrt(0.5_rk))<64*epsilon(1.0_rk),expected=.true.)
        ti=ti+1
        choice%s='choose'
        call QTimer_singleShot(0,apply_frame_dialog,choice)
        call choose_frame(parent,project%frames,index)
        call ut%test(ti)%check(name='Native frame selector offers World',group='studio_widgets',res=index,expected=0)
        ti=ti+1
    end subroutine check_frame_dialog

    subroutine apply_frame_dialog(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QComboBox) :: options
        type(QPushButton) :: apply
        type(QLineEdit) :: field
        dialog=QApplication_activeModalWidget()
        select type(data)
        type is(qt_string)
            if(data%s=='create')then
                call dialog%findChild('studioFrameName',field)
                if(.not.field%isNull())call field%setText('Flange')
                call dialog%findChild('studioFrameRow1X',field)
                if(.not.field%isNull())call field%setText('3')
                call dialog%findChild('studioFrameRow3X',field)
                if(.not.field%isNull())call field%setText('-1')
            else
                call dialog%findChild('studioFrameChoice',options)
                if(.not.options%isNull())call options%setCurrentIndex(0)
            end if
            call dialog%findChild('studioFrameApply',apply)
            if(.not.apply%isNull())call apply%click()
        end select
        if(dialog%isVisible())call dialog%close()
    end subroutine apply_frame_dialog

    subroutine apply_selected_placement(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QComboBox) :: plane
        type(QPushButton) :: apply
        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioPrimitivePlacement',plane)
        call dialog%findChild('studioPrimitiveApply',apply)
        if(present(data).and..not.plane%isNull().and..not.apply%isNull())then
            call plane%setCurrentIndex(3)
            call apply%click()
        end if
        if(dialog%isVisible())call dialog%close()
    end subroutine

    subroutine apply_face_extrusion(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QComboBox) :: source
        type(QPushButton) :: apply
        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioConstructionSource',source)
        call dialog%findChild('studioConstructionApply',apply)
        select type(data)
        type is(qt_string)
            if(data%s=='preview')call dialog%findChild('studioConstructionPreview',apply)
            if(.not.source%isNull())data%s=source%currentText()
        end select
        if(.not.apply%isNull())call apply%click()
        if(dialog%isVisible())call dialog%close()
    end subroutine

    subroutine check_section_directions(ut,ti,parent,directory)
        use studio_project_file,only: reset_project_document
        use studio_construction_dialog,only: create_studio_construction
        use studio_forcad,only: line_shape,point_shape,revolve_operation,loft_operation,sweep_operation,evaluate_patch,rk
        use studio_selection,only: selection_set_t,selection_target_t,selection_patch,selection_replace,selection_add
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: directory
        type(studio_document_t),target :: project
        type(selection_set_t) :: selection
        type(qt_string),target :: choice
        character(:),allocatable :: error
        class(*),allocatable :: result
        real(rk),allocatable :: xyz(:)
        real(rk),parameter :: origin(3)=0.0_rk
        integer :: kind,source,other,id
        logical :: ready

        call reset_project_document(project,.false.)
        call set_document_project_directory(project,directory)
        call construct_studio_primitive(line_shape,'First section',[0.0_rk,1.0_rk,0.0_rk],[1.0_rk,1.0_rk,0.0_rk],kind,source,error,project%patches)
        if(len(error)>0)error stop error
        call selection%change(selection_target_t(selection_patch,source,1),selection_replace)
        call construct_studio_primitive(point_shape,'Axis start',origin,origin,kind,id,error,project%patches)
        if(len(error)>0)error stop error
        call selection%change(selection_target_t(selection_patch,id,1),selection_add)
        call construct_studio_primitive(point_shape,'Axis end',[1.0_rk,0.0_rk,0.0_rk],origin,kind,id,error,project%patches)
        if(len(error)>0)error stop error
        call selection%change(selection_target_t(selection_patch,id,1),selection_add)
        choice%s='axis'
        call QTimer_singleShot(0,apply_section_direction,choice)
        kind=create_studio_construction(parent,revolve_operation,1,id,first_variant=3,document=project,selection=selection)
        ready=kind==2.and.index(choice%s,'Two points')>0
        if(ready)then
            call copy_single_patch_geometry(2,single_patch_count(2,project%patches),result,project%patches)
            xyz=evaluate_patch(result,[0.0_rk,1.0_rk,0.0_rk],[0,0,0])
            ready=norm2(xyz-[0.0_rk,0.0_rk,1.0_rk])<1.0e-10_rk
        end if
        call ut%test(ti)%check(name='Revolve uses a two-point axis selected in the native dialog',group='studio_widgets',res=ready,expected=.true.)
        ti=ti+1

        call construct_studio_primitive(line_shape,'Second section',[1.0_rk,2.0_rk,0.0_rk],[0.0_rk,2.0_rk,0.0_rk],kind,other,error,project%patches)
        if(len(error)>0)error stop error
        call selection%change(selection_target_t(selection_patch,source,1),selection_replace)
        call selection%change(selection_target_t(selection_patch,other,1),selection_add)
        choice%s='loft'
        call QTimer_singleShot(0,apply_section_direction,choice)
        kind=create_studio_construction(parent,loft_operation,1,other,first_variant=3,document=project,selection=selection)
        ready=kind==2.and.choice%s=='Reverse'
        if(ready)then
            call copy_single_patch_geometry(2,single_patch_count(2,project%patches),result,project%patches)
            xyz=evaluate_patch(result,[0.0_rk,3.5_rk,0.0_rk],[0,0,0])
            ready=norm2(xyz-[0.0_rk,2.0_rk,0.0_rk])<1.0e-10_rk
        end if
        call ut%test(ti)%check(name='Native loft respects section reversal and custom parameters',group='studio_widgets',res=ready,expected=.true.)
        ti=ti+1
        choice%s='sweep'
        call QTimer_singleShot(0,inspect_sweep_modes,choice)
        kind=create_studio_construction(parent,sweep_operation,1,source,first_variant=3,document=project,selection=selection)
        call ut%test(ti)%check(name='Native sweep presents controls for the selected orientation',group='studio_widgets', &
            res=kind==0.and.choice%s=='ok',expected=.true.)
        ti=ti+1
    end subroutine check_section_directions

    subroutine inspect_sweep_modes(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QComboBox) :: mode,picker
        type(QLineEdit) :: field
        logical :: ready
        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioConstructionSweepMode',mode)
        call dialog%findChild('studioConstructionAxisMode',picker)
        call dialog%findChild('studioConstructionFrameX',field)
        ready=.not.picker%isVisible().and.mode%currentIndex()==0
        call mode%setCurrentIndex(1)
        ready=ready.and..not.picker%isVisible().and..not.field%isVisible()
        call mode%setCurrentIndex(2)
        ready=ready.and.picker%isVisible().and.field%isVisible()
        call picker%setCurrentIndex(picker%count()-1)
        ready=ready.and..not.field%isVisible()
        select type(data)
        type is(qt_string)
            if(ready)data%s='ok'
        end select
        call dialog%close()
    end subroutine

    subroutine apply_section_direction(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QComboBox) :: options
        type(QTableWidget) :: sections
        type(QTableWidgetItem) :: cell
        type(QPushButton) :: apply
        dialog=QApplication_activeModalWidget()
        select type(data)
        type is(qt_string)
            if(data%s=='axis')then
                call dialog%findChild('studioConstructionAxisMode',options)
            else
                call dialog%findChild('studioConstructionSpacing',options)
                call options%setCurrentIndex(1)
                call dialog%findChild('studioConstructionSections',sections)
                cell=sections%item(1,1)
                call cell%setText('3.5')
                if(.not.sections%isNull())call sections%setCurrentCell(1,0)
                call dialog%findChild('studioConstructionOrientation',options)
            end if
            if(.not.options%isNull())then
                call options%setCurrentIndex(1)
                data%s=options%currentText()
                call dialog%findChild('studioConstructionApply',apply)
                if(.not.apply%isNull())call apply%click()
            end if
        end select
        if(dialog%isVisible())call dialog%close()
    end subroutine apply_section_direction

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
        use forcad,only: rk,coordinate_frame,make_coordinate_frame
        use, intrinsic :: iso_fortran_env,only: int64
        use studio_control_editor,only: edit_multipatch_controls
        use studio_multipatch,only: multipatch_draft,multipatch_join
        use studio_multipatch_collection,only: save_multipatch
        use studio_multipatch_controls,only: multipatch_controls_t,read_document_multipatch_controls,assembly_control_id
        use studio_forcad,only: box_shape
        use studio_units,only: unit_cm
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
        use studio_presentation_text,only: number_text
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
