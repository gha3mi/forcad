module test_studio_working_frames
    use test_studio_checks, only: check_result, require_result
    use forunittest, only: unit_tests
    use forcad_studio_labels, only: integer_text, number_text
    use forcad_render, only: camera_t => camera
    use forcad_core, only: rk
    use forcad_studio_core_primitives, only: box_shape
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit
    use forcad_studio_multipatch, only: multipatch_draft, multipatch_join
    use forcad_studio_patch_groups, only: save_multipatch
    implicit none(type, external)
    private
    character(*), parameter :: group = 'studio_working_frames'
    public :: verify_assistant_lattice_frames, check_control_drag_coordinates

contains

    subroutine verify_assistant_lattice_frames(ut, ti, state, path)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_core, only: frame_t => frame
        use qt, only: QJsonObject, QJsonArray
        use forcad_studio_state, only: studio_t
        use forcad_studio_units, only: unit_mm, unit_cm, unitless
        use forcad_studio_ui, only: invoke_command, select_multipatch_group
        use forcad_studio_commands, only: deform_command
        use forcad_studio_deform_edit, only: pin_geometry_control
        use forcad_studio_edit_history, only: document_undo_stamp
        use forcad_studio_patch, only: single_patch_controls
        use forcad_studio_viewport_deform, only: close_deformation_controls
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t), intent(inout), target :: state
        character(*), intent(in) :: path
        type(frame_t) :: fitted
        type(multipatch_draft) :: assembly
        type(single_patch_controls) :: controls
        type(QJsonObject) :: result, item
        type(QJsonArray) :: page
        integer :: i, id, other, g, rank, seam, lo, hi
        integer(int64) :: before
        real(rk), allocatable :: original(:, :), native_controls(:, :), native_handles(:, :)
        logical, allocatable :: native_pins(:)
        real(rk) :: expected_world(3)
        logical :: valid

        state%document%model_unit = unit_cm
        state%document%display_unit = unit_mm
        call fitted%define([11.0_rk, 23.0_rk, 37.0_rk], [1.0_rk, 0.0_rk, 0.0_rk], &
            [0.0_rk, 3.0_rk, 4.0_rk], valid)
        if (.not. require_result(ut, ti, group, 'Define tilted deformation frame', &
            valid)) return
        if (.not. require_result(ut, ti, group, 'Register tilted deformation frame', &
            state%document%frames%append('Tilted FFD', fitted))) return
        call construct_studio_primitive(box_shape, 'Tilted block', [0.0_rk, 0.0_rk, 0.0_rk], [4.0_rk, 2.0_rk, 3.0_rk], &
            rank, id, error, catalog = state%document%patches, frame = fitted)
        if (.not. require_result(ut, ti, group, 'Create tilted block', &
            len(error) == 0)) return
        call state%document%patches%split(rank, 1, 0.5_rk, other, error, patch_id = id)
        if (.not. require_result(ut, ti, group, 'Split the block at its midpoint', &
            len(error) == 0)) return
        assembly%kind = rank
        assembly%members = [id, other]
        assembly%joins = [multipatch_join(patch_a = id, side_a = 2, patch_b = other, side_b = 1)]
        assembly%name = 'Tilted FFD assembly'
        g = 0
        call save_multipatch(state%document%multipatches, g, assembly, error, catalog = state%document%patches)
        if (.not. require_result(ut, ti, group, 'Save joined blocks', &
            len(error) == 0)) return
        call select_multipatch_group(state, g, reveal = .false.)
        before = document_undo_stamp(state%document)

        ! Compare the native editor with the Assistant on the same initial geometry.
        call invoke_command(state, deform_command)
        if (.not. require_result(ut, ti, group, 'Open native deformation controls', &
            allocated(state%deformation%draft))) return
        original = state%deformation%draft%original
        call pin_geometry_control(state%deformation%draft, 1, .true.)
        call state%deformation%mode%setCurrentIndex(1)
        call state%deformation%field(4)%setText('0')
        call check_result(ut, ti, group, 'Invalid weight preserves Undo and reports Core cause', &
            state%diagnostic%cause%get_code() == 1003 .and. before == document_undo_stamp(state%document))
        call state%deformation%field(4)%setText(number_text(state%deformation%displayed(4)))
        call check_result(ut, ti, group, 'Valid retry clears the previous diagnostic', &
            state%diagnostic%cause%ok)
        call state%deformation%field(3)%setText(number_text(state%deformation%displayed(3)+5.0_rk))
        native_controls = state%deformation%draft%mapped
        native_pins = state%deformation%draft%pinned
        native_handles = state%deformation%draft%lattice%volume%control_points()
        expected_world = fitted%origin+0.5_rk*fitted%axes(:, 3)
        call check_result(ut, ti, group, 'Native handle moves 5 mm along local Z', &
            norm2(native_handles(1, :)-expected_world) <= 1.0e-10_rk)
        seam = state%deformation%draft%members(2)%first
        call check_result(ut, ti, group, 'Joined corner moves 5 mm along local Z', &
            norm2(native_controls(2, :)-original(2, :)-0.5_rk*fitted%axes(:, 3)) <= 1.0e-10_rk)
        call check_result(ut, ti, group, 'Moving the row preserves its seam', &
            norm2(native_controls(2, :)-native_controls(seam, :)) <= 1.0e-10_rk)
        call check_result(ut, ti, group, 'Pinned corner remains fixed', &
            all(native_controls(1, :) == original(1, :)))
        call close_deformation_controls(state)

        if (.not. check_studio_tool(ut, ti, 'Start lattice editing', state, 'deform_selection', '{"mode":"preview"}', &
            result)) return
        call result%delete()
        state%document%frames%active = 0
        if (.not. check_studio_tool(ut, ti, 'Offset a pinned lattice row', state, 'deform_selection', &
            '{"mode":"preview","frame":"lattice","unit":"mm","edits":['// &
            '{"op":"pin","patch_id":'//integer_text(id)//',"control":1},{"handle":1,"row":"u","offset":[0,0,5]}]}', &
                result)) return
        call check_result(ut, ti, group, 'Assistant uses lattice axes and converts cm to mm', &
            result%stringValue('frame') == 'lattice' .and. result%stringValue('lattice_frame') == 'Tilted FFD' .and. &
                result%stringValue('unit') == 'mm' .and. result%stringValue('model_unit') == 'cm')
        call check_result_xyz(ut, ti, 'Lattice edit', result, 'handle_position', expected_world)
        call check_result_xyz(ut, ti, 'Lattice edit', result, 'handle_position_in_frame', [0.0_rk, 0.0_rk, 5.0_rk])
        call result%delete()
        if (.not. require_result(ut, ti, group, 'Assistant provides the edited lattice', &
            allocated(state%deformation%draft))) return
        call check_result(ut, ti, group, 'Assistant and native mapped controls agree', &
            maxval(abs(state%deformation%draft%mapped-native_controls)) <= 1.0e-10_rk)
        call check_result(ut, ti, group, 'Assistant and native lattice rows agree', &
            maxval(abs(state%deformation%draft%lattice%volume%control_points()-native_handles)) <= 1.0e-10_rk)
        call check_result(ut, ti, group, 'Assistant and native pins agree', &
            .not. any(state%deformation%draft%pinned .neqv. native_pins))
        if (.not. check_studio_tool(ut, ti, 'Inspect pinned lattice controls', state, 'inspect_lattice', &
            '{"frame":"lattice","unit":"mm","control_limit":2}', result)) return
        page = result%arrayValue('geometry_controls')
        item = page%objectAt(0)
        call check_result(ut, ti, group, 'Pinned control belongs to the first patch', &
            item%boolValue('pinned') .and. item%intValue('patch_id') == id)
        call check_result_xyz(ut, ti, 'Pinned control', item, 'world_position', original(1, :))
        call item%delete()
        item = page%objectAt(1)
        call check_result_xyz(ut, ti, 'Moving control', item, 'position', 10.0_rk*fitted%point_to_local(native_controls(2, &
            :)))
        call check_result_xyz(ut, ti, 'Moving control', item, 'world_position', native_controls(2, :))
        call item%delete()
        call page%delete()
        call result%delete()

        if (.not. check_studio_tool(ut, ti, 'Inspect handle in named frame', state, 'inspect_lattice', &
            '{"frame":"Tilted FFD","unit":"mm","handle_limit":1,'// &
            '"edits":[{"handle":1,"position":[0,0,15]}]}', result)) return
        call check_first_handle(ut, ti, 'Named lattice', result, [0.0_rk, 0.0_rk, 15.0_rk], &
            fitted%origin+1.5_rk*fitted%axes(:, 3))
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Inspect handle with explicit axes', state, 'inspect_lattice', &
            '{"frame":{"origin":[1,2,3],"x_direction":[0,1,0],"z_direction":[1,0,0]},'// &
            '"unit":"mm","handle_limit":1,"edits":[{"handle":1,"position":[0,0,15]}]}', result)) return
        item = result%objectValue('frame')
        call check_result_xyz(ut, ti, 'Inline frame', item, 'origin', [1.0_rk, 2.0_rk, 3.0_rk])
        call item%delete()
        call check_first_handle(ut, ti, 'Inline lattice', result, [0.0_rk, 0.0_rk, 15.0_rk], [2.5_rk, 2.0_rk, 3.0_rk])
        call result%delete()
        state%document%frames%active = state%document%frames%index_of('Tilted FFD')
        if (.not. check_studio_tool(ut, ti, 'Inspect active frame offset', state, 'inspect_lattice', &
            '{"working_frame":true,"handle_limit":1,"edits":[{"handle":1,"offset":[0,0,1]}]}', result)) return
        call check_result(ut, ti, group, 'Assistant identifies the active lattice frame', &
            result%stringValue('frame') == 'Tilted FFD')
        call check_first_handle(ut, ti, 'Active lattice', result, [0.0_rk, 0.0_rk, 1.5_rk], expected_world+fitted%axes(:, 3))
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Inspect world offset', state, 'inspect_lattice', &
            '{"handle_limit":1,"edits":[{"handle":1,"offset":[0,0,1]}]}', result)) return
        call check_result(ut, ti, group, 'Omitting the frame uses world axes and model units', &
            result%stringValue('frame') == 'World' .and. result%stringValue('unit') == 'cm')
        call check_first_handle(ut, ti, 'World lattice', result, expected_world+[0.0_rk, 0.0_rk, 1.0_rk], &
            expected_world+[0.0_rk, 0.0_rk, 1.0_rk])
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Reject conflicting frame arguments', state, 'inspect_lattice', &
            '{"working_frame":true,"frame":"World"}', result, 'arguments.working_frame')) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Reject unknown frame', state, 'deform_selection', &
            '{"mode":"preview","frame":"Missing frame","edits":[{"handle":1,"offset":[0,0,2]}]}', &
            result, 'arguments.frame')) return
        call result%delete()
        call check_result(ut, ti, group, 'Lattice inspection leaves Undo unchanged', &
            document_undo_stamp(state%document) == before)
        if (.not. check_studio_tool(ut, ti, 'Commit joined deformation', state, 'deform_selection', '{"mode":"apply"}', &
            result)) return
        call check_result(ut, ti, group, 'Deformation updates the joined blocks', &
            result%boolValue('changed') .and. state%document%multipatches%groups(g)%validation%valid)
        call result%delete()
        do i = 1, 2
            call state%document%patches%read_controls(rank, controls, assembly%members(i))
            lo = merge(1, seam, i == 1)
            hi = lo+size(controls%weights)-1
            call check_result(ut, ti, group, 'Committed patch matches the native deformation '//integer_text(i), &
                maxval(abs(transpose(controls%points)-native_controls(lo:hi, :))) <= 1.0e-10_rk)
        end do
        call undo_document_edit(state%document, undone)
        call check_result(ut, ti, group, 'One Undo restores both joined blocks', &
            undone%changed .and. document_undo_stamp(state%document) == before)
        do i = 1, 2
            call state%document%patches%read_controls(rank, controls, assembly%members(i))
            lo = merge(1, seam, i == 1)
            hi = lo+size(controls%weights)-1
            call check_result(ut, ti, group, 'Undo restores original controls '//integer_text(i), &
                all(transpose(controls%points) == original(lo:hi, :)))
        end do
        call verify_control_coordinates(ut, ti, state, fitted, g, assembly, original)
        call verify_frame_measurements(ut, ti, state, fitted)
        call verify_grid_views(ut, ti, state, fitted, path)
        state%document%model_unit = unitless
        if (.not. check_studio_tool(ut, ti, 'Reject mm in a unitless model', state, 'inspect_lattice', '{"unit":"mm"}', &
            result, 'set the project model unit')) return
        call result%delete()
    end subroutine verify_assistant_lattice_frames

    subroutine verify_grid_views(ut, ti, state, frame, path)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_core, only: frame_t => frame
        use qt, only: QJsonObject, QApplication_processEvents
        use forcad_studio_state, only: studio_t
        use forcad_studio_viewport_camera, only: camera_projection, camera_keys, grid_plane_names, viewport_orientation
        use forcad_studio_ui, only: open_project_tab, activate_project_tab
        use forcad_studio_edit_history, only: document_undo_stamp
        character(:), allocatable :: error
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), intent(inout), target :: state
        type(frame_t), intent(in) :: frame
        character(*), intent(in) :: path
        type(frame_t) :: plane, twisted, world
        type(QJsonObject) :: result, camera
        integer(int64) :: before
        real(rk) :: basis(3, 3), center(3), domain(5)
        integer :: i, tab

        before = document_undo_stamp(state%document)
        center = state%document%scene%center
        domain = [state%domain_yaw, state%domain_pitch, state%domain_zoom, state%domain_pan_x, state%domain_pan_y]
        if (.not. check_studio_tool(ut, ti, 'Set camera zoom and pan', state, 'set_camera', &
            '{"zoom":2,"pan_x":12,"pan_y":-9}', result)) return
        call result%delete()
        call state%widgets%ribbon%camera_reference%setCurrentIndex(1)
        call check_result(ut, ti, group, 'Camera uses the selected working frame', &
            state%working_views)
        do i = 1, 3
            basis = camera_projection(state)
            if (.not. check_studio_tool(ut, ti, 'Change grid to '//trim(grid_plane_names(i)), state, 'set_workspace', &
                '{"grid_plane":"'//grid_plane_names(i)//'"}', result)) return
            call result%delete()
            call check_result(ut, ti, group, 'Ribbon reflects grid plane', &
                state%widgets%ribbon%grid_plane%currentIndex() == i-1)
            call check_result(ut, ti, group, 'Grid plane leaves the camera unchanged', &
                all(basis == camera_projection(state)))
            plane = frame%on_plane(i)
            if (.not. check_studio_tool(ut, ti, 'Align camera to grid '//trim(grid_plane_names(i)), state, 'set_camera', &
                '{"preset":"normal_to_grid"}', result)) return
            camera = result%objectValue('camera')
            call check_result_xyz(ut, ti, 'Grid '//trim(grid_plane_names(i)), camera, 'screen_right', plane%axes(:, 1))
            call check_result_xyz(ut, ti, 'Grid '//trim(grid_plane_names(i)), camera, 'screen_up', plane%axes(:, 2))
            call check_result_xyz(ut, ti, 'Grid '//trim(grid_plane_names(i)), camera, 'toward_camera', plane%axes(:, 3))
            call camera%delete()
            call result%delete()
        end do
        do i = 1, size(camera_keys)
            if (.not. check_studio_tool(ut, ti, 'Set world view '//trim(camera_keys(i)), state, 'set_camera', &
                '{"reference":"world","preset":"'//trim(camera_keys(i))//'"}', result)) return
            call result%delete()
            basis = matmul(camera_projection(state), transpose(frame%axes))
            if (.not. check_studio_tool(ut, ti, 'Set working view '//trim(camera_keys(i)), state, 'set_camera', &
                '{"reference":"working","preset":"'//trim(camera_keys(i))//'"}', result)) return
            call result%delete()
            call check_result(ut, ti, group, 'Working axes match camera orientation '//trim(camera_keys(i)), &
                viewport_orientation(state) == i .and. maxval(abs(camera_projection(state)-basis)) <= 1.0e-10_rk)
        end do
        call check_result(ut, ti, group, 'Camera changes preserve the parameter view', &
            all(domain == [state%domain_yaw, state%domain_pitch, state%domain_zoom, state%domain_pan_x, state%domain_pan_y]))
        call check_result(ut, ti, group, 'Grid changes preserve viewport framing', &
            all(center == state%document%scene%center) .and. state%zoom == 2 .and. state%pan_x == 12 .and. state%pan_y == -9)
        call state%widgets%ribbon%grid_plane%setCurrentIndex(1)
        call check_result(ut, ti, group, 'Native selector sets the grid plane', &
            state%grid_plane == 2)
        if (.not. check_studio_tool(ut, ti, 'Set working top view', state, 'set_camera', &
            '{"reference":"working","preset":"top"}', result)) return
        call result%delete()
        basis = camera_projection(state)
        if (.not. check_studio_tool(ut, ti, 'Reject conflicting camera angles', state, 'set_camera', &
            '{"reference":"world","pitch_degrees":10,"preset":"top"}', result, 'Numeric angles')) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Reject invalid grid plane', state, 'set_workspace', '{"grid_plane":"invalid"}', &
            result, 'grid_plane')) return
        call result%delete()
        call check_result(ut, ti, group, 'Invalid camera and grid settings leave view unchanged', &
            all(basis == camera_projection(state)) .and. state%working_views .and. state%grid_plane == 2)
        call check_result(ut, ti, group, 'Changing view leaves Undo unchanged', &
            document_undo_stamp(state%document) == before)

        twisted = frame
        twisted%axes(:, 1) = frame%axes(:, 2)
        twisted%axes(:, 2) = -frame%axes(:, 1)
        if (.not. require_result(ut, ti, group, 'Register rotated camera frame', &
            state%document%frames%append('Twisted view', twisted))) return
        call check_result(ut, ti, group, 'Switching frames preserves camera roll', &
            all(camera_projection(state) == basis) .and. viewport_orientation(state) == 0)
        if (.not. check_studio_tool(ut, ti, 'Set rotated top view', state, 'set_camera', '{"preset":"top"}', result)) return
        camera = result%objectValue('camera')
        call check_result_xyz(ut, ti, 'Twisted', camera, 'screen_right', twisted%axes(:, 1))
        call check_result_xyz(ut, ti, 'Twisted', camera, 'screen_up', twisted%axes(:, 2))
        call check_result_xyz(ut, ti, 'Twisted', camera, 'toward_camera', frame%axes(:, 3))
        call camera%delete()
        call result%delete()
        tab = state%project_tabs%active
        basis = camera_projection(state)
        if (.not. require_result(ut, ti, group, 'A project tab is active', &
            tab >= 1)) return
        if (.not. check_studio_tool(ut, ti, 'Show meshes and render', state, 'set_workspace', &
            '{"display":{"geometry":false,"meshes":true,"render":true}}', result)) return
        call result%delete()
        call QApplication_processEvents()
        call check_result(ut, ti, group, 'Pending layout preserves camera framing', &
            state%zoom == 2 .and. state%pan_x == 12 .and. state%pan_y == -9)
        call open_project_tab(state, path, error)
        if (.not. require_result(ut, ti, group, 'Open a separate project tab', &
            len(error) == 0)) return
        call check_result(ut, ti, group, 'New project starts in world view', &
            .not. state%working_views .and. state%grid_plane == 1)
        call check_result(ut, ti, group, 'New tab starts with geometry alone', &
            state%display%geometry .and. .not. state%display%meshes .and. .not. state%display%render)
        call activate_project_tab(state, tab)
        call check_result(ut, ti, group, 'Returning to the first tab restores orientation', &
            all(basis == camera_projection(state)) .and. state%grid_plane == 2 .and. state%working_views)
        call check_result(ut, ti, group, 'Returning to the first tab restores pan and zoom', &
            state%zoom == 2 .and. state%pan_x == 12 .and. state%pan_y == -9)
        call check_result(ut, ti, group, 'Returning to the first tab restores display switches', &
            .not. state%display%geometry .and. state%display%meshes .and. state%display%render)
        if (.not. check_studio_tool(ut, ti, 'Restore geometry view', state, 'set_workspace', &
            '{"display":{"geometry":true,"meshes":false,"render":false}}', result)) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Set world top view', state, 'set_camera', &
            '{"preset":"top","reference":"world"}', result)) return
        camera = result%objectValue('camera')
        call check_result_xyz(ut, ti, 'World top', camera, 'screen_right', world%axes(:, 1))
        call check_result_xyz(ut, ti, 'World top', camera, 'screen_up', world%axes(:, 2))
        call camera%delete()
        call result%delete()
        state%document%frames%active = state%document%frames%index_of('Tilted FFD')
    end subroutine verify_grid_views

    subroutine verify_frame_measurements(ut, ti, state, frame)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_core, only: frame_t => frame
        use qt, only: QJsonObject, QTimer_singleShot, qt_string
        use forcad_studio_state, only: studio_t
        use forcad_studio_ui, only: invoke_command
        use forcad_studio_commands, only: measure_geometry_command, toggle_panel_command_base
        use forcad_studio_ai_context, only: capture_assistant_selection
        use forcad_studio_edit_history, only: document_undo_stamp
        character(:), allocatable :: error
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), intent(inout), target :: state
        type(frame_t), intent(in) :: frame
        type(QJsonObject) :: result, probe, derivatives
        type(qt_string), target :: readout
        character(:), allocatable :: target, vertices, request, label, details
        character(*), parameter :: local = '"working_frame":true,"unit":"mm"'
        integer :: kind, id
        integer(int64) :: before
        logical :: changed

        call construct_studio_primitive(box_shape, 'Measurement fixture', [0, 0, 0]*1.0_rk, [4.0_rk, 2.0_rk, 0.5_rk], kind, &
            id, error, &
            catalog = state%document%patches, frame = frame)
        if (.not. require_result(ut, ti, group, 'Create a tilted volume for measurements', &
            len(error) == 0)) return
        call state%document%patches%commit_interval(kind, 1, 2.0_rk, 6.0_rk, changed, error, patch_id = id)
        if (.not. require_result(ut, ti, group, 'Set a non-unit parameter interval', &
            len(error) == 0)) return
        target = '"kind":"volume","id":'//integer_text(id)
        vertices = '"vertices":[{'//target//',"vertex":1},{'//target//',"vertex":5}]'
        before = document_undo_stamp(state%document)
        if (.not. check_studio_tool(ut, ti, 'Measure tilted displacement', state, 'measure', '{'//local//','//vertices//'}', &
            result)) return
        call check_result(ut, ti, group, 'Tilted vertices are 5 mm apart', &
            abs(result%doubleValue('value')-5) <= 1.0e-9_rk)
        call check_result_xyz(ut, ti, 'Tilted measurement', result, 'displacement', [0, 0, 5]*1.0_rk)
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Measure world displacement', state, 'measure', '{"unit":"mm",'//vertices//'}', &
            result)) return
        call check_result_xyz(ut, ti, 'World measurement', result, 'displacement', 5*frame%axes(:, 3))
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Measure volume in millimetres', state, 'measure', '{'//local//','//target//'}', &
            result)) return
        call check_result(ut, ti, group, 'Tilted volume is 4000 cubic millimetres', &
            abs(result%doubleValue('value')-4000) <= 1.0e-7_rk .and. result%stringValue('unit') == 'mm³')
        call result%delete()
        request = '{'//local//','//target//',"point":[10,10,2]'
        if (.not. check_studio_tool(ut, ti, 'Find closest boundary', state, 'closest_point', request//'}', result)) return
        call check_result(ut, ti, group, 'Closest exterior is 2 mm away on face 5', &
            result%intValue('face') == 5 .and. abs(result%doubleValue('distance')-2) <= 1.0e-8_rk)
        call check_result_xyz(ut, ti, 'Boundary', result, 'displacement', [0, 0, -2]*1.0_rk)
        call check_result_xyz(ut, ti, 'Boundary', result, 'parameters', [3.0_rk, 0.5_rk, 0.0_rk])
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Find closest interior point', state, 'closest_point', request// &
            ',"search":"include_interior"}', result)) return
        call check_result(ut, ti, group, 'Interior search gives zero residual and no face', &
            .not. result%contains('face') .and. result%doubleValue('distance') <= 1.0e-8_rk)
        call check_result_xyz(ut, ti, 'Interior', result, 'position', [10, 10, 2]*1.0_rk)
        call check_result_xyz(ut, ti, 'Interior', result, 'parameters', [3.0_rk, 0.5_rk, 0.4_rk])
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Find closest point on face 6', state, 'closest_point', request//',"face":6}', &
            result)) return
        call check_result_xyz(ut, ti, 'Face 6', result, 'displacement', [0, 0, 3]*1.0_rk)
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Reject face restriction for interior search', state, 'closest_point', request// &
            ',"face":6,"search":"include_interior"}', result, 'exterior')) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Select vertices in reverse order', state, 'set_selection', '{"items":[{'// &
            target//',"feature":"vertex","index":5},{'// &
            target//',"feature":"vertex","index":1}]}', result)) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Measure selected vertices', state, 'measure', '{'//local//'}', result)) return
        call check_result_xyz(ut, ti, 'Reverse measurement', result, 'displacement', [0, 0, -5]*1.0_rk)
        call result%delete()
        if (.not. require_result(ut, ti, group, 'Selecting two vertices enables Measure', &
            state%widgets%ribbon%measure_action%isEnabled())) return
        readout%s = 'vertices'
        call QTimer_singleShot(0, inspect_measure_query, readout)
        call invoke_command(state, measure_geometry_command)
        call check_result(ut, ti, group, 'Native measurement shows 5 mm', &
            index(readout%s, 'Distance   5') /= 0)
        if (.not. check_studio_tool(ut, ti, 'Select volume for projection', state, 'set_selection', '{"items":[{'//target// &
            '}]}', result)) return
        call result%delete()
        readout%s = 'projection'
        call QTimer_singleShot(0, inspect_measure_query, readout)
        call invoke_command(state, measure_geometry_command)
        call check_result(ut, ti, group, 'Changing search mode clears the old projection', &
            readout%s /= 'stale')
        call check_result(ut, ti, group, 'Native query distinguishes exterior and interior', &
            readout%s == 'passed')
        if (.not. check_studio_tool(ut, ti, 'Probe tilted volume', state, 'set_probe', '{'//local// &
            ',"parameters":[3,0.5,0.4]}', result)) return
        probe = result%objectValue('probe')
        call check_result_xyz(ut, ti, 'Working probe', probe, 'position', [10, 10, 2]*1.0_rk)
        call check_result_xyz(ut, ti, 'Working probe', probe, 'parameters', [3.0_rk, 0.5_rk, 0.4_rk])
        derivatives = probe%objectValue('derivatives')
        call check_result_xyz(ut, ti, 'Working probe', derivatives, 'U', [10, 0, 0]*1.0_rk)
        call check_result_xyz(ut, ti, 'Working probe', derivatives, 'W', [0, 0, 5]*1.0_rk)
        call derivatives%delete()
        call probe%delete()
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Inspect world probe', state, 'inspect', '{"scope":"probe"}', result)) return
        probe = result%objectValue('probe')
        call check_result_xyz(ut, ti, 'World probe', probe, 'position', frame%point_to_world([1.0_rk, 1.0_rk, 0.2_rk]))
        derivatives = probe%objectValue('derivatives')
        call check_result_xyz(ut, ti, 'World probe', derivatives, 'W', 0.5_rk*frame%axes(:, 3))
        call derivatives%delete()
        call probe%delete()
        call result%delete()
        call state%window%show()
        if (.not. state%panels(5)%isVisible()) call invoke_command(state, toggle_panel_command_base+5)
        call capture_assistant_selection(state, label, details)
        call check_result(ut, ti, group, 'Probe attachment reports working and world coordinates', &
            index(details, 'Probe U=') /= 0 .and. index(details, 'World XYZ') /= 0 .and. index(details, 'Tilted FFD (') /= 0)
        call check_result(ut, ti, group, 'Measurements and probes leave Undo unchanged', &
            document_undo_stamp(state%document) == before)
        if (.not. check_studio_tool(ut, ti, 'Inspect probe in world frame', state, 'set_working_frame', '{"name":"World"}', &
            result)) return
        call result%delete()
        call check_result(ut, ti, group, 'Inspector reports world coordinates', &
            index(state%inspector%probe_frame%text(), 'World') /= 0)
        call check_result(ut, ti, group, 'Switching frames preserves the probe location', &
            norm2(state%live_probe%point-frame%point_to_world([1.0_rk, 1.0_rk, 0.2_rk])) <= 1.0e-9_rk)
        if (.not. check_studio_tool(ut, ti, 'Restore working frame', state, 'set_working_frame', '{"name":"Tilted FFD"}', &
            result)) return
        call result%delete()
        call check_result(ut, ti, group, 'Inspector identifies the tilted frame', &
            index(state%inspector%probe_frame%text(), 'Tilted FFD') /= 0)

    end subroutine verify_frame_measurements

    subroutine inspect_measure_query(data)
        use qt, only: QApplication_activeModalWidget, QWidget, QLabel, QLineEdit, QComboBox, QPushButton, qt_string
        class(*), intent(inout), optional :: data
        type(QWidget) :: dialog
        type(QLabel) :: result
        type(QLineEdit) :: field
        type(QPushButton) :: search
        type(QComboBox) :: mode
        character(*), parameter :: axes = 'XYZ'
        character(2), parameter :: xyz(3) = ['10', '10', '2 ']
        integer :: i
        logical :: exterior
        dialog = QApplication_activeModalWidget()
        select type(request => data)
        type is(qt_string)
            if (request%s == 'vertices') then
                call dialog%findChild('studioVertexDistance', result)
                if (.not. result%isNull()) request%s = result%text()
            else
                call dialog%findChild('studioProjectionMode', mode)
                call dialog%findChild('studioFindClosest', search)
                call dialog%findChild('studioClosestResult', result)
                do i = 1, 3
                    call dialog%findChild('studioQuery'//axes(i:i), field)
                    call field%setText(trim(xyz(i)))
                end do
                call search%click()
                exterior = index(result%text(), 'Face 5') > 0 .and. index(result%text(), 'Distance   2') > 0
                call mode%setCurrentIndex(1)
                if (len(result%text()) /= 0) request%s = 'stale'
                call search%click()
                if (request%s /= 'stale' .and. exterior .and. index(result%text(), 'Closest XYZ') > 0 .and. &
                    index(result%text(), 'Face') == 0) request%s = 'passed'
            end if
        end select
        call dialog%close()
    end subroutine inspect_measure_query

    subroutine verify_control_coordinates(ut, ti, state, frame, assembly_id, assembly, original)
        use forcad_core, only: frame_t => frame
        use qt, only: QJsonObject, QJsonDocument, QJsonDocument_fromJson
        use forcad_studio_state, only: studio_t
        use forcad_studio_core_primitives, only: line_shape
        use forcad_studio_edit_history, only: document_undo_stamp
        use forcad_studio_patch, only: single_patch_controls
        use forcad_studio_multipatch_tools, only: multipatch_controls_t, read_document_multipatch_controls, &
            assembly_control_id
        use forcad_studio_mcp_controls, only: control_approval_summary
        use, intrinsic :: iso_fortran_env, only: int64
        character(:), allocatable :: error
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(document_undo_result_t) :: undone
        type(studio_t), intent(inout), target :: state
        type(frame_t), intent(in) :: frame
        integer, intent(in) :: assembly_id
        type(multipatch_draft), intent(in) :: assembly
        real(rk), intent(in) :: original(:, :)
        integer :: point, rank, line, i
        integer(int64) :: before
        real(rk) :: expected(3)
        type(multipatch_controls_t) :: shared
        type(single_patch_controls) :: controls
        type(QJsonDocument) :: json
        type(QJsonObject) :: result, item, args
        character(:), allocatable :: request, target, curve, volume, summary

        call construct_studio_primitive(line_shape, 'Snap source', [-1.0_rk, 0.0_rk, 0.0_rk], [-1.0_rk, 2.0_rk, 0.0_rk], &
            rank, line, error, catalog = state%document%patches, frame = frame)
        if (.not. require_result(ut, ti, group, 'Create snap source curve', &
            len(error) == 0)) return
        curve = '"target":{"kind":"curve","id":'//integer_text(line)//'}'
        volume = '"kind":"volume","id":'//integer_text(assembly%members(1))
        target = '"target":{"kind":"assembly","id":'//integer_text(assembly_id)//'}'
        call read_document_multipatch_controls(state%document, assembly_id, shared)
        point = assembly_control_id(shared, assembly%members(1), 2)
        if (.not. require_result(ut, ti, group, 'Seam control has a shared ID', &
            point >= 1)) return
        before = document_undo_stamp(state%document)
        request = '{"op":"control","working_frame":true,"unit":"mm",'//target//',"controls":[{"point":'// &
            integer_text(point)//',"offset":[0,0,5]}]}'
        expected = original(2, :)+0.5_rk*frame%axes(:, 3)
        if (.not. check_studio_tool(ut, ti, 'Evaluate shared control offset', state, 'preview_controls', request, &
            result)) return
        call check_result(ut, ti, group, 'Control edits use the tilted frame and millimetres', &
            result%stringValue('frame') == 'Tilted FFD' .and. result%stringValue('unit') == 'mm')
        call check_control_row(ut, ti, 'Shared offset', result, 'updates', 10.0_rk*frame%point_to_local(expected), expected)
        call result%delete()
        json = QJsonDocument_fromJson(request)
        args = json%object()
        call control_approval_summary(state, args, summary, error)
        call args%delete()
        call json%delete()
        if (.not. require_result(ut, ti, group, 'Read control approval summary', &
            len(error) == 0)) return
        call check_result(ut, ti, group, 'Approval reports frame, units and coordinates', &
            index(summary, 'Tilted FFD') /= 0 .and. index(summary, 'mm') /= 0 .and. index(summary, 'XYZ') /= 0)
        call check_result(ut, ti, group, 'Pending control edits leave the model unchanged', &
            document_undo_stamp(state%document) == before)
        if (.not. require_result(ut, ti, group, 'Activate world before approval', &
            state%document%activate_frame(0))) return
        call check_result(ut, ti, group, 'Frame change invalidates pending control approval', &
            document_undo_stamp(state%document) /= before)
        call undo_document_edit(state%document, undone)
        if (.not. require_result(ut, ti, group, 'Undo restores the working frame', &
            undone%changed .and. document_undo_stamp(state%document) == before)) return
        if (.not. check_studio_tool(ut, ti, 'Commit shared control offset', state, 'edit_patch', request, result)) return
        call check_result(ut, ti, group, 'Assistant updates shared control', &
            result%boolValue('changed'))
        call result%delete()
        do i = 1, 2
            call state%document%patches%read_controls(assembly%kind, controls, assembly%members(i))
            call check_result(ut, ti, group, 'Shared control position agrees on patch '//integer_text(i), &
                norm2(controls%points(:, merge(2, 1, i == 1))-expected) <= 1.0e-9_rk)
        end do
        if (.not. check_studio_tool(ut, ti, 'Inspect seam control', state, 'inspect_assembly', &
            '{"detail":"controls","id":'//integer_text(assembly_id)//',"control_offset":'// &
            integer_text(point-1)//',"control_limit":1,"frame":"Tilted FFD","unit":"mm"}', result)) return
        call check_control_row(ut, ti, 'Committed seam', result, 'controls', 10.0_rk*frame%point_to_local(expected), expected)
        call result%delete()
        call undo_document_edit(state%document, undone)
        call check_result(ut, ti, group, 'One Undo restores the shared control edit', &
            undone%changed .and. document_undo_stamp(state%document) == before)
        call state%document%patches%read_controls(assembly%kind, controls, assembly%members(2))
        call check_result(ut, ti, group, 'Undo restores both sides of the seam', &
            all(controls%points(:, 1) == original(2, :)))

        if (.not. check_studio_tool(ut, ti, 'Inspect snap source', state, 'inspect_patch', '{"kind":"curve","id":'// &
            integer_text(line)//',"detail":"controls",'// &
            '"frame":"Tilted FFD","unit":"mm","limit":1}', result)) return
        call check_control_row(ut, ti, 'Source control', result, 'controls', [-10.0_rk, 0.0_rk, 0.0_rk], &
            frame%point_to_world([-1.0_rk, 0.0_rk, 0.0_rk]))
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Find closest snap point', state, 'closest_point', '{'//volume// &
            ',"working_frame":true,"unit":"mm","point":[-5,6,7],"face":1}', result)) return
        expected = frame%point_to_world([0.0_rk, 0.6_rk, 0.7_rk])
        call check_result_xyz(ut, ti, 'Closest snap', result, 'position', [0.0_rk, 6.0_rk, 7.0_rk])
        call check_result_xyz(ut, ti, 'Closest snap', result, 'world_position', expected)
        call check_result(ut, ti, group, 'Closest distance is 5 mm', &
            abs(result%doubleValue('distance')-5.0_rk) <= 1.0e-8_rk)
        call result%delete()
        request = '{"op":"control",'//curve//',"point":1,"frame":"Tilted FFD","unit":"mm","position":[-5,6,7],"snap":{'// &
            volume//',"face":1}}'
        if (.not. check_studio_tool(ut, ti, 'Evaluate face snap', state, 'preview_controls', request, result)) return
        call check_control_row(ut, ti, 'Face snap', result, 'updates', [0.0_rk, 6.0_rk, 7.0_rk], expected)
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Commit face snap', state, 'edit_patch', request, result)) return
        call state%document%patches%read_controls(rank, controls, line)
        call check_result(ut, ti, group, 'Committed face snap matches proposed point', &
            norm2(controls%points(:, 1)-expected) <= 1.0e-9_rk)
        call result%delete()
        call undo_document_edit(state%document, undone)
        call check_result(ut, ti, group, 'A single Undo restores the control snap', &
            undone%changed .and. document_undo_stamp(state%document) == before)

        if (.not. check_studio_tool(ut, ti, 'Snap to tilted vertex', state, 'preview_controls', '{'//curve// &
            ',"point":1,"working_frame":true,"unit":"mm","snap":{'//volume//',"vertex":2}}', result)) return
        call check_control_row(ut, ti, 'Vertex snap', result, 'updates', [20.0_rk, 0.0_rk, 0.0_rk], original(2, :))
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Reject batch outside constraint', state, 'edit_patch', '{"op":"control",'// &
            curve//',"frame":"Tilted FFD","constraint":"xy","controls":['// &
            '{"point":1,"offset":[1,0,0]},{"point":2,"snap":{'//volume//',"vertex":8}}]}', result, &
                'outside the requested')) return
        call result%delete()
        call state%document%patches%read_controls(rank, controls, line)
        call check_result(ut, ti, group, 'Rejected snap leaves the entire batch unchanged', &
            all(controls%points(:, 1) == frame%point_to_world([-1.0_rk, 0.0_rk, 0.0_rk])))
        if (.not. check_studio_tool(ut, ti, 'Test XY grid snap', state, 'preview_controls', '{'//curve// &
            ',"working_frame":true,"unit":"mm","point":1,"position":[12,-7,4],"snap":{"grid_step":5}}', result)) return
        call check_control_row(ut, ti, 'XY grid', result, 'updates', [10.0_rk, -5.0_rk, 4.0_rk], &
            frame%point_to_world([1.0_rk, -0.5_rk, 0.4_rk]))
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Switch grid to XZ', state, 'set_workspace', '{"grid_plane":"XZ"}', &
            result)) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Test XZ grid snap', state, 'preview_controls', '{'//curve// &
            ',"working_frame":true,"unit":"mm","point":1,"position":[12,-7,4],"snap":{"grid_step":5}}', result)) return
        call check_control_row(ut, ti, 'XZ grid', result, 'updates', [10.0_rk, -7.0_rk, 5.0_rk], &
            frame%point_to_world([1.0_rk, -0.7_rk, 0.5_rk]))
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Restore XY grid', state, 'set_workspace', '{"grid_plane":"XY"}', result)) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Test Z-only grid snap', state, 'preview_controls', '{'//curve// &
            ',"working_frame":true,"constraint":"z","unit":"mm",'// &
            '"point":1,"offset":[0,0,4],"snap":{"grid_step":5}}', result)) return
        call check_control_row(ut, ti, 'Z constraint', result, 'updates', [-10.0_rk, 0.0_rk, 5.0_rk], &
            frame%point_to_world([-1.0_rk, 0.0_rk, 0.5_rk]))
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Request first control page', state, 'preview_controls', '{'//curve// &
            ',"point":1,"position":[1,2,3],"offset":0,"limit":1}', result)) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Enable constrained grid snap', state, 'set_workspace', &
            '{"snap":"grid","constraint":"xy","grid_step":0.5}', result)) return
        call result%delete()
        if (.not. check_studio_tool(ut, ti, 'Inspect constrained grid state', state, 'inspect_view', '{}', result)) return
        item = result%objectValue('workspace')
        call check_result(ut, ti, group, 'Workspace retains grid spacing and plane constraint', &
            item%stringValue('snap') == 'grid' .and. item%stringValue('constraint') == 'xy' .and. &
                item%doubleValue('grid_step') == 0.5_rk)
        call item%delete()
        call result%delete()
        call check_result(ut, ti, group, 'Inspection and rejected edits preserve Undo', &
            document_undo_stamp(state%document) == before)
    end subroutine verify_control_coordinates

    subroutine check_control_row(ut, ti, scenario, result, collection, local, world)
        use qt, only: QJsonObject, QJsonArray
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(QJsonObject), intent(in) :: result
        character(*), intent(in) :: scenario, collection
        real(rk), intent(in) :: local(3), world(3)
        type(QJsonArray) :: rows
        type(QJsonObject) :: item

        rows = result%arrayValue(collection)
        item = rows%objectAt(0)
        if (collection == 'updates') then
            call check_result_xyz(ut, ti, scenario, item, 'after_position', local)
            call check_result_xyz(ut, ti, scenario, item, 'after_world_position', world)
        else
            call check_result_xyz(ut, ti, scenario, item, 'position', local)
            call check_result_xyz(ut, ti, scenario, item, 'world_position', world)
        end if
        call item%delete()
        call rows%delete()
    end subroutine check_control_row

    logical function check_studio_tool(ut, ti, scenario, state, tool, request, result, expected_error) result(passed)
        use qt, only: QJsonDocument, QJsonDocument_fromJson, QJsonObject
        use forcad_studio_operations, only: execute_operation
        use forcad_studio_state, only: studio_t
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), intent(inout), target :: state
        character(*), intent(in) :: scenario, tool, request
        type(QJsonObject), intent(out) :: result
        character(*), optional, intent(in) :: expected_error
        type(QJsonDocument) :: json
        type(QJsonObject) :: args
        logical :: valid

        json = QJsonDocument_fromJson(request)
        args = json%object()
        call execute_operation(state, tool, args, result)
        call args%delete()
        call json%delete()

        valid = result%boolValue('ok')
        if (present(expected_error)) valid = .not. valid .and. index(result%stringValue('error'), expected_error) > 0
        passed = require_result(ut, ti, group, scenario, valid)
        if (.not. passed) call result%delete()
    end function check_studio_tool

    subroutine check_result_xyz(ut, ti, scenario, item, key, expected)
        use qt, only: QJsonObject
        use forcad_studio_mcp_arguments, only: vector_arg
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(QJsonObject), intent(in) :: item
        character(*), intent(in) :: scenario, key
        real(rk), intent(in) :: expected(3)
        real(rk) :: values(3)
        logical :: valid

        valid = vector_arg(item, key, values)
        if (valid) valid = norm2(values-expected) <= 1.0e-9_rk
        call check_result(ut, ti, group, scenario//' '//key, valid)
    end subroutine check_result_xyz

    subroutine check_first_handle(ut, ti, scenario, result, position, world)
        use qt, only: QJsonArray, QJsonObject
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(QJsonObject), intent(in) :: result
        character(*), intent(in) :: scenario
        real(rk), intent(in) :: position(3), world(3)
        type(QJsonArray) :: page
        type(QJsonObject) :: item

        page = result%arrayValue('handles')
        item = page%objectAt(0)
        call check_result_xyz(ut, ti, scenario, item, 'position', position)
        call check_result_xyz(ut, ti, scenario, item, 'world_position', world)
        call item%delete()
        call page%delete()
    end subroutine check_first_handle

    subroutine check_control_drag_coordinates(ut, ti, s, g, frame)
        use forcad_core, only: frame_t => frame
        use forcad_studio_state, only: studio_t
        use forcad_studio_ui, only: invoke_command, select_multipatch_group, apply_workspace_selection, &
            set_workspace_grid_spacing
        use forcad_studio_patch, only: single_patch_controls
        use forcad_studio_edit_history, only: document_undo_stamp
        use forcad_studio_canvas_input, only: finish_live_control_drag
        use forcad_studio_commands, only: control_drag_base, snap_grid_command, snap_vertex_command, snap_off_command, &
            snap_closest_command
        use forcad_studio_core_primitives, only: point_shape, line_shape
        use forcad_studio_multipatch_tools, only: assembly_control_id, read_document_multipatch_controls
        use forcad_studio_scene, only: refresh_studio_scene
        use forcad_studio_selection, only: selection_target_t, selection_control, selection_replace, selection_add
        use forcad_studio_viewport_camera, only: look_normal_to_frame, frame_workspace_scene, set_grid_plane, &
            set_viewport_orientation
        use forcad_studio_viewport_scene, only: update_live_control_drag
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti, g
        type(studio_t), intent(inout), target :: s
        type(frame_t), intent(in) :: frame
        type(multipatch_draft) :: assembly
        type(document_undo_result_t) :: undone
        type(single_patch_controls) :: controls
        type(camera_t) :: camera
        integer(int64) :: before
        real(rk), parameter :: tol = 1.0e-10_rk
        real(rk) :: origin(3), desired(3), start(3), finish(3), shift(3), proposed(3), ray(3), target(3), local(3)
        real(rk), allocatable :: prior(:, :)
        integer :: point, second, member, kind, id, i
        logical :: ok
        character(:), allocatable :: error

        assembly = s%document%multipatches%groups(g)%definition
        assembly%joins(1)%continuity = 1
        assembly%joins(1)%geometric = .true.
        assembly%joins(1)%reparameterization = [1.0_rk]
        call save_multipatch(s%document%multipatches, g, assembly, error, s%document%patches)
        if (.not. require_result(ut, ti, group, 'Save a G1 assembly for control dragging', &
            len(error) == 0)) return
        call select_multipatch_group(s, g, reveal = .false.)
        call read_document_multipatch_controls(s%document, g, s%shared_controls)
        s%layers(4) = .true.
        s%yaw = 0.0_rk
        s%pitch = 0.0_rk
        s%pan_x = 0.0_rk
        s%pan_y = 0.0_rk
        s%zoom = 1.0_rk
        call s%surface%resize(960, 720)
        call frame_workspace_scene(s)
        member = assembly%members(1)
        point = assembly_control_id(s%shared_controls, member, 2)
        second = assembly_control_id(s%shared_controls, member, 4)
        s%selected_shared_controls = [point, second]
        origin = s%shared_controls%points(:, point)
        prior = s%shared_controls%points
        shift = 0.5_rk*frame%axes(:, 3)
        before = document_undo_stamp(s%document)
        call invoke_command(s, control_drag_base+3)
        if (.not. require_result(ut, ti, group, 'Pick shared seam control', &
            start_drag(s, camera, origin, start, point, pick = .true.))) return
        s%document%frames%active = 0
        call drag_to(s, camera, finish, origin+shift)
        ok = norm2(s%control_preview-origin-shift) < tol .and. document_undo_stamp(s%document) == before
        ok = ok .and. s%control_dependency_source%attempted .and. allocated(s%control_dependency_preview%ids)
        if (.not. require_result(ut, ti, group, 'Live G1 drag provides dependent patch geometry', &
            allocated(s%control_dependency_source%grids))) return
        ok = ok .and. size(s%control_dependency_source%grids) >= 2
        call finish_live_control_drag(s, finish(1), finish(2), .false.)
        call read_document_multipatch_controls(s%document, g, s%shared_controls)
        ok = ok .and. norm2(s%shared_controls%points(:, point)-prior(:, point)-shift) < tol
        ok = ok .and. norm2(s%shared_controls%points(:, second)-prior(:, second)-shift) < tol
        ok = ok .and. s%document%multipatches%groups(g)%validation%valid .and. document_undo_stamp(s%document) /= before
        call undo_document_edit(s%document, undone)
        call read_document_multipatch_controls(s%document, g, s%shared_controls)
        ok = ok .and. undone%changed .and. document_undo_stamp(s%document) == before .and. &
            all(s%shared_controls%points == prior)
        call check_result(ut, ti, group, 'One Undo reverses a 5 mm local Z drag of shared G1 controls', &
            ok)

        s%document%frames%active = s%document%frames%index_of('Flange')
        call set_workspace_grid_spacing(s, 0.4_rk)
        call invoke_command(s, snap_grid_command)
        call invoke_command(s, control_drag_base+4)
        ok = s%widgets%snap_mode_actions(4)%isChecked() .and. s%widgets%control_drag_actions(4)%isChecked()
        do i = 1, 2
            s%zoom = real(i, rk)
            if (.not. require_result(ut, ti, group, 'Begin fixed grid drag '//integer_text(i), &
                start_drag(s, camera, origin, start, point))) return
            desired = origin+frame%vector_to_world([0.31_rk, 0.53_rk, 0.0_rk])
            call drag_to(s, camera, finish, desired)
            local = frame%point_to_local(s%control_preview)
            ok = ok .and. s%control_snapped .and. norm2(local-[3.2_rk, -1.6_rk, 3.0_rk]) < tol
        end do
        call check_result(ut, ti, group, 'Tilted grid preserves height at both zoom levels', &
            ok)

        call invoke_command(s, control_drag_base)
        call invoke_command(s, snap_off_command)
        if (.not. require_result(ut, ti, group, 'Begin free drag', &
            start_drag(s, camera, origin, start, point))) return
        finish = start+[23, -17, 0]
        call update_live_control_drag(s, finish(1), finish(2))
        proposed = frame%point_to_local(s%control_preview)
        call update_live_control_drag(s, finish(1), finish(2), temporary_snap = .true.)
        local = frame%point_to_local(s%control_preview)
        ok = s%control_snapped .and. abs(local(3)-proposed(3)) < tol .and. abs(local(3)-3.0_rk) > 1.0e-4_rk
        ok = ok .and. norm2(local(:2)-0.4_rk*anint(proposed(:2)/0.4_rk)) < tol
        call check_result(ut, ti, group, 'Free grid snaps preserve the proposed local height', &
            ok)

        call set_workspace_grid_spacing(s, 0.5_rk)
        ok = .true.
        do i = 2, 3
            call set_grid_plane(s, i)
            if (.not. require_result(ut, ti, group, 'Drag in secondary plane '//integer_text(i), &
                start_drag(s, camera, origin, start, point))) return
            finish = start+[23, -17, 0]
            call update_live_control_drag(s, finish(1), finish(2))
            proposed = frame%point_to_local(s%control_preview)
            call set_grid_plane(s, 1)
            call update_live_control_drag(s, finish(1), finish(2), temporary_snap = .true.)
            local = frame%point_to_local(s%control_preview)
            desired = 0.5_rk*anint(proposed/0.5_rk)
            desired(4-i) = proposed(4-i)
            ok = ok .and. s%control_snapped .and. norm2(local-desired) < tol
        end do
        call check_result(ut, ti, group, 'Free drag retains the XZ or YZ plane and 5 mm grid spacing', &
            ok)

        call invoke_command(s, control_drag_base+3)
        call look_normal_to_frame(s)
        if (.not. require_result(ut, ti, group, 'Begin end-on axis drag', &
            start_drag(s, camera, origin, start, point))) return
        call update_live_control_drag(s, start(1)+20, start(2)+7)
        ok = .not. s%control_drag%projection_visible .and. all(s%control_preview == origin)
        call set_viewport_orientation(s, 1)
        call check_result(ut, ti, group, 'End-on axis drag leaves the control in place', &
            ok)

        if (.not. require_result(ut, ti, group, 'Locate off-axis snap fixture', &
            start_drag(s, camera, origin, start, point))) return
        ray = camera%basis(3, :)
        target = origin+0.9_rk*frame%axes(:, 3)
        call construct_studio_primitive(point_shape, 'Off-axis corner', target+0.5_rk*ray, [0, 0, 0]*1.0_rk, &
            kind, id, error, s%document%patches)
        if (.not. require_result(ut, ti, group, 'Construct off-axis snap vertex', &
            len(error) == 0)) return
        call refresh_studio_scene(s%document%scene, s%document%patches)
        call invoke_command(s, snap_vertex_command)
        if (.not. require_result(ut, ti, group, 'Begin off-axis vertex snap', &
            start_drag(s, camera, origin, start, point))) return
        desired = target-0.01_rk*frame%axes(:, 3)
        call drag_to(s, camera, finish, desired)
        ok = .not. s%control_snapped .and. s%control_drag%snap_rejected .and. norm2(s%control_preview-desired) < tol
        call construct_studio_primitive(line_shape, 'Exact snap edge', target, target+frame%axes(:, 2), kind, id, error, &
            s%document%patches)
        if (.not. require_result(ut, ti, group, 'Construct exact snap edge', &
            len(error) == 0)) return
        call refresh_studio_scene(s%document%scene, s%document%patches)
        if (.not. require_result(ut, ti, group, 'Begin on-axis vertex snap', &
            start_drag(s, camera, origin, start, point))) return
        call drag_to(s, camera, finish, desired)
        ok = ok .and. s%control_snapped .and. norm2(s%control_preview-target) < tol
        call invoke_command(s, snap_closest_command)
        if (.not. require_result(ut, ti, group, 'Begin curve snap', &
            start_drag(s, camera, origin, start, point))) return
        call drag_to(s, camera, finish, desired)
        ok = ok .and. s%control_snapped .and. norm2(s%control_preview-target) < tol
        call invoke_command(s, snap_off_command)
        call update_live_control_drag(s, finish(1), finish(2), temporary_snap = .true.)
        call finish_live_control_drag(s, finish(1), finish(2), .false.)
        call read_document_multipatch_controls(s%document, g, s%shared_controls)
        ok = ok .and. norm2(s%shared_controls%points(:, point)-target) < tol
        call check_result(ut, ti, group, 'Axis snap rejects off-axis vertex and accepts curve point', &
            ok)

        call construct_studio_primitive(box_shape, 'Independent block', [0, 0, 0]*1.0_rk, [1, 1, 1]*1.0_rk, kind, id, error, &
            s%document%patches)
        if (.not. require_result(ut, ti, group, 'Create independent block for multi-control drag', &
            len(error) == 0)) return
        call refresh_studio_scene(s%document%scene, s%document%patches)
        call apply_workspace_selection(s, selection_target_t(selection_control, id, kind, item = 1), selection_replace)
        call apply_workspace_selection(s, selection_target_t(selection_control, id, kind, item = 2), selection_add)
        call invoke_command(s, snap_off_command)
        s%layers(4) = .true.
        call s%document%patches%read_controls(kind, controls, id)
        prior = controls%points
        origin = prior(:, 2)
        before = document_undo_stamp(s%document)
        if (.not. require_result(ut, ti, group, 'Begin drag before selection change', &
            start_drag(s, camera, origin, start, 2))) return
        call drag_to(s, camera, finish, origin+shift)
        s%selected_control = 1
        call finish_live_control_drag(s, finish(1), finish(2), .false.)
        ok = document_undo_stamp(s%document) == before
        if (.not. require_result(ut, ti, group, 'Pick independent control', &
            start_drag(s, camera, origin, start, 2, pick = .true.))) return
        call drag_to(s, camera, finish, origin+shift)
        call finish_live_control_drag(s, finish(1), finish(2), .false.)
        call s%document%patches%read_controls(kind, controls, id)
        ok = ok .and. norm2(controls%points(:, 1)-prior(:, 1)-shift) < tol .and. norm2(controls%points(:, 2)-prior(:, &
            2)-shift) < tol
        ok = ok .and. all(controls%points(:, 3:) == prior(:, 3:))
        call undo_document_edit(s%document, undone)
        ok = ok .and. undone%changed .and. document_undo_stamp(s%document) == before
        call check_result(ut, ti, group, 'Multiple controls on one patch share a displacement and Undo', &
            ok)

    end subroutine check_control_drag_coordinates

    logical function start_drag(s, camera, origin, start, anchor, pick) result(started)
        use forcad_studio_state, only: studio_t
        use forcad_studio_canvas_input, only: select_control_at_pointer
        use forcad_studio_selection, only: selection_replace
        use forcad_studio_viewport_camera, only: prepare_camera, frame_workspace_scene
        use forcad_studio_viewport_scene, only: begin_live_control_drag
        type(studio_t), intent(inout), target :: s
        type(camera_t), intent(out) :: camera
        real(rk), intent(in) :: origin(3)
        real(rk), intent(out) :: start(3)
        integer, intent(in) :: anchor
        logical, optional, intent(in) :: pick
        logical :: picking

        picking = .false.
        if (present(pick)) picking = pick
        if (picking) then
            s%zoom = 1.0_rk
            call frame_workspace_scene(s)
        end if
        started = prepare_camera(s, camera)
        if (.not. started) return
        start = camera%project(origin)
        if (picking) then
            started = select_control_at_pointer(s, start(1), start(2), selection_replace, drag = .true.)
            started = started .and. s%selected_control == anchor
        else
            started = begin_live_control_drag(s, start(1), start(2), anchor)
        end if
    end function start_drag

    subroutine drag_to(s, camera, finish, world)
        use forcad_studio_state, only: studio_t
        use forcad_studio_viewport_scene, only: update_live_control_drag
        type(studio_t), intent(inout), target :: s
        type(camera_t), intent(in) :: camera
        real(rk), intent(out) :: finish(3)
        real(rk), intent(in) :: world(3)

        finish = camera%project(world)
        call update_live_control_drag(s, finish(1), finish(2))
    end subroutine drag_to

end module test_studio_working_frames
