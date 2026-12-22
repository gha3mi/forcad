module forcad_test_studio_working_frames
    use studio_forcad, only: rk, box_shape
    use studio_construction, only: construct_studio_primitive
    use studio_single_patch, only: commit_single_patch_split
    use studio_edit_history, only: document_undo_result_t, undo_document_edit
    use studio_multipatch, only: multipatch_draft, multipatch_join
    use studio_multipatch_collection, only: save_multipatch
    implicit none(type,external)
    private
    public :: verify_assistant_lattice_frames, check_control_drag_coordinates

contains

    subroutine verify_assistant_lattice_frames(state,path)
        use, intrinsic :: iso_fortran_env,only: int64
        use forcad,only: coordinate_frame,make_coordinate_frame
        use qt,only: QJsonObject,QJsonArray
        use studio_state,only: studio_t
        use studio_units,only: unit_mm,unit_cm,unitless
        use studio_ui,only: invoke_command,select_multipatch_group
        use studio_commands,only: deform_command
        use studio_deformation_edit,only: pin_geometry_control
        use studio_edit_history,only: document_undo_stamp
        use studio_single_patch,only: single_patch_controls,read_single_patch_controls
        use studio_viewport_deformation,only: close_deformation_controls
        use studio_presentation_text,only: integer_text,number_text
        character(:),allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),intent(inout),target :: state
        character(*),intent(in) :: path
        type(coordinate_frame) :: fitted
        type(multipatch_draft) :: group
        type(single_patch_controls) :: controls
        type(QJsonObject) :: result,item
        type(QJsonArray) :: page
        integer :: i,id,other,g,rank,seam,lo,hi
        integer(int64) :: before
        real(rk),allocatable :: original(:,:),native_controls(:,:),native_handles(:,:)
        logical,allocatable :: native_pins(:)
        real(rk) :: expected_world(3)
        logical :: valid

        state%document%model_unit=unit_cm
        state%document%display_unit=unit_mm
        call make_coordinate_frame([11.0_rk,23.0_rk,37.0_rk],[1.0_rk,0.0_rk,0.0_rk], &
            [0.0_rk,3.0_rk,4.0_rk],fitted,valid)
        if(.not.valid)error stop 'Tilted FFD test frame'
        if(.not.state%document%frames%append('Tilted FFD',fitted))error stop 'Register tilted FFD frame'
        call construct_studio_primitive(box_shape,'Tilted block',[0.0_rk,0.0_rk,0.0_rk],[4.0_rk,2.0_rk,3.0_rk], &
            rank,id,error,catalog=state%document%patches,frame=fitted)
        if(len(error)>0)error stop error
        call commit_single_patch_split(rank,1,0.5_rk,other,error,catalog=state%document%patches,patch_id=id)
        if(len(error)>0)error stop error
        group%kind=rank
        group%members=[id,other]
        group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
        group%name='Tilted FFD assembly'
        g=0
        call save_multipatch(state%document%multipatches,g,group,error,catalog=state%document%patches)
        if(len(error)>0)error stop error
        call select_multipatch_group(state,g,reveal=.false.)
        before=document_undo_stamp(state%document)

        ! Enter the exact coordinate in the native viewport, then discard that preview.
        call invoke_command(state,deform_command)
        if(.not.allocated(state%deformation%draft))error stop 'Open native FFD editor'
        original=state%deformation%draft%original
        call pin_geometry_control(state%deformation%draft,1,.true.)
        call state%deformation%mode%setCurrentIndex(1)
        call state%deformation%field(4)%setText('0')
        if(state%diagnostic%cause%get_code()/=1003.or.before/=document_undo_stamp(state%document))then
            error stop 'Rejected handle weight needs its core cause and no Undo'
        end if
        call state%deformation%field(4)%setText(number_text(state%deformation%displayed(4)))
        if(.not.state%diagnostic%cause%ok)error stop 'Retry must clear the rejected handle weight'
        call state%deformation%field(3)%setText(number_text(state%deformation%displayed(3)+5.0_rk))
        native_controls=state%deformation%draft%mapped
        native_pins=state%deformation%draft%pinned
        native_handles=state%deformation%draft%lattice%volume%get_Xc()
        expected_world=fitted%origin+0.5_rk*fitted%axes(:,3)
        if(norm2(native_handles(1,:)-expected_world)>1.0e-10_rk)error stop 'Native +5 mm local Z handle'
        seam=state%deformation%draft%members(2)%first
        if(norm2(native_controls(2,:)-original(2,:)-0.5_rk*fitted%axes(:,3))>1.0e-10_rk)error stop 'Joined corner did not move along local Z'
        if(norm2(native_controls(2,:)-native_controls(seam,:))>1.0e-10_rk)error stop 'Native row opened seam'
        if(any(native_controls(1,:)/=original(1,:)))error stop 'Native pinned corner moved'
        call close_deformation_controls(state)

        call check_studio_tool(state,'deform_selection','{"mode":"preview"}',result)
        call result%delete()
        state%document%frames%active=0
        call check_studio_tool(state,'deform_selection','{"mode":"preview","frame":"lattice","unit":"mm","edits":['// &
            '{"op":"pin","patch_id":'//integer_text(id)//',"control":1},{"handle":1,"row":"u","offset":[0,0,5]}]}',result)
        if(result%stringValue('frame')/='lattice'.or.result%stringValue('lattice_frame')/='Tilted FFD'.or. &
            result%stringValue('unit')/='mm'.or.result%stringValue('model_unit')/='cm')error stop 'Wrong Assistant frame or units'
        call check_result_xyz(result,'handle_position',expected_world)
        call check_result_xyz(result,'handle_position_in_frame',[0.0_rk,0.0_rk,5.0_rk])
        call result%delete()
        if(maxval(abs(state%deformation%draft%mapped-native_controls))>1.0e-10_rk)error stop 'Assistant/native geometry mismatch'
        if(maxval(abs(state%deformation%draft%lattice%volume%get_Xc()-native_handles))>1.0e-10_rk)error stop 'Assistant/native row mismatch'
        if(any(state%deformation%draft%pinned.neqv.native_pins))error stop 'Assistant/native pin mismatch'
        call check_studio_tool(state,'inspect_lattice','{"frame":"lattice","unit":"mm","control_limit":2}',result)
        page=result%arrayValue('geometry_controls')
        item=page%objectAt(0)
        if(.not.item%boolValue('pinned').or.item%intValue('patch_id')/=id)error stop 'Missing pinned control'
        call check_result_xyz(item,'world_position',original(1,:))
        call item%delete()
        item=page%objectAt(1)
        call check_result_xyz(item,'position',10.0_rk*fitted%point_to_local(native_controls(2,:)))
        call check_result_xyz(item,'world_position',native_controls(2,:))
        call item%delete()
        call page%delete()
        call result%delete()

        call check_studio_tool(state,'inspect_lattice','{"frame":"Tilted FFD","unit":"mm","handle_limit":1,'// &
            '"edits":[{"handle":1,"position":[0,0,15]}]}',result)
        call check_first_handle(result,[0.0_rk,0.0_rk,15.0_rk],fitted%origin+1.5_rk*fitted%axes(:,3))
        call result%delete()
        call check_studio_tool(state,'inspect_lattice','{"frame":{"origin":[1,2,3],"x_direction":[0,1,0],"z_direction":[1,0,0]},'// &
            '"unit":"mm","handle_limit":1,"edits":[{"handle":1,"position":[0,0,15]}]}',result)
        item=result%objectValue('frame')
        call check_result_xyz(item,'origin',[1.0_rk,2.0_rk,3.0_rk])
        call item%delete()
        call check_first_handle(result,[0.0_rk,0.0_rk,15.0_rk],[2.5_rk,2.0_rk,3.0_rk])
        call result%delete()
        state%document%frames%active=state%document%frames%index_of('Tilted FFD')
        call check_studio_tool(state,'inspect_lattice','{"working_frame":true,"handle_limit":1,"edits":[{"handle":1,"offset":[0,0,1]}]}',result)
        if(result%stringValue('frame')/='Tilted FFD')error stop 'Missing active FFD coordinates'
        call check_first_handle(result,[0.0_rk,0.0_rk,1.5_rk],expected_world+fitted%axes(:,3))
        call result%delete()
        call check_studio_tool(state,'inspect_lattice','{"handle_limit":1,"edits":[{"handle":1,"offset":[0,0,1]}]}',result)
        if(result%stringValue('frame')/='World'.or.result%stringValue('unit')/='cm')error stop 'Legacy FFD defaults'
        call check_first_handle(result,expected_world+[0.0_rk,0.0_rk,1.0_rk],expected_world+[0.0_rk,0.0_rk,1.0_rk])
        call result%delete()
        call check_studio_tool(state,'inspect_lattice','{"working_frame":true,"frame":"World"}',result,'arguments.working_frame')
        call result%delete()
        call check_studio_tool(state,'deform_selection','{"mode":"preview","frame":"Missing frame","edits":[{"handle":1,"offset":[0,0,2]}]}', &
            result,'arguments.frame')
        call result%delete()
        if(document_undo_stamp(state%document)/=before)error stop 'FFD preview recorded a document edit'
        call check_studio_tool(state,'deform_selection','{"mode":"apply"}',result)
        if(.not.result%boolValue('changed').or..not.state%document%multipatches%groups(g)%validation%valid)error stop 'Apply FFD to assembly'
        call result%delete()
        do i=1,2
            call read_single_patch_controls(rank,controls,group%members(i),state%document%patches)
            lo=merge(1,seam,i==1)
            hi=lo+size(controls%weights)-1
            if(maxval(abs(transpose(controls%points)-native_controls(lo:hi,:)))>1.0e-10_rk)error stop 'Committed Assistant geometry mismatch'
        end do
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Assistant FFD did not undo both members together'
        do i=1,2
            call read_single_patch_controls(rank,controls,group%members(i),state%document%patches)
            lo=merge(1,seam,i==1)
            hi=lo+size(controls%weights)-1
            if(any(transpose(controls%points)/=original(lo:hi,:)))error stop 'FFD Undo failed to restore original controls'
        end do
        call verify_control_coordinates(state,fitted,g,group,original)
        call verify_frame_measurements(state,fitted)
        call verify_grid_views(state,fitted,path)
        state%document%model_unit=unitless
        call check_studio_tool(state,'inspect_lattice','{"unit":"mm"}',result,'set the project model unit')
        call result%delete()
    end subroutine

    subroutine verify_grid_views(state,frame,path)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad,only: coordinate_frame
        use qt,only: QJsonObject,QApplication_processEvents
        use studio_state,only: studio_t
        use studio_viewport_camera,only: camera_projection,camera_keys,grid_plane_names,viewport_orientation
        use studio_ui,only: open_project_tab,activate_project_tab
        use studio_edit_history,only: document_undo_stamp
        character(:),allocatable :: error
        type(studio_t),intent(inout),target :: state
        type(coordinate_frame),intent(in) :: frame
        character(*),intent(in) :: path
        type(coordinate_frame) :: plane,twisted,world
        type(QJsonObject) :: result,camera
        integer(int64) :: before
        real(rk) :: basis(3,3),center(3),domain(5)
        integer :: i,tab

        before=document_undo_stamp(state%document)
        center=state%document%scene%center
        domain=[state%domain_yaw,state%domain_pitch,state%domain_zoom,state%domain_pan_x,state%domain_pan_y]
        call check_studio_tool(state,'set_camera','{"zoom":2,"pan_x":12,"pan_y":-9}',result)
        call result%delete()
        call state%widgets%ribbon%camera_reference%setCurrentIndex(1)
        if(.not.state%working_views)error stop 'Working camera reference selector'
        do i=1,3
            basis=camera_projection(state)
            call check_studio_tool(state,'set_workspace','{"grid_plane":"'//grid_plane_names(i)//'"}',result)
            call result%delete()
            if(state%widgets%ribbon%grid_plane%currentIndex()/=i-1)error stop 'Grid selector out of sync'
            if(any(basis/=camera_projection(state)))error stop 'Grid change moved the camera'
            plane=frame%on_plane(i)
            call check_studio_tool(state,'set_camera','{"preset":"normal_to_grid"}',result)
            camera=result%objectValue('camera')
            call check_result_xyz(camera,'screen_right',plane%axes(:,1))
            call check_result_xyz(camera,'screen_up',plane%axes(:,2))
            call check_result_xyz(camera,'toward_camera',plane%axes(:,3))
            call camera%delete()
            call result%delete()
        end do
        do i=1,size(camera_keys)
            call check_studio_tool(state,'set_camera','{"reference":"world","preset":"'//trim(camera_keys(i))//'"}',result)
            call result%delete()
            basis=matmul(camera_projection(state),transpose(frame%axes))
            call check_studio_tool(state,'set_camera','{"reference":"working","preset":"'//trim(camera_keys(i))//'"}',result)
            call result%delete()
            if(viewport_orientation(state)/=i.or.maxval(abs(camera_projection(state)-basis))>1.0e-10_rk)error stop 'Working preset axes'
        end do
        if(any(domain/=[state%domain_yaw,state%domain_pitch,state%domain_zoom,state%domain_pan_x,state%domain_pan_y]))error stop 'Camera modified parameter view'
        if(any(center/=state%document%scene%center).or.state%zoom/=2.or.state%pan_x/=12.or.state%pan_y/=-9)error stop 'Grid view lost framing'
        call state%widgets%ribbon%grid_plane%setCurrentIndex(1)
        if(state%grid_plane/=2)error stop 'Native grid plane selector'
        call check_studio_tool(state,'set_camera','{"reference":"working","preset":"top"}',result)
        call result%delete()
        basis=camera_projection(state)
        call check_studio_tool(state,'set_camera','{"reference":"world","pitch_degrees":10,"preset":"top"}',result,'Numeric angles')
        call result%delete()
        call check_studio_tool(state,'set_workspace','{"grid_plane":"invalid"}',result,'grid_plane')
        call result%delete()
        if(any(basis/=camera_projection(state)).or..not.state%working_views.or.state%grid_plane/=2)error stop 'Invalid camera arguments changed the view'
        if(document_undo_stamp(state%document)/=before)error stop 'View controls changed Undo history'

        twisted=frame
        twisted%axes(:,1)=frame%axes(:,2)
        twisted%axes(:,2)=-frame%axes(:,1)
        if(.not.state%document%frames%append('Twisted view',twisted))error stop 'Twisted camera fixture'
        if(any(camera_projection(state)/=basis).or.viewport_orientation(state)/=0)error stop 'Frame change moved the camera or lost roll'
        call check_studio_tool(state,'set_camera','{"preset":"top"}',result)
        camera=result%objectValue('camera')
        call check_result_xyz(camera,'screen_right',twisted%axes(:,1))
        call check_result_xyz(camera,'screen_up',twisted%axes(:,2))
        call check_result_xyz(camera,'toward_camera',frame%axes(:,3))
        call camera%delete()
        call result%delete()
        tab=state%project_tabs%active
        basis=camera_projection(state)
        if(tab<1)error stop 'Expected an open Studio project tab'
        call check_studio_tool(state,'set_workspace','{"display":{"geometry":false,"meshes":true,"render":true}}',result)
        call result%delete()
        call QApplication_processEvents()
        if(state%zoom/=2.or.state%pan_x/=12.or.state%pan_y/=-9)error stop 'Pending panel layout changed the camera'
        call open_project_tab(state,path,error)
        if(len(error)>0)error stop error
        if(state%working_views.or.state%grid_plane/=1)error stop 'New project inherited working views'
        if(.not.state%display%geometry.or.state%display%meshes.or.state%display%render)error stop 'New tab inherited display switches'
        call activate_project_tab(state,tab)
        if(any(basis/=camera_projection(state)).or.state%grid_plane/=2.or..not.state%working_views)error stop 'Tab lost view orientation'
        if(state%zoom/=2.or.state%pan_x/=12.or.state%pan_y/=-9)error stop 'Tab lost viewport zoom or pan'
        if(state%display%geometry.or..not.state%display%meshes.or..not.state%display%render)error stop 'Tab lost display switches'
        call check_studio_tool(state,'set_workspace','{"display":{"geometry":true,"meshes":false,"render":false}}',result)
        call result%delete()
        call check_studio_tool(state,'set_camera','{"preset":"top","reference":"world"}',result)
        camera=result%objectValue('camera')
        call check_result_xyz(camera,'screen_right',world%axes(:,1))
        call check_result_xyz(camera,'screen_up',world%axes(:,2))
        call camera%delete()
        call result%delete()
        state%document%frames%active=state%document%frames%index_of('Tilted FFD')
    end subroutine

    subroutine verify_frame_measurements(state,frame)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad,only: coordinate_frame
        use qt,only: QJsonObject,QTimer_singleShot,qt_string
        use studio_state,only: studio_t
        use studio_ui,only: invoke_command
        use studio_commands,only: measure_geometry_command,toggle_panel_command_base
        use studio_assistant_draft_context,only: capture_assistant_selection
        use studio_presentation_text,only: integer_text
        use studio_single_patch,only: commit_single_patch_interval
        use studio_edit_history,only: document_undo_stamp
        character(:),allocatable :: error
        type(studio_t),intent(inout),target :: state
        type(coordinate_frame),intent(in) :: frame
        type(QJsonObject) :: result,probe,derivatives
        type(qt_string),target :: readout
        character(:),allocatable :: target,vertices,request,label,details
        character(*),parameter :: local='"working_frame":true,"unit":"mm"'
        integer :: kind,id
        integer(int64) :: before
        logical :: changed

        call construct_studio_primitive(box_shape,'Measurement fixture',[0,0,0]*1.0_rk,[4.0_rk,2.0_rk,0.5_rk],kind,id,error, &
            catalog=state%document%patches,frame=frame)
        if(len(error)>0)error stop error
        call commit_single_patch_interval(kind,1,2.0_rk,6.0_rk,changed,error,catalog=state%document%patches,patch_id=id)
        if(len(error)>0)error stop error
        target='"kind":"volume","id":'//integer_text(id)
        vertices='"vertices":[{'//target//',"vertex":1},{'//target//',"vertex":5}]'
        before=document_undo_stamp(state%document)
        call check_studio_tool(state,'measure','{'//local//','//vertices//'}',result)
        if(abs(result%doubleValue('value')-5)>1.0e-9_rk)error stop 'Tilted vertex distance'
        call check_result_xyz(result,'displacement',[0,0,5]*1.0_rk)
        call result%delete()
        call check_studio_tool(state,'measure','{"unit":"mm",'//vertices//'}',result)
        call check_result_xyz(result,'displacement',5*frame%axes(:,3))
        call result%delete()
        call check_studio_tool(state,'measure','{'//local//','//target//'}',result)
        if(abs(result%doubleValue('value')-4000)>1.0e-7_rk.or.result%stringValue('unit')/='mm³')error stop 'Tilted volume measure'
        call result%delete()
        request='{'//local//','//target//',"point":[10,10,2]'
        call check_studio_tool(state,'closest_point',request//'}',result)
        if(result%intValue('face')/=5.or.abs(result%doubleValue('distance')-2)>1.0e-8_rk)error stop 'Tilted exterior distance'
        call check_result_xyz(result,'displacement',[0,0,-2]*1.0_rk)
        call check_result_xyz(result,'parameters',[3.0_rk,0.5_rk,0.0_rk])
        call result%delete()
        call check_studio_tool(state,'closest_point',request//',"search":"include_interior"}',result)
        if(result%contains('face').or.result%doubleValue('distance')>1.0e-8_rk)error stop 'Tilted interior residual'
        call check_result_xyz(result,'position',[10,10,2]*1.0_rk)
        call check_result_xyz(result,'parameters',[3.0_rk,0.5_rk,0.4_rk])
        call result%delete()
        call check_studio_tool(state,'closest_point',request//',"face":6}',result)
        call check_result_xyz(result,'displacement',[0,0,3]*1.0_rk)
        call result%delete()
        call check_studio_tool(state,'closest_point',request//',"face":6,"search":"include_interior"}',result,'exterior')
        call result%delete()
        call check_studio_tool(state,'set_selection','{"items":[{'//target//',"feature":"vertex","index":5},{'// &
            target//',"feature":"vertex","index":1}]}',result)
        call result%delete()
        call check_studio_tool(state,'measure','{'//local//'}',result)
        call check_result_xyz(result,'displacement',[0,0,-5]*1.0_rk)
        call result%delete()
        if(.not.state%widgets%ribbon%measure_action%isEnabled())error stop 'Two picked vertices cannot open Measure'
        readout%s='vertices'
        call QTimer_singleShot(0,inspect_measure_query,readout)
        call invoke_command(state,measure_geometry_command)
        if(index(readout%s,'Distance   5')==0)error stop 'Native vertex distance'
        call check_studio_tool(state,'set_selection','{"items":[{'//target//'}]}',result)
        call result%delete()
        readout%s='projection'
        call QTimer_singleShot(0,inspect_measure_query,readout)
        call invoke_command(state,measure_geometry_command)
        if(readout%s/='passed')error stop 'Native closest point query'
        call check_studio_tool(state,'set_probe','{'//local//',"parameters":[3,0.5,0.4]}',result)
        probe=result%objectValue('probe')
        call check_result_xyz(probe,'position',[10,10,2]*1.0_rk)
        call check_result_xyz(probe,'parameters',[3.0_rk,0.5_rk,0.4_rk])
        derivatives=probe%objectValue('derivatives')
        call check_result_xyz(derivatives,'U',[10,0,0]*1.0_rk)
        call check_result_xyz(derivatives,'W',[0,0,5]*1.0_rk)
        call derivatives%delete()
        call probe%delete()
        call result%delete()
        call check_studio_tool(state,'inspect','{"scope":"probe"}',result)
        probe=result%objectValue('probe')
        call check_result_xyz(probe,'position',frame%point_to_world([1.0_rk,1.0_rk,0.2_rk]))
        derivatives=probe%objectValue('derivatives')
        call check_result_xyz(derivatives,'W',0.5_rk*frame%axes(:,3))
        call derivatives%delete()
        call probe%delete()
        call result%delete()
        call state%window%show()
        if(.not.state%panels(5)%isVisible())call invoke_command(state,toggle_panel_command_base+5)
        call capture_assistant_selection(state,label,details)
        if(index(details,'Probe U=')==0.or.index(details,'World XYZ')==0.or.index(details,'Tilted FFD (')==0)then
            error stop 'Attached probe must identify world and working coordinates'
        end if
        if(document_undo_stamp(state%document)/=before)error stop 'Measurements or probe reads entered Undo history'
        call check_studio_tool(state,'set_working_frame','{"name":"World"}',result)
        call result%delete()
        if(index(state%inspector%probe_frame%text(),'World')==0)error stop 'Inspector did not switch to World'
        if(norm2(state%live_probe%point-frame%point_to_world([1.0_rk,1.0_rk,0.2_rk]))>1.0e-9_rk)error stop 'Frame switch moved the probe'
        call check_studio_tool(state,'set_working_frame','{"name":"Tilted FFD"}',result)
        call result%delete()
        if(index(state%inspector%probe_frame%text(),'Tilted FFD')==0)error stop 'Inspector working frame caption'

    end subroutine

    subroutine inspect_measure_query(data)
        use qt,only: QApplication_activeModalWidget,QWidget,QLabel,QLineEdit,QComboBox,QPushButton,qt_string
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QLabel) :: result
        type(QLineEdit) :: field
        type(QPushButton) :: search
        type(QComboBox) :: mode
        character(*),parameter :: axes='XYZ'
        character(2),parameter :: xyz(3)=['10','10','2 ']
        integer :: i
        logical :: exterior
        dialog=QApplication_activeModalWidget()
        select type(request=>data)
        type is(qt_string)
            if(request%s=='vertices')then
                call dialog%findChild('studioVertexDistance',result)
                if(.not.result%isNull())request%s=result%text()
            else
                call dialog%findChild('studioProjectionMode',mode)
                call dialog%findChild('studioFindClosest',search)
                call dialog%findChild('studioClosestResult',result)
                do i=1,3
                    call dialog%findChild('studioQuery'//axes(i:i),field)
                    call field%setText(trim(xyz(i)))
                end do
                call search%click()
                exterior=index(result%text(),'Face 5')>0.and.index(result%text(),'Distance   2')>0
                call mode%setCurrentIndex(1)
                if(len(result%text())/=0)error stop 'Changed mode retained old projection'
                call search%click()
                if(exterior.and.index(result%text(),'Closest XYZ')>0.and.index(result%text(),'Face')==0)request%s='passed'
            end if
        end select
        call dialog%close()
    end subroutine

    subroutine verify_control_coordinates(state,frame,assembly_id,group,original)
        use forcad,only: coordinate_frame
        use qt,only: QJsonArray,QJsonObject,QJsonDocument,QJsonDocument_fromJson
        use studio_document,only: activate_working_frame
        use studio_state,only: studio_t
        use studio_forcad,only: line_shape
        use studio_edit_history,only: document_undo_stamp
        use studio_single_patch,only: single_patch_controls,read_single_patch_controls
        use studio_multipatch_controls,only: multipatch_controls_t,read_document_multipatch_controls,assembly_control_id
        use studio_mcp_controls,only: control_approval_summary
        use studio_presentation_text,only: integer_text
        use, intrinsic :: iso_fortran_env,only:int64
        character(:),allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),intent(inout),target :: state
        type(coordinate_frame),intent(in) :: frame
        integer,intent(in) :: assembly_id
        type(multipatch_draft),intent(in) :: group
        real(rk),intent(in) :: original(:,:)
        integer :: point,rank,line,i
        integer(int64) :: before
        real(rk) :: expected(3)
        type(multipatch_controls_t) :: shared
        type(single_patch_controls) :: controls
        type(QJsonDocument) :: json
        type(QJsonObject) :: result,item,args
        character(:),allocatable :: request,target,curve,volume,summary

        call construct_studio_primitive(line_shape,'Snap source',[-1.0_rk,0.0_rk,0.0_rk],[-1.0_rk,2.0_rk,0.0_rk], &
            rank,line,error,catalog=state%document%patches,frame=frame)
        if(len(error)>0)error stop error
        curve='"target":{"kind":"curve","id":'//integer_text(line)//'}'
        volume='"kind":"volume","id":'//integer_text(group%members(1))
        target='"target":{"kind":"assembly","id":'//integer_text(assembly_id)//'}'
        call read_document_multipatch_controls(state%document,assembly_id,shared)
        point=assembly_control_id(shared,group%members(1),2)
        if(point<1)error stop 'Missing shared seam control'
        before=document_undo_stamp(state%document)
        request='{"op":"control","working_frame":true,"unit":"mm",'//target//',"controls":[{"point":'//integer_text(point)//',"offset":[0,0,5]}]}'
        expected=original(2,:)+0.5_rk*frame%axes(:,3)
        call check_studio_tool(state,'preview_controls',request,result)
        if(result%stringValue('frame')/='Tilted FFD'.or.result%stringValue('unit')/='mm')error stop 'Control preview frame or unit'
        call check_control_row(result,'updates',10.0_rk*frame%point_to_local(expected),expected)
        call result%delete()
        json=QJsonDocument_fromJson(request)
        args=json%object()
        call control_approval_summary(state,args,summary,error)
        if(len(error)>0)error stop error
        if(index(summary,'Tilted FFD')==0.or.index(summary,'mm')==0.or.index(summary,'XYZ')==0)error stop 'Approval lost control coordinates'
        call args%delete()
        call json%delete()
        if(document_undo_stamp(state%document)/=before)error stop 'Control preview or approval edited the model'
        if(.not.activate_working_frame(state%document,0))error stop 'Activate World before approval'
        if(document_undo_stamp(state%document)==before)error stop 'Pending control approval survived a working frame change'
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Restore original working frame'
        call check_studio_tool(state,'edit_patch',request,result)
        if(.not.result%boolValue('changed'))error stop 'No shared control edit'
        call result%delete()
        do i=1,2
            call read_single_patch_controls(group%kind,controls,group%members(i),state%document%patches)
            if(norm2(controls%points(:,merge(2,1,i==1))-expected)>1.0e-9_rk)error stop 'Copies of the seam control did not agree'
        end do
        call check_studio_tool(state,'inspect_assembly','{"detail":"controls","id":'//integer_text(assembly_id)//',"control_offset":'// &
            integer_text(point-1)//',"control_limit":1,"frame":"Tilted FFD","unit":"mm"}',result)
        call check_control_row(result,'controls',10.0_rk*frame%point_to_local(expected),expected)
        call result%delete()
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Shared control edit needs one Undo'
        call read_single_patch_controls(group%kind,controls,group%members(2),state%document%patches)
        if(any(controls%points(:,1)/=original(2,:)))error stop 'Shared side did not undo'

        call check_studio_tool(state,'inspect_patch','{"kind":"curve","id":'//integer_text(line)//',"detail":"controls",'// &
            '"frame":"Tilted FFD","unit":"mm","limit":1}',result)
        call check_control_row(result,'controls',[-10.0_rk,0.0_rk,0.0_rk],frame%point_to_world([-1.0_rk,0.0_rk,0.0_rk]))
        call result%delete()
        call check_studio_tool(state,'closest_point','{'//volume//',"working_frame":true,"unit":"mm","point":[-5,6,7],"face":1}',result)
        expected=frame%point_to_world([0.0_rk,0.6_rk,0.7_rk])
        call check_result_xyz(result,'position',[0.0_rk,6.0_rk,7.0_rk])
        call check_result_xyz(result,'world_position',expected)
        if(abs(result%doubleValue('distance')-5.0_rk)>1.0e-8_rk)error stop 'Closest distance did not convert to millimeters'
        call result%delete()
        request='{"op":"control",'//curve//',"point":1,"frame":"Tilted FFD","unit":"mm","position":[-5,6,7],"snap":{'//volume//',"face":1}}'
        call check_studio_tool(state,'preview_controls',request,result)
        call check_control_row(result,'updates',[0.0_rk,6.0_rk,7.0_rk],expected)
        call result%delete()
        call check_studio_tool(state,'edit_patch',request,result)
        call read_single_patch_controls(rank,controls,line,state%document%patches)
        if(norm2(controls%points(:,1)-expected)>1.0e-9_rk)error stop 'Committed face snap differs from preview'
        call result%delete()
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Single control snap Undo'

        call check_studio_tool(state,'preview_controls','{'//curve//',"point":1,"working_frame":true,"unit":"mm","snap":{'//volume//',"vertex":2}}',result)
        call check_control_row(result,'updates',[20.0_rk,0.0_rk,0.0_rk],original(2,:))
        call result%delete()
        call check_studio_tool(state,'edit_patch','{"op":"control",'//curve//',"frame":"Tilted FFD","constraint":"xy","controls":['// &
            '{"point":1,"offset":[1,0,0]},{"point":2,"snap":{'//volume//',"vertex":8}}]}',result,'outside the requested')
        call result%delete()
        call read_single_patch_controls(rank,controls,line,state%document%patches)
        if(any(controls%points(:,1)/=frame%point_to_world([-1.0_rk,0.0_rk,0.0_rk])))error stop 'Rejected snap partly modified its batch'
        call check_studio_tool(state,'preview_controls','{'//curve//',"working_frame":true,"unit":"mm","point":1,"position":[12,-7,4],"snap":{"grid_step":5}}',result)
        call check_control_row(result,'updates',[10.0_rk,-5.0_rk,4.0_rk],frame%point_to_world([1.0_rk,-0.5_rk,0.4_rk]))
        call result%delete()
        call check_studio_tool(state,'set_workspace','{"grid_plane":"XZ"}',result)
        call result%delete()
        call check_studio_tool(state,'preview_controls','{'//curve//',"working_frame":true,"unit":"mm","point":1,"position":[12,-7,4],"snap":{"grid_step":5}}',result)
        call check_control_row(result,'updates',[10.0_rk,-7.0_rk,5.0_rk],frame%point_to_world([1.0_rk,-0.7_rk,0.5_rk]))
        call result%delete()
        call check_studio_tool(state,'set_workspace','{"grid_plane":"XY"}',result)
        call result%delete()
        call check_studio_tool(state,'preview_controls','{'//curve//',"working_frame":true,"constraint":"z","unit":"mm",'// &
            '"point":1,"offset":[0,0,4],"snap":{"grid_step":5}}',result)
        call check_control_row(result,'updates',[-10.0_rk,0.0_rk,5.0_rk],frame%point_to_world([-1.0_rk,0.0_rk,0.5_rk]))
        call result%delete()
        call check_studio_tool(state,'preview_controls','{'//curve//',"point":1,"position":[1,2,3],"offset":0,"limit":1}',result)
        call result%delete()
        call check_studio_tool(state,'set_workspace','{"snap":"grid","constraint":"xy","grid_step":0.5}',result)
        call result%delete()
        call check_studio_tool(state,'inspect_view','{}',result)
        item=result%objectValue('workspace')
        if(item%stringValue('snap')/='grid'.or.item%stringValue('constraint')/='xy'.or.item%doubleValue('grid_step')/=0.5_rk)error stop 'Workspace control settings'
        call item%delete()
        call result%delete()
        if(document_undo_stamp(state%document)/=before)error stop 'Control inspection, rejected edit or view settings changed geometry'
    end subroutine

    subroutine check_control_row(result,collection,local,world)
        use qt,only: QJsonObject,QJsonArray
        type(QJsonObject),intent(in) :: result
        character(*),intent(in) :: collection
        real(rk),intent(in) :: local(3),world(3)
        type(QJsonArray) :: rows
        type(QJsonObject) :: item
        rows=result%arrayValue(collection)
        item=rows%objectAt(0)
        if(collection=='updates')then
            call check_result_xyz(item,'after_position',local)
            call check_result_xyz(item,'after_world_position',world)
        else
            call check_result_xyz(item,'position',local)
            call check_result_xyz(item,'world_position',world)
        end if
        call item%delete()
        call rows%delete()
    end subroutine

    subroutine check_studio_tool(state,tool,request,result,expected_error)
        use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_operations,only: execute_operation
        use studio_state,only: studio_t
        type(studio_t),intent(inout),target :: state
        character(*),intent(in) :: tool,request
        type(QJsonObject),intent(out) :: result
        character(*),optional,intent(in) :: expected_error
        type(QJsonDocument) :: json
        type(QJsonObject) :: args
        json=QJsonDocument_fromJson(request)
        args=json%object()
        call execute_operation(state,tool,args,result)
        if(present(expected_error))then
            if(result%boolValue('ok').or.index(result%stringValue('error'),expected_error)==0)error stop 'Missing diagnostic '//expected_error
        else
            if(.not.result%boolValue('ok'))error stop tool//' failed: '//result%stringValue('error')
        end if
        call args%delete()
        call json%delete()
    end subroutine

    subroutine check_result_xyz(item,key,expected)
        use qt,only: QJsonObject
        use studio_mcp_arguments,only: vector_arg
        type(QJsonObject),intent(in) :: item
        character(*),intent(in) :: key
        real(rk),intent(in) :: expected(3)
        real(rk) :: values(3)
        if(.not.vector_arg(item,key,values))error stop 'Missing coordinate '//key
        if(norm2(values-expected)>1.0e-9_rk)error stop 'Incorrect coordinate '//key
    end subroutine

    subroutine check_first_handle(result,position,world)
        use qt,only: QJsonArray,QJsonObject
        type(QJsonObject),intent(in) :: result
        real(rk),intent(in) :: position(3),world(3)
        type(QJsonArray) :: page
        type(QJsonObject) :: item
        page=result%arrayValue('handles')
        item=page%objectAt(0)
        call check_result_xyz(item,'position',position)
        call check_result_xyz(item,'world_position',world)
        call item%delete()
        call page%delete()
    end subroutine

    subroutine check_control_drag_coordinates(ut,ti,s,g,frame)
        use forcad,only: coordinate_frame
        use forunittest,only: unit_tests
        use studio_state,only: studio_t
        use studio_ui,only: invoke_command,select_multipatch_group,apply_workspace_selection,set_workspace_grid_spacing
        use studio_single_patch,only: single_patch_controls,read_single_patch_controls
        use studio_edit_history,only: document_undo_stamp
        use studio_canvas_input,only: select_control_at_pointer,finish_live_control_drag
        use studio_commands,only: control_drag_base,snap_grid_command,snap_vertex_command,snap_off_command,snap_closest_command
        use studio_forcad,only: point_shape,line_shape
        use studio_multipatch_controls,only: assembly_control_id,read_document_multipatch_controls
        use studio_scene,only: refresh_studio_scene
        use studio_selection,only: selection_target_t,selection_control,selection_replace,selection_add
        use studio_viewport_camera,only: viewport_camera,prepare_camera,project_vertex,look_normal_to_frame,frame_workspace_scene,set_grid_plane,set_viewport_orientation
        use studio_viewport_scene,only: begin_live_control_drag,update_live_control_drag
        use, intrinsic :: iso_fortran_env,only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti,g
        type(studio_t),intent(inout),target :: s
        type(coordinate_frame),intent(in) :: frame
        type(multipatch_draft) :: group
        type(document_undo_result_t) :: undone
        type(single_patch_controls) :: controls
        type(viewport_camera) :: camera
        integer(int64) :: before
        real(rk),parameter :: tol=1.0e-10_rk
        real(rk) :: origin(3),desired(3),start(3),finish(3),shift(3),proposed(3),ray(3),target(3),local(3)
        real(rk),allocatable :: prior(:,:)
        integer :: point,second,member,kind,id,i
        logical :: ok
        character(:),allocatable :: error

        group=s%document%multipatches%groups(g)%definition
        group%joins(1)%continuity=1
        group%joins(1)%geometric=.true.
        group%joins(1)%reparameterization=[1.0_rk]
        call save_multipatch(s%document%multipatches,g,group,error,s%document%patches)
        if(len(error)>0)error stop error
        call select_multipatch_group(s,g,reveal=.false.)
        call read_document_multipatch_controls(s%document,g,s%shared_controls)
        s%layers(4)=.true.
        s%yaw=0.0_rk
        s%pitch=0.0_rk
        s%pan_x=0.0_rk
        s%pan_y=0.0_rk
        s%zoom=1.0_rk
        call s%surface%resize(960,720)
        call frame_workspace_scene(s)
        member=group%members(1)
        point=assembly_control_id(s%shared_controls,member,2)
        second=assembly_control_id(s%shared_controls,member,4)
        s%selected_shared_controls=[point,second]
        origin=s%shared_controls%points(:,point)
        prior=s%shared_controls%points
        shift=0.5_rk*frame%axes(:,3)
        before=document_undo_stamp(s%document)
        call invoke_command(s,control_drag_base+3)
        call pick_drag(point)
        s%document%frames%active=0
        call drag_to(origin+shift)
        ok=norm2(s%control_preview-origin-shift)<tol.and.document_undo_stamp(s%document)==before
        ok=ok.and.s%control_dependency_source%attempted.and.allocated(s%control_dependency_preview%ids)
        if(.not.allocated(s%control_dependency_source%grids))error stop 'Missing live G1 patch geometry'
        ok=ok.and.size(s%control_dependency_source%grids)>=2
        call finish_live_control_drag(s,finish(1),finish(2),.false.)
        call read_document_multipatch_controls(s%document,g,s%shared_controls)
        ok=ok.and.norm2(s%shared_controls%points(:,point)-prior(:,point)-shift)<tol
        ok=ok.and.norm2(s%shared_controls%points(:,second)-prior(:,second)-shift)<tol
        ok=ok.and.s%document%multipatches%groups(g)%validation%valid.and.document_undo_stamp(s%document)/=before
        call undo_document_edit(s%document,undone)
        call read_document_multipatch_controls(s%document,g,s%shared_controls)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==before.and.all(s%shared_controls%points==prior)
        call check('A 5 mm tilted Z drag moves selected shared G1 controls in one Undo',ok)

        s%document%frames%active=s%document%frames%index_of('Flange')
        call set_workspace_grid_spacing(s,0.4_rk)
        call invoke_command(s,snap_grid_command)
        call invoke_command(s,control_drag_base+4)
        ok=s%widgets%snap_mode_actions(4)%isChecked().and.s%widgets%control_drag_actions(4)%isChecked()
        do i=1,2
            s%zoom=real(i,rk)
            call start_drag(point)
            desired=origin+frame%vector_to_world([0.31_rk,0.53_rk,0.0_rk])
            call drag_to(desired)
            local=frame%point_to_local(s%control_preview)
            ok=ok.and.s%control_snapped.and.norm2(local-[3.2_rk,-1.6_rk,3.0_rk])<tol
        end do
        call check('Fixed working grid rounds tilted XY in both zoom levels and keeps height',ok)

        call invoke_command(s,control_drag_base)
        call invoke_command(s,snap_off_command)
        call start_drag(point)
        finish=start+[23,-17,0]
        call update_live_control_drag(s,finish(1),finish(2))
        proposed=frame%point_to_local(s%control_preview)
        call update_live_control_drag(s,finish(1),finish(2),temporary_snap=.true.)
        local=frame%point_to_local(s%control_preview)
        ok=s%control_snapped.and.abs(local(3)-proposed(3))<tol.and.abs(local(3)-3.0_rk)>1.0e-4_rk
        ok=ok.and.norm2(local(:2)-0.4_rk*anint(proposed(:2)/0.4_rk))<tol
        call check('Free working-grid snapping preserves the proposed local height',ok)

        call set_workspace_grid_spacing(s,0.5_rk)
        ok=.true.
        do i=2,3
            call set_grid_plane(s,i)
            call start_drag(point)
            finish=start+[23,-17,0]
            call update_live_control_drag(s,finish(1),finish(2))
            proposed=frame%point_to_local(s%control_preview)
            call set_grid_plane(s,1)
            call update_live_control_drag(s,finish(1),finish(2),temporary_snap=.true.)
            local=frame%point_to_local(s%control_preview)
            desired=0.5_rk*anint(proposed/0.5_rk)
            desired(4-i)=proposed(4-i)
            ok=ok.and.s%control_snapped.and.norm2(local-desired)<tol
        end do
        call check('Free drag freezes the XZ or YZ plane and its 5 mm spacing',ok)

        call invoke_command(s,control_drag_base+3)
        call look_normal_to_frame(s)
        call start_drag(point)
        call update_live_control_drag(s,start(1)+20,start(2)+7)
        ok=.not.s%control_drag%projection_visible.and.all(s%control_preview==origin)
        call set_viewport_orientation(s,1)
        call check('End-on control-axis drag preserves the original control',ok)

        call start_drag(point)
        ray=camera%basis(3,:)
        target=origin+0.9_rk*frame%axes(:,3)
        call construct_studio_primitive(point_shape,'Off-axis corner',target+0.5_rk*ray,[0,0,0]*1.0_rk, &
            kind,id,error,s%document%patches)
        if(len(error)>0)error stop error
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call invoke_command(s,snap_vertex_command)
        call start_drag(point)
        desired=target-0.01_rk*frame%axes(:,3)
        call drag_to(desired)
        ok=.not.s%control_snapped.and.s%control_drag%snap_rejected.and.norm2(s%control_preview-desired)<tol
        call construct_studio_primitive(line_shape,'Exact snap edge',target,target+frame%axes(:,2),kind,id,error,s%document%patches)
        if(len(error)>0)error stop error
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call start_drag(point)
        call drag_to(desired)
        ok=ok.and.s%control_snapped.and.norm2(s%control_preview-target)<tol
        call invoke_command(s,snap_closest_command)
        call start_drag(point)
        call drag_to(desired)
        ok=ok.and.s%control_snapped.and.norm2(s%control_preview-target)<tol
        call invoke_command(s,snap_off_command)
        call update_live_control_drag(s,finish(1),finish(2),temporary_snap=.true.)
        call finish_live_control_drag(s,finish(1),finish(2),.false.)
        call read_document_multipatch_controls(s%document,g,s%shared_controls)
        ok=ok.and.norm2(s%shared_controls%points(:,point)-target)<tol
        call check('Axis snap rejects an overlapping off-axis vertex and accepts an exact point on a curve',ok)

        call construct_studio_primitive(box_shape,'Independent block',[0,0,0]*1.0_rk,[1,1,1]*1.0_rk,kind,id,error,s%document%patches)
        if(len(error)>0)error stop error
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call apply_workspace_selection(s,selection_target_t(selection_control,id,kind,item=1),selection_replace)
        call apply_workspace_selection(s,selection_target_t(selection_control,id,kind,item=2),selection_add)
        call invoke_command(s,snap_off_command)
        s%layers(4)=.true.
        call read_single_patch_controls(kind,controls,id,s%document%patches)
        prior=controls%points
        origin=prior(:,2)
        before=document_undo_stamp(s%document)
        call start_drag(2)
        call drag_to(origin+shift)
        s%selected_control=1
        call finish_live_control_drag(s,finish(1),finish(2),.false.)
        ok=document_undo_stamp(s%document)==before
        call pick_drag(2)
        call drag_to(origin+shift)
        call finish_live_control_drag(s,finish(1),finish(2),.false.)
        call read_single_patch_controls(kind,controls,id,s%document%patches)
        ok=ok.and.norm2(controls%points(:,1)-prior(:,1)-shift)<tol.and.norm2(controls%points(:,2)-prior(:,2)-shift)<tol
        ok=ok.and.all(controls%points(:,3:)==prior(:,3:))
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==before
        call check('Selected standalone patch controls share one constrained displacement and Undo',ok)
    contains
        subroutine pick_drag(anchor)
            integer,intent(in) :: anchor
            s%zoom=1.0_rk
            call frame_workspace_scene(s)
            if(.not.prepare_camera(s,camera))error stop 'Control picking camera unavailable'
            start=project_vertex(camera,origin)
            if(.not.select_control_at_pointer(s,start(1),start(2),selection_replace,drag=.true.))error stop 'Cannot pick fixture control'
            if(s%selected_control/=anchor)error stop 'Picked a different fixture control'
        end subroutine
        subroutine start_drag(anchor)
            integer,intent(in) :: anchor
            if(.not.prepare_camera(s,camera))error stop 'Control drag camera unavailable'
            start=project_vertex(camera,origin)
            if(.not.begin_live_control_drag(s,start(1),start(2),anchor))error stop 'Cannot grab fixture control'
        end subroutine
        subroutine drag_to(world)
            real(rk),intent(in) :: world(3)
            finish=project_vertex(camera,world)
            call update_live_control_drag(s,finish(1),finish(2))
        end subroutine
        subroutine check(name,passed)
            character(*),intent(in) :: name
            logical,intent(in) :: passed
            call ut%test(ti)%check(name=name,group='studio_widgets',res=passed,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine check_control_drag_coordinates

end module forcad_test_studio_working_frames
