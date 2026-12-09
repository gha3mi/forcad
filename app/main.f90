program forcad_studio
    use studio_presentation_text, only: studio_product_name
    use qt, only: QApplication,QApplication_setOrganizationName,QApplication_setApplicationName,QGuiApplication_primaryScreen,QScreen, &
        QApplication_processEvents
    use, intrinsic :: iso_fortran_env, only: error_unit
    use studio_viewport_camera, only: fit_framed_scene_in_clear_area
    use studio_display_refinement, only: finish_display_refinement
    use studio_state, only: studio_t,initialize_state
    use studio_ui, only: build_ui,on_studio_close,show_home,open_project_tab,open_studio_sample,new_studio_project,invoke_command, &
        studio_min_width,studio_min_height
    use studio_preferences, only: read_preferences,workspace_preferences_t
    use studio_history_storage, only: finish_history_storage
    use studio_cli, only: launch_options,read_launch_options
    use studio_process_mode, only: dispatch_studio_process_mode
    use studio_capture, only: schedule_preview,capture_error
    use studio_preview, only: apply_preview
    use studio_mcp_actions, only: execute_studio_mcp
    use studio_mcp_bridge, only: bind_studio_mcp,finish_studio_mcp,start_studio_mcp
    use studio_assistant, only: finish_studio_assistant,begin_studio_assistant_mcp_event,append_studio_assistant_mcp_event
    use studio_assistant_transport, only: register_assistant_worker
    implicit none(type, external)
    type(QApplication) :: app
    type(QScreen) :: screen
    type(workspace_preferences_t) :: preferences
    logical :: has_preferences
    type(studio_t),target :: workspace
    type(launch_options) :: options
    character(:),allocatable :: session_path,error
    integer :: status,i

    call dispatch_studio_process_mode()
    call read_launch_options(options)
    call initialize_state(workspace)
    app=QApplication()
    call register_assistant_worker()
    call QApplication_setOrganizationName('ForCAD')
    call QApplication_setApplicationName(studio_product_name)
    if(options%remember_workspace)then
        call read_preferences(preferences,has_preferences)
        if(has_preferences)then
            workspace%viewport_style=preferences%viewport_style
            workspace%geometry_edges=preferences%geometry_edges
            workspace%viewport_quality=preferences%viewport_quality
            workspace%interactive_quality=preferences%interactive_quality
        end if
    end if
    call build_ui(workspace,empty_document=.true.)
    call bind_studio_mcp(workspace,execute_studio_mcp,append_studio_assistant_mcp_event,begin_studio_assistant_mcp_event)

    if(.not.options%fixed_size.and..not.allocated(options%screenshot))then
        screen=QGuiApplication_primaryScreen()
        if(.not.screen%isNull())then
            options%width=max(studio_min_width,min(options%width,screen%availableWidth()-32))
            options%height=max(studio_min_height,min(options%height,screen%availableHeight()-52))
        end if
    end if
    call workspace%window%resize(options%width,options%height)
    workspace%remember_workspace=options%remember_workspace
    call workspace%window%closeEvent%connect(on_studio_close,workspace%callback)
    workspace%start_canvas_pending=len(options%preview)==0.and..not.allocated(options%screenshot)
    call show_home(workspace)
    if(workspace%start_canvas_pending.and.options%project_count==0.and..not.options%new_project)then
        call new_studio_project(workspace,'')
    end if
    call workspace%window%show()
    error=''
    do i=1,options%project_count
        associate(project=>options%projects(i))
            if(project%sample_command/=0)then
                call open_studio_sample(workspace,project%sample_command,error)
            else
                call open_project_tab(workspace,project%path,error)
                if(len(error)>0)error=project%path//': '//error
            end if
        end associate
        if(len(error)>0)exit
    end do
    if(len(options%preview)>0)call apply_preview(workspace,options%preview,error)
    if(options%new_project)call new_studio_project(workspace,'')
    if(len(error)==0.and.len(options%preview)==0.and.(options%view_command/=0.or.options%viewport_only))then
        call QApplication_processEvents()
        if(options%view_command/=0)call invoke_command(workspace,options%view_command)
        call fit_framed_scene_in_clear_area(workspace)
    end if
    if(len(error)==0.and.options%enable_mcp)then
        session_path=start_studio_mcp()
        if(len(session_path)>0)then
            write(error_unit,'(a)') 'FORCAD_MCP_SESSION='//session_path
            flush(error_unit)
        else
            error='Could not enable local MCP control.'
        end if
    end if

    status=1
    if(len(error)==0)then
        call schedule_preview(workspace,options%preview,options%screenshot,options%viewport_only)
        status=app%exec()
        error=capture_error
    end if
    call workspace%viewport_frame%delete()
    call finish_display_refinement(workspace)
    call finish_studio_assistant()
    call finish_studio_mcp()
    call finish_history_storage()
    if(len(error)>0)write(error_unit,'(a)') 'forcad-studio: '//error
    if(status/=0.or.len(error)>0)stop 1,quiet=.true.
end program forcad_studio
