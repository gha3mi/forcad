module forcad_studio_workspace_prefs
    use forcad_studio_commands, only: workspace_panels
    use forcad_studio_preferences, only: workspace_preferences_t, write_preferences
    use forcad_studio_view_options, only: personal_options
    use forcad_studio_state, only: studio_t
    implicit none(type, external)
    private
    public :: restore_preferences, save_preferences
contains
    subroutine restore_preferences(workspace,values)
        type(studio_t), intent(inout) :: workspace
        type(workspace_preferences_t), intent(in) :: values
        integer :: i,panel,initial_width,initial_height
        logical :: visible,geometry_restored

        workspace%options%value(personal_options)=values%options%value(personal_options)
        workspace%viewport_quality%auto_fps=values%viewport_quality%auto_fps
        workspace%viewport_quality%target_fps=values%viewport_quality%target_fps
        workspace%focused_surface=values%focused
        workspace%layout_restored=.true.
        workspace%normal_columns=values%columns
        workspace%normal_center=values%center_rows
        do i=1,size(workspace_panels)
            panel=workspace_panels(i)
            visible=values%visible_panels(i).or.panel==4
            workspace%saved_panels(panel)=visible
            if(workspace%focused_surface.and.any(panel==[5,6,8]))visible=.false.
            call workspace%panels(panel)%setVisible(visible)
            if(panel==1)workspace%widgets%scene_requested=visible
            if(panel==5)workspace%widgets%domain_requested=visible
            if(panel==6)call workspace%lower_row%setVisible(visible)
            if(panel==4)call workspace%panel_actions(panel)%setChecked(visible)
            if(panel==8)workspace%widgets%inspector_requested=visible
        end do
        if(allocated(values%window_geometry))then
            initial_width=workspace%window%width()
            initial_height=workspace%window%height()
            geometry_restored=workspace%window%restoreGeometry(values%window_geometry)
            if(.not.geometry_restored)call workspace%window%resize(initial_width,initial_height)
        end if
        call workspace%columns%setSizes(values%columns)
        call workspace%center_rows%setSizes(values%center_rows)
    end subroutine restore_preferences

    subroutine save_preferences(workspace,file_name)
        type(studio_t), intent(in) :: workspace
        character(*), optional, intent(in) :: file_name
        type(workspace_preferences_t) :: values
        integer :: i,panel

        values%options%value(personal_options)=workspace%options%value(personal_options)
        values%viewport_quality%auto_fps=workspace%viewport_quality%auto_fps
        values%viewport_quality%target_fps=workspace%viewport_quality%target_fps
        values%focused=workspace%focused_surface
        values%window_geometry=workspace%window%saveGeometry()
        do i=1,size(workspace_panels)
            panel=workspace_panels(i)
            values%visible_panels(i)=workspace%panel_actions(panel)%isChecked()
            if(panel==8)values%visible_panels(i)=workspace%widgets%inspector_requested
            if(panel==5)values%visible_panels(i)=workspace%widgets%domain_requested
            if(panel==6.and.workspace%canvas_only)values%visible_panels(i)=workspace%before_canvas_basis
            if(workspace%focused_surface)values%visible_panels(i)=workspace%saved_panels(panel)
            if(panel==1)values%visible_panels(i)=workspace%widgets%scene_requested
        end do
        if(workspace%focused_surface.or.workspace%canvas_only)then
            values%columns=workspace%normal_columns
            values%center_rows=workspace%normal_center
        else
            values%columns=workspace%columns%sizes()
            values%center_rows=workspace%center_rows%sizes()
        end if
        call write_preferences(values,file_name)
    end subroutine save_preferences

end module forcad_studio_workspace_prefs
