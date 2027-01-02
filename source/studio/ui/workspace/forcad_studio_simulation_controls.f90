! Keep a disconnected project free of inactive solver controls. Updating the
! buttons after a worker transition must not walk the scene or rebuild a view.
module forcad_studio_simulation_controls
    use forcad_studio_commands, only: simulation_run_command, simulation_stop_command, simulation_accept_command, mesh_ribbon_tab
    use forcad_studio_command_registry, only: command_context, command_enabled
    use forcad_studio_state, only: studio_t
    implicit none(type, external)
    private
    public :: sync_simulation_controls, simulation_context

contains

    subroutine simulation_context(s,context)
        type(studio_t), intent(in) :: s
        type(command_context), intent(inout) :: context

        associate(session=>s%simulation)
            context%solver_connected=session%connected
            context%solver_running=session%running.or.session%requested
            context%solver_ready=session%connected.and..not.session%missing.and..not.context%solver_running
            context%solver_results=session%available
            context%solver_permitted=session%allow_assistant
        end associate
    end subroutine

    subroutine sync_simulation_controls(s)
        type(studio_t), intent(inout) :: s
        type(command_context) :: context

        associate(r=>s%widgets%ribbon)
            if(r%simulation_group%isNull())return
            call simulation_context(s,context)
            call r%simulation_group%setVisible(context%solver_connected)
            r%pages(mesh_ribbon_tab)%required=0
            call r%simulation_run%setEnabled(command_enabled(simulation_run_command,context))
            call r%simulation_stop%setEnabled(command_enabled(simulation_stop_command,context))
            call r%simulation_accept%setEnabled(command_enabled(simulation_accept_command,context))
            if(context%solver_connected)call r%simulation_updates%setCurrentIndex(s%simulation%policy)
        end associate
    end subroutine
end module forcad_studio_simulation_controls
