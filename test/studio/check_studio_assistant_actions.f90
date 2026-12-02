module forcad_test_studio_assistant_actions
    use forunittest, only: unit_tests
    use studio_assistant_actions, only: assistant_action_context, assistant_action, resolve_assistant_action, &
        available_assistant_actions
    use studio_mcp_mailbox, only: mcp_mailbox, read_mcp_response, mcp_response_pending
    use studio_commands, only: fit_scene_command, basis_w_command, validate_multipatch_command, generate_mesh_command
    implicit none
    private
    public :: run_studio_assistant_actions_tests

contains

    subroutine run_studio_assistant_actions_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(assistant_action_context) :: context
        type(assistant_action), allocatable :: actions(:)
        character(:), allocatable :: label
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: response
        integer :: command, response_status

        response = read_mcp_response(mailbox, response_status)
        call ut%test(ti)%check(name="An unanswered Assistant request returns an empty response", group="studio_assistant_actions", &
            res=response_status==mcp_response_pending .and. len(response)==0, expected=.true.)
        ti = ti + 1

        call resolve_assistant_action('camera.fit', 2, command, label)
        call ut%test(ti)%check(name="Camera action resolves to the ribbon command", group="studio_assistant_actions", &
            res=command, expected=fit_scene_command)
        ti = ti + 1
        call resolve_assistant_action('basis.w', 2, command, label)
        call ut%test(ti)%check(name="A surface has no W basis", group="studio_assistant_actions", &
            res=command, expected=0)
        ti = ti + 1
        call resolve_assistant_action('basis.w', 3, command, label)
        call ut%test(ti)%check(name="Volume exposes its W basis", group="studio_assistant_actions", &
            res=command, expected=basis_w_command)
        ti = ti + 1
        call resolve_assistant_action('multipatch.validate', 2, command, label)
        call ut%test(ti)%check(name="Single patch cannot validate an assembly", group="studio_assistant_actions", &
            res=command, expected=0)
        ti = ti + 1
        call resolve_assistant_action('multipatch.validate', 0, command, label)
        call ut%test(ti)%check(name="Multipatch validation resolves in assembly context", group="studio_assistant_actions", &
            res=command, expected=validate_multipatch_command)
        ti = ti + 1
        call resolve_assistant_action('mesh.generate', 0, command, label, mesh_available=.false.)
        call ut%test(ti)%check(name="No mesh action on empty selection", group="studio_assistant_actions", &
            res=command, expected=0)
        ti = ti + 1
        call resolve_assistant_action('mesh.generate', 0, command, label, mesh_available=.true.)
        call ut%test(ti)%check(name="Mesh action resolves on an eligible source", group="studio_assistant_actions", &
            res=command, expected=generate_mesh_command)
        ti = ti + 1
        context%can_edit = .true.
        context%can_extract_patch = .true.
        actions = available_assistant_actions(3, context=context)
        call ut%test(ti)%check(name="Face extraction is identified as a dialog action", group="studio_assistant_actions", &
            res=any(actions%key=='model.extract-face' .and. .not.actions%dialog_free), expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Grid toggle is available without a dialog", group="studio_assistant_actions", &
            res=any(actions%key=='display.ground-grid' .and. actions%dialog_free), expected=.true.)
        ti = ti + 1
    end subroutine run_studio_assistant_actions_tests

end module forcad_test_studio_assistant_actions
