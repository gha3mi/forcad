module test_studio_guidance
    use forunittest, only: unit_tests
    use qt, only: QCoreApplication_applicationFilePath, QJsonArray, QJsonObject, QJsonValue
    use qt_core_classes, only: QDir_currentPath
    use forcad_studio_ai_guidance, only: studio_assistant_instructions, studio_skill_text, studio_skill_index, &
        skill_ids, worker_roles, lead_agent
    use forcad_studio_ai_system, only: set_process_environment, unset_process_environment
    use forcad_studio_command_registry, only: commands, direct_command, local_only, command_context, search_commands
    use forcad_studio_edit_history, only: document_undo_stamp
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_mcp_schema, only: studio_mcp_catalog, studio_mcp_tool_schema, studio_mcp_valid_arguments, &
        command_input_schema
    use forcad_studio_operations, only: execute_operation
    use forcad_studio_platform_files, only: resolved_file_path
    use forcad_studio_state, only: studio_t
    use test_studio_widget_fixtures, only: open_test_window
    use test_studio_assistant_requests, only: object
    use test_studio_checks, only: check_result, source_text
    implicit none(type, external)
    private

    public :: run_guidance_tests
    integer, parameter, public :: guidance_checks = 15 + size(skill_ids) + size(worker_roles)
    character(*), parameter :: group = 'studio_guidance'

contains

    subroutine run_guidance_tests(ut, ti, folder)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: folder
        type(studio_t), allocatable, target :: state
        type(QJsonArray) :: catalog
        character(:), allocatable :: guide, text, id
        integer :: i

        allocate(state)
        call open_test_window(state, folder, 960, 640)
        call check_delivery(ut, ti, state, folder)
        catalog = studio_mcp_catalog()
        text = source_text('assistant/AGENTS.md')
        do i = 1, size(skill_ids)
            id = trim(skill_ids(i))
            guide = source_text('assistant/skills/'//id//'/SKILL.md')
            call check_result(ut, ti, group, 'Published example for '//id, valid_example(guide, id, catalog))
            text = text//new_line('a')//guide
        end do
        call check_coverage(ut, ti, catalog, text)
        call catalog%delete()
        call check_panel(ut, ti, state)
        call state%window%delete()
    end subroutine run_guidance_tests

    subroutine check_delivery(ut, ti, state, folder)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: state
        character(*), intent(in) :: folder
        type(QJsonArray) :: list
        type(QJsonObject) :: entry, args, result
        character(:), allocatable :: shared, brief, id, root, previous
        integer :: i, length, status
        logical :: packaged, complete

        call get_environment_variable('PIXI_PROJECT_ROOT', length=length, status=status)
        if (status == 0) then
            allocate(character(length) :: previous)
            call get_environment_variable('PIXI_PROJECT_ROOT', value=previous(:))
        end if
        ! An arbitrary project directory cannot supply the live instructions.
        if (set_process_environment('PIXI_PROJECT_ROOT', folder) /= 0) error stop 'Cannot isolate guidance'
        shared = studio_assistant_instructions(.true., '')
        call check_result(ut, ti, group, 'Live fallback is available without the checkout', &
            len(shared) > 0 .and. shared /= source_text('assistant/AGENTS.md'))
        root = resolved_file_path(QDir_currentPath())
        if (set_process_environment('PIXI_PROJECT_ROOT', root) /= 0) error stop 'Cannot select guidance'
        packaged = index(resolved_file_path(QCoreApplication_applicationFilePath()), root//'/build/') == 1
        shared = studio_assistant_instructions(.true., '')
        call check_result(ut, ti, group, 'Live instructions require a verified build root', &
            (shared == source_text('assistant/AGENTS.md')) .eqv. packaged)
        call check_result(ut, ti, group, 'Ordinary chat receives no live instructions', &
            len(studio_assistant_instructions(.false., '')) == 0)
        brief = studio_assistant_instructions(.true., lead_agent)
        call check_result(ut, ti, group, 'Team lead retains live guidance and a separate brief', &
            index(brief, shared) == 1 .and. len(brief) > len(shared))
        do i = 1, size(worker_roles)
            brief = studio_assistant_instructions(.true., worker_roles(i))
            call check_result(ut, ti, group, trim(worker_roles(i))//' receives only the review brief', &
                len(brief) > 0 .and. index(brief, shared) == 0 .and. &
                brief == studio_assistant_instructions(.false., worker_roles(i)))
        end do
        args = QJsonObject()
        call execute_operation(state, 'studio_skill', args, result)
        list = result%arrayValue('skills')
        complete = result%boolValue('ok') .and. list%size() == merge(size(skill_ids), 0, packaged)
        call result%delete()
        do i = 0, list%size()-1
            entry = list%objectAt(i)
            id = entry%stringValue('id')
            if (count(skill_ids == id) /= 1 .or. len(entry%stringValue('title')) == 0 .or. &
                len(entry%stringValue('description')) == 0 .or. entry%contains('markdown')) complete = .false.
            call args%insert('id', id)
            call execute_operation(state, 'studio_skill', args, result)
            if (result%stringValue('markdown') /= source_text('assistant/skills/'//id//'/SKILL.md')) complete = .false.
            call result%delete()
            call entry%delete()
        end do
        call check_result(ut, ti, group, 'Skill discovery exposes metadata and loads exact bodies on demand', complete)
        call list%append('caller change')
        call list%delete()
        list = studio_skill_index()
        call check_result(ut, ti, group, 'Caller mutations leave the cached index intact', &
            list%size() == merge(size(skill_ids), 0, packaged))
        call list%delete()
        call args%insert('id', '../agents/lead')
        call execute_operation(state, 'studio_skill', args, result)
        call check_result(ut, ti, group, 'Paths cannot load a role through the skill tool', &
            .not. result%boolValue('ok') .and. len(studio_skill_text('../agents/lead')) == 0)
        call result%delete()
        call args%delete()
        if (allocated(previous)) then
            status = set_process_environment('PIXI_PROJECT_ROOT', previous)
        else
            status = unset_process_environment('PIXI_PROJECT_ROOT')
        end if
        if (status /= 0) error stop 'Cannot restore test environment'
    end subroutine check_delivery

    function example(guide) result(request)
        character(*), intent(in) :: guide
        type(QJsonObject) :: request
        integer :: first, last

        first = index(guide, '```json')
        if (first > 0) then
            first = first + len('```json')
            last = index(guide(first:), '```')
            if (last > 1) then
                request = object(guide(first:first+last-2))
                return
            end if
        end if
        request = QJsonObject()
    end function example

    logical function valid_example(guide, id, catalog) result(valid)
        character(*), intent(in) :: guide, id
        type(QJsonArray), intent(in) :: catalog
        type(QJsonObject) :: request, schema, args
        type(QJsonValue) :: value
        character(:), allocatable :: problem

        if (id == 'fortran-api') then
            valid = index(guide, '```fortran') > 0
            return
        end if
        request = example(guide)
        schema = studio_mcp_tool_schema(catalog, request%stringValue('name'))
        args = request%objectValue('arguments')
        value = QJsonValue(args)
        valid = studio_mcp_valid_arguments(value, schema, problem)
        if (.not. valid) print '(a)', id//': '//problem
        if (schema%isEmpty() .or. .not. request%contains('arguments')) valid = .false.
        call value%delete()
        call args%delete()
        call schema%delete()
        call request%delete()
    end function valid_example

    subroutine check_coverage(ut, ti, catalog, text)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(QJsonArray), intent(in) :: catalog
        character(*), intent(in) :: text
        type(QJsonObject) :: entry
        character(:), allocatable :: name, route
        integer :: i
        logical :: covered
        integer, allocatable :: visible(:)

        covered = .true.
        do i = 0, catalog%size()-1
            entry = catalog%objectAt(i)
            name = entry%stringValue('name')
            if (index(text, '`'//name//'`') == 0) then
                print '(a)', 'No Assistant guidance for '//name
                covered = .false.
            end if
            call entry%delete()
        end do
        call check_result(ut, ti, group, 'Every live tool has guidance', covered)
        visible = search_commands(command_context(has_project=.true.), '', assistant=.true.)
        call check_result(ut, ti, group, 'Local actions stay out of Assistant discovery', &
            size(visible) > 0 .and. all(commands(visible)%route /= local_only))
        covered = .true.
        do i = 1, size(commands)
            if (commands(i)%route == local_only) cycle
            route = trim(commands(i)%route)
            if (direct_command(commands(i))) route = 'execute'
            entry = command_input_schema(catalog, commands(i))
            if (entry%isEmpty() .or. index(text, '`'//route//'`') == 0) then
                print '(a)', 'Missing command contract for '//trim(commands(i)%key)
                covered = .false.
            end if
            call entry%delete()
        end do
        call check_result(ut, ti, group, 'Every remote command has a schema and a documented route', covered)
    end subroutine check_coverage

    subroutine check_panel(ut, ti, state)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: state
        type(QJsonObject) :: request, args, result, item
        character(*), parameter :: guides = 'assistant/skills/'
        integer :: id, prior
        integer(int64) :: initial, assembled
        character(:), allocatable :: revision

        initial = document_undo_stamp(state%document)
        prior = state%document%patches%patch_count(2)
        request = example(source_text(guides//'geometry-construction/SKILL.md'))
        args = request%objectValue('arguments')
        call execute_operation(state, request%stringValue('name'), args, result)
        item = result%objectValue('assembly')
        id = item%intValue('id')
        revision = result%stringValue('design_revision')
        assembled = document_undo_stamp(state%document)
        call check_result(ut, ti, group, 'Construction guide creates two joined surfaces', &
            result%boolValue('ok') .and. item%boolValue('valid') .and. item%intValue('member_count') == 2 .and. id > 0 .and. &
            state%document%patches%patch_count(2) == prior + 2)
        call item%delete()
        call result%delete()
        call args%delete()
        call request%delete()

        request = example(source_text(guides//'multipatch/SKILL.md'))
        args = request%objectValue('arguments')
        call args%insert('id', id)
        call args%insert('if_revision', revision)
        call execute_operation(state, request%stringValue('name'), args, result)
        call check_result(ut, ti, group, 'Inspection guide finds the single common edge', &
            result%boolValue('ok') .and. result%intValue('join_count') == 1)
        call result%delete()
        call args%delete()
        call request%delete()

        request = example(source_text(guides//'structured-meshing/SKILL.md'))
        args = request%objectValue('arguments')
        item = args%objectValue('target')
        call item%insert('id', id)
        call args%insert('target', item)
        call item%delete()
        call args%insert('if_revision', revision)
        call execute_operation(state, request%stringValue('name'), args, result)
        item = result%objectValue('mesh')
        call check_result(ut, ti, group, 'Conforming example shares nine nodes across 64 quads', &
            result%boolValue('ok') .and. item%boolValue('valid') .and. item%boolValue('conforming') .and. &
            item%intValue('nodes') == 81 .and. item%intValue('elements') == 64)
        call item%delete()
        call result%delete()
        call args%delete()
        call request%delete()
        args = QJsonObject()
        call execute_operation(state, 'undo', args, result)
        call check_result(ut, ti, group, 'One Undo removes only the generated mesh', &
            result%boolValue('ok') .and. state%document%mesh_count() == 0 .and. &
            document_undo_stamp(state%document) == assembled)
        call result%delete()
        call execute_operation(state, 'undo', args, result)
        call check_result(ut, ti, group, 'A second Undo removes the two-panel construction', &
            result%boolValue('ok') .and. state%document%patches%patch_count(2) == prior .and. &
            document_undo_stamp(state%document) == initial)
        call result%delete()
        call args%delete()
    end subroutine check_panel
end module test_studio_guidance
