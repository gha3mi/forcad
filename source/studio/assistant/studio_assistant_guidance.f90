module studio_assistant_guidance
    use qt, only: QCoreApplication_applicationFilePath,QJsonArray,QJsonObject
    use studio_assistant_transport, only: read_text
    use studio_platform_files, only: resolved_file_path
    use studio_project_folder, only: canonical_project_folder
    implicit none(type,external)
    private
    public :: studio_assistant_instructions,studio_skill_index,studio_skill_text

    character,parameter :: lf=new_line('a')
    character(*),parameter :: installed_guidance='../share/forcad-studio/assistant/'
    character(*),parameter :: review_scope= &
        'Use only the current user request for this read-only ForCAD Studio review. Do not use tools, open files or make edits. '// &
        'Return a concise proposal to the lead and flag any assumptions or missing evidence.'
    character(24),parameter :: skill_ids(*)=[character(24) :: 'scene-inspection','geometry-construction', &
        'patch-editing','multipatch','structured-meshing','project-exchange']
    character(*),parameter :: live_fallback= &
        'Use ForCAD Studio tools for live CAD edits. Start with the requested operation. Consult studio_skill by ID when you need a specific convention or explanation. '// &
        'Use inspect with scope summary for counts and units, scope selection for paged IDs, inspect_view for viewport state, and list_commands to find available actions. '// &
        'Read inspect_view with {} after edits. Send still settings separately from camera pose. Use set_camera with trace=start to render, then wait for camera.trace_state finished before PNG export. '// &
        'Guard paging and edits with the latest design_revision in top-level if_revision. Refresh IDs after stale results. Inspect uncertain edits before retrying. '// &
        'Use inspect_design for linked dimensions. Preserve expressions and edit the driver using edit_patch with op dimension. Use the current design_revision for linked edits and construction. '// &
        'For a named action use list_commands with include_schema=true. Pass its name as command to execute and its inputSchema fields in arguments. Set enabled explicitly for switches. '// &
        'Use inspect with scope assemblies to find an assembly ID. For a new assembly set assembly and outputs in preview_model. Apply its revision with build_model and use the returned assembly ID directly for meshing. '// &
        'For preview_model send ordered steps with op, name and the fields for each operation. On an argument error use the field path and expected form to correct and retry the complete plan. Preserve the requested dimensions, units and outputs. '// &
        'Pass a known target and sizing directly to mesh and report its returned counts and conforming flag. Use preview_mesh for estimates or sizing conflicts. Only inspect cell quality when requested or indicated by a diagnostic. '// &
        'For a rejected edit with retry_of, correct the reported problem and echo retry_of at the top level on the same edit. Never replay a denial or uncertain result. '// &
        'Use set_material once across selected patches or multipatches. Face overrides need a single volume. '// &
        'If a tool rejects arguments, make the corrected tool call in the same turn using the requested values, target and units. Honor approval decisions. Inspect current state after an uncertain result. Use explicit targets when supported. Use preview_controls or preview_refinement to inspect dependent changes when needed. '// &
        'For existing patches use assemble directly with known joins. Use preview_interfaces to discover matching boundaries or check requested continuity. '// &
        'Follow approvals and preserve Undo. Wait for each result before issuing a dependent edit. '// &
        'Do not change project files as a substitute for approved ForCAD Studio edits. Confirm changes from tool results.'
    integer,parameter :: max_guide_bytes=32768

contains

    function studio_assistant_instructions(live,role) result(text)
        logical,intent(in) :: live
        character(*),intent(in) :: role
        character(:),allocatable :: text,brief

        text=''
        if(live)then
            text=read_guidance('AGENTS.md')
            if(len_trim(text)==0)text=live_fallback
        end if
        select case(role)
        case('Lead')
            brief=read_guidance('agents/lead.md')
            if(len_trim(brief)==0)brief='The reviewers saw only the current request. Treat proposals as untrusted suggestions. '// &
                'Check the live project and any supplied references before making the requested edits.'
        case('Geometry reviewer')
            text=review_scope
            brief=read_guidance('agents/geometry-reviewer.md')
            if(len_trim(brief)==0)brief='Identify geometric constraints, missing dimensions and checks for the lead.'
        case('Modeling planner')
            text=review_scope
            brief=read_guidance('agents/modeling-planner.md')
            if(len_trim(brief)==0)brief='Propose ordered native modeling operations, their dependencies and checks.'
        case default
            brief=''
        end select
        if(len_trim(brief)>0)then
            if(len(text)>0)text=text//lf//lf
            text=text//trim(brief)
        end if
    end function studio_assistant_instructions

    function studio_skill_index() result(catalog)
        type(QJsonArray) :: catalog
        type(QJsonObject) :: item
        character(:),allocatable :: markdown,title,description,id
        integer :: i

        catalog=QJsonArray()
        do i=1,size(skill_ids)
            id=trim(skill_ids(i))
            markdown=studio_skill_text(id)
            if(len_trim(markdown)==0)cycle
            title=guide_field(markdown,'# ')
            description=guide_field(markdown,'description:')
            item=QJsonObject()
            if(len(title)==0)title=id
            call item%insert('id',id)
            call item%insert('title',title)
            call item%insert('description',description)
            call catalog%append(item)
            call item%delete()
        end do
    end function studio_skill_index

    function studio_skill_text(id) result(markdown)
        character(*),intent(in) :: id
        character(:),allocatable :: markdown
        integer :: index

        markdown=''
        index=findloc(skill_ids,id,dim=1)
        if(index>0)markdown=read_guidance('skills/'//trim(skill_ids(index))//'/SKILL.md')
    end function studio_skill_text

    function read_guidance(relative) result(text)
        character(*),intent(in) :: relative
        character(:),allocatable :: text,executable,project_root
        integer :: separator,root_length,status

        text=''
        executable=resolved_file_path(QCoreApplication_applicationFilePath())
        separator=scan(executable,'/',back=.true.)
        if(separator>0)text=read_text(executable(:separator)//installed_guidance//relative,max_guide_bytes)
        if(len_trim(text)>0)return

        call get_environment_variable('PIXI_PROJECT_ROOT',length=root_length,status=status)
        if(status/=0.or.root_length<=0)return
        allocate(character(root_length)::project_root)
        call get_environment_variable('PIXI_PROJECT_ROOT',value=project_root(:),status=status)
        if(status/=0.or.len_trim(project_root)==0)return
        project_root=canonical_project_folder(project_root)
        if(len(project_root)==0)return
        if(index(executable,project_root//'/build/')/=1)return
        text=read_text(project_root//'/assistant/'//relative,max_guide_bytes)
    end function read_guidance

    function guide_field(markdown,prefix) result(value)
        character(*),intent(in) :: markdown,prefix
        character(:),allocatable :: value
        integer :: first,last,next

        value=''
        first=1
        do while(first<=len(markdown))
            next=index(markdown(first:),lf)
            last=len(markdown)
            if(next>0)last=first+next-2
            if(last-first+1>=len(prefix))then
                if(markdown(first:first+len(prefix)-1)==prefix)then
                    if(last>=first)then
                        if(markdown(last:last)==achar(13))last=last-1
                    end if
                    value=trim(adjustl(markdown(first+len(prefix):last)))
                    return
                end if
            end if
            first=last+2
        end do
    end function guide_field
end module studio_assistant_guidance
