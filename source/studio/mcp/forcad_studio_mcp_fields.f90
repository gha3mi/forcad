! Mesh sets and result fields share the document and its revision checks with the native editors.
module forcad_studio_mcp_fields
    use qt, only: QJsonArray, QJsonObject
    use forcad_core, only: analysis_data, diagnostic, rk
    use forcad_studio_document, only: attach_project, project_document
    use forcad_studio_labels, only: integer_text
    use forcad_studio_mcp_arguments, only: bounded_integer, insert_numbers, integer_array_arg, number_arg, only_fields, optional_boolean
    use forcad_studio_mcp_inspection, only: default_scene_page, max_scene_page, describe_diagnostic, &
        revision_text, append_selection_target
    use forcad_studio_mcp_selection, only: read_target
    use forcad_studio_selection, only: selection_target_t, selection_mesh
    use forcad_studio_state, only: studio_t
    use forcad_studio_simulation, only: simulation_status,sync_simulation
    use forcad_studio_simulation_controls, only: simulation_context
    use forcad_studio_command_registry, only: commands,command_index,command_context,command_available
    use forcad_studio_commands, only: simulation_manual_command
    use forcad_studio_ui, only: refresh_inspector, sync_controls, invoke_command
    use forcad_studio_viewport_mesh, only: set_workspace_field_view, set_workspace_time
    implicit none(type, external)
    private
    public :: inspect_analysis, edit_set, set_field_view, probe_field
    public :: inspect_simulation, validate_simulation, set_simulation

contains

    subroutine inspect_simulation(s,result)
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(inout) :: result
        type(QJsonObject) :: target
        type(QJsonArray) :: items
        integer :: i

        associate(session=>s%simulation)
            call result%insert('connected',session%connected)
            call result%insert('allow_assistant',session%connected.and.session%allow_assistant)
            call result%insert('status',simulation_status(s))
            call result%insert('running',session%running)
            call result%insert('pending',session%requested)
            call result%insert('available',session%available)
            if(.not.session%connected)return
            call result%insert('generation',revision_text(s%simulation%generation))
            i=command_index(simulation_manual_command+session%policy)
            call result%insert('policy',trim(commands(i)%op))
            call result%insert('input_count',size(session%inputs))
            if(session%missing.or.session%inputs(1)%revision<0)return
            items=QJsonArray()
            call append_selection_target(items,session%inputs(1)%item)
            target=items%objectAt(0)
            call result%insert('target',target)
            call target%delete()
            call items%delete()
        end associate
    end subroutine

    ! Validate before review and again at dispatch. A connection or completed
    ! result may have changed without advancing the design revision.
    subroutine validate_simulation(s,args,error,command)
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(in) :: args
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(out) :: command
        type(command_context) :: context
        character(:),allocatable :: expected,actual
        integer :: i

        call simulation_context(s,context)
        error='The host must connect a solver and allow Assistant control for this project.'
        if(s%home_active.or..not.context%solver_connected.or..not.context%solver_permitted)return
        expected=args%stringValue('generation')
        actual=revision_text(s%simulation%generation)
        error='The simulation changed. Inspect its current generation before requesting another action.'
        if(len(expected)/=len(actual).or.expected/=actual)return
        error='This simulation action is unavailable. Check inspect_simulation for the current state.'
        i=command_index('simulation.'//args%stringValue('action'))
        if(i==0)return
        if(commands(i)%route/='set_simulation'.or..not.command_available(commands(i),context))return
        if(present(command))command=commands(i)%id
        error=''
    end subroutine

    subroutine set_simulation(s,args,result,error)
        type(studio_t), intent(inout), target :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: failure
        integer :: command

        call sync_simulation(s)
        call validate_simulation(s,args,error,command)
        if(len(error)>0)return
        call invoke_command(s,command,failure)
        if(len(failure)>0)then
            ! Keep external solver diagnostics local. They can contain input data and paths.
            error='Simulation request failed. Check the simulation status and the local Studio diagnostics.'
            return
        end if
        call inspect_simulation(s,result)
    end subroutine

    logical function analysis_target(s,args,result,item,error) result(valid)
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        type(selection_target_t), intent(out) :: item
        character(:), allocatable, intent(out) :: error
        type(QJsonObject) :: target

        target=args%objectValue('target')
        valid=read_target(s,target,item)
        if(valid)valid=item%is_whole()
        if(valid.and.item%category==selection_mesh)valid=s%document%mesh_valid(item%id)
        error='Choose a current mesh or IGA source. Inspect the scene again after remeshing.'
        if(valid)then
            call result%insert('target',target)
            error=''
        end if
        call target%delete()
    end function analysis_target

    subroutine result_page(args,result,total,first,last)
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        integer, intent(in) :: total
        integer, intent(out) :: first,last
        integer :: offset,limit

        offset=min(total,bounded_integer(args,'offset',0,huge(1),fallback=0))
        limit=bounded_integer(args,'limit',1,max_scene_page,fallback=default_scene_page)
        last=offset+min(total-offset,limit)
        first=offset+1
        call result%insert('count',total)
        call result%insert('next_offset',last)
        call result%insert('has_more',last<total)
    end subroutine result_page

    subroutine describe_field(data,i,row)
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: i
        type(QJsonObject), intent(inout) :: row

        call row%insert('name',data%field_name(i))
        call row%insert('location',trim(data%field_location(i)))
        call row%insert('unit',data%field_unit(i))
        call row%insert('components',data%components(i))
        call row%insert('rows',data%entity_count(data%field_location(i)))
        call row%insert('transient',data%is_transient(i))
        if(data%is_transient(i))then
            call row%insert('steps',data%step_count())
            call row%insert('time_unit','s')
            if(data%step_count()>0)then
                call row%insert('first_time',data%step_time(1))
                call row%insert('last_time',data%step_time(data%step_count()))
            end if
        end if
    end subroutine describe_field

    subroutine describe_set(data,i,row)
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: i
        type(QJsonObject), intent(inout) :: row

        call row%insert('name',data%set_name(i))
        call row%insert('location',trim(data%set_location(i)))
        call row%insert('size',data%set_size(i))
    end subroutine describe_set

    ! Listing fields never scans their values. Compute a range only on an explicit request.
    subroutine inspect_analysis(s,tool,args,result,error)
        type(studio_t), intent(in) :: s
        character(*), intent(in) :: tool
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(selection_target_t) :: item
        type(QJsonObject) :: row
        type(QJsonArray) :: page
        integer :: i,j,n,k,first,last,component
        character(:), allocatable :: name,key
        logical :: fields
        real(rk) :: lower,upper

        if(.not.analysis_target(s,args,result,item,error))return
        fields=tool=='inspect_fields'
        key=trim(merge('fields','sets  ',fields))
        k=s%document%field_index(item)
        name=args%stringValue('name')
        n=0
        if(k>0)then
            associate(data=>s%document%fields%entries(k)%data)
                n=merge(data%field_count(),data%set_count(),fields)
            end associate
        end if
        if(fields.and.n>0)call describe_playback(s,item,result)
        if(args%contains('name'))then
            error='Unknown '//key//' entry. List the current names for this target first.'
            if(n==0)return
            associate(data=>s%document%fields%entries(k)%data)
                if(fields)then
                    i=data%field_id(name)
                    if(i==0)return
                    error='Supply a valid component or zero for magnitude. Omit paging when requesting a range.'
                    if(args%contains('offset').or.args%contains('limit'))return
                    component=bounded_integer(args,'component',0,data%components(i),fallback=merge(1,0,data%components(i)==1))
                    if(component<0)return
                    call describe_field(data,i,result)
                    associate(t=>s%document%timeline)
                        if(t%ready.and.t%index==k.and.s%document%field_visible())then
                            call t%frame%range(i,component,lower,upper)
                        else
                            call data%range(i,component,lower,upper)
                        end if
                    end associate
                    call result%insert('component',component)
                    call result%insert('minimum',lower)
                    call result%insert('maximum',upper)
                else
                    i=data%set_id(name)
                    if(i==0)return
                    call describe_set(data,i,result)
                    call result_page(args,result,data%set_size(i),first,last)
                    page=QJsonArray()
                    do j=first,last
                        call page%append(data%set_member(i,j))
                    end do
                    call result%insert('ids',page)
                    call page%delete()
                    if(data%set_location(i)=='side')then
                        page=QJsonArray()
                        do j=first,last
                            call page%append(data%set_side(i,j))
                        end do
                        call result%insert('sides',page)
                        call page%delete()
                    end if
                end if
            end associate
            error=''
            return
        end if
        if(args%contains('component'))then
            error='Choose a named field before requesting a component.'
            return
        end if
        call result_page(args,result,n,first,last)
        page=QJsonArray()
        do i=first,last
            row=QJsonObject()
            associate(data=>s%document%fields%entries(k)%data)
                if(fields)then
                    call describe_field(data,i,row)
                else
                    call describe_set(data,i,row)
                end if
            end associate
            call page%append(row)
            call row%delete()
        end do
        call result%insert(key,page)
        call page%delete()
        call result%insert('summary',integer_text(n)//' '//key)
    end subroutine inspect_analysis

    subroutine edit_set(s,args,result,error)
        type(studio_t), intent(inout), target :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(project_document), target :: project
        type(selection_target_t) :: item
        character(:), allocatable :: action,name
        integer, allocatable :: ids(:),sides(:)

        if(.not.analysis_target(s,args,result,item,error))return
        call attach_project(project,s%document)
        action=args%stringValue('action')
        name=args%stringValue('name')
        error='Use a set name and the arguments for one action only.'
        select case(action)
        case('add','update')
            if(args%contains('new_name').or.(args%contains('location').neqv.(action=='add')))return
            error='Use one-based member IDs. For sides give a matching local side for every cell.'
            if(.not.integer_array_arg(args,'ids',ids,1,huge(1),huge(1)))return
            if(args%contains('sides'))then
                if(.not.integer_array_arg(args,'sides',sides,size(ids),size(ids),6))return
            end if
            if(action=='add')then
                call project%add_set(item,name,args%stringValue('location'),ids,sides)
            else
                call project%update_set(item,name,ids,sides)
            end if
        case('rename')
            if(.not.only_fields(args,'|target|action|name|new_name|').or..not.args%contains('new_name'))return
            call project%rename_set(item,name,args%stringValue('new_name'))
        case('remove')
            if(.not.only_fields(args,'|target|action|name|'))return
            call project%remove_set(item,name)
        case default
            return
        end select
        call describe_diagnostic(result,project%err,error)
        if(len(error)>0)return
        call result%insert('name',args%stringValue('new_name',name))
        call result%insert('summary','Named set · '//args%stringValue('new_name',name))
        call refresh_inspector(s)
    end subroutine edit_set

    logical function displayed_source(s,item) result(current)
        type(studio_t), intent(in) :: s
        type(selection_target_t), intent(in) :: item
        associate(target=>s%document%field_view%target)
            current=target%category==item%category.and.target%id==item%id.and.target%rank==item%rank.and.s%document%field_visible()
        end associate
    end function displayed_source

    subroutine describe_playback(s,item,result)
        type(studio_t), intent(in) :: s
        type(selection_target_t), intent(in) :: item
        type(QJsonObject), intent(inout) :: result
        type(QJsonObject) :: state

        if(.not.s%document%timeline%ready.or..not.displayed_source(s,item))return
        associate(t=>s%document%timeline)
            state=QJsonObject()
            call state%insert('name',s%document%field_view%name)
            call state%insert('step',t%step)
            call state%insert('time',t%time)
            call state%insert('time_unit','s')
            call state%insert('speed',t%speed)
            call state%insert('playing',t%playing)
            call state%insert('interpolate',t%interpolate)
            call state%insert('loop',t%loop)
            call state%insert('follow',t%follow)
            call state%insert('live',t%live)
            call state%insert('global_range',t%global_range)
            call result%insert('playback',state)
            call state%delete()
        end associate
    end subroutine describe_playback

    subroutine change_playback(s,item,args,result,error)
        type(studio_t), intent(inout), target :: s
        type(selection_target_t), intent(in) :: item
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(diagnostic) :: issue
        integer, allocatable :: step
        real(rk), allocatable :: time,speed
        logical, allocatable :: playing,interpolate,loop,follow,global_range

        error='Use action playback with the displayed target and field name.'
        if(args%stringValue('action')/='playback'.or..not.displayed_source(s,item))return
        if(args%stringValue('name')/=s%document%field_view%name)return
        error='Use a step or time and playback options only. Edit the field display separately.'
        if(.not.only_fields(args,'|target|name|action|step|time|speed|playing|interpolate|loop|follow|global_range|'))return
        if(args%size()<=3.or.(args%contains('step').and.args%contains('time')))return
        if(args%contains('step'))then
            step=bounded_integer(args,'step',1,huge(1))
            if(step<1)return
        end if
        if(args%contains('time'))then
            allocate(time)
            if(.not.number_arg(args,'time',time))return
        end if
        if(args%contains('speed'))then
            allocate(speed)
            if(.not.number_arg(args,'speed',speed))return
        end if
        if(.not.optional_boolean(args,'playing').or..not.optional_boolean(args,'interpolate').or. &
            .not.optional_boolean(args,'loop').or..not.optional_boolean(args,'follow').or..not.optional_boolean(args,'global_range'))return
        if(args%contains('playing'))playing=args%boolValue('playing')
        if(args%contains('interpolate'))interpolate=args%boolValue('interpolate')
        if(args%contains('loop'))loop=args%boolValue('loop')
        if(args%contains('follow'))follow=args%boolValue('follow')
        if(args%contains('global_range'))global_range=args%boolValue('global_range')
        call set_workspace_time(s,issue,step=step,time=time,speed=speed,playing=playing,interpolate=interpolate, &
            loop=loop,follow=follow,global_range=global_range)
        call describe_diagnostic(result,issue,error)
    end subroutine change_playback

    subroutine set_field_view(s,args,result,error)
        type(studio_t), intent(inout), target :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(selection_target_t) :: item
        type(selection_target_t),allocatable :: mesh
        type(diagnostic) :: issue
        character(:), allocatable :: name
        integer, allocatable :: component
        real(rk), allocatable :: lower,upper
        real(rk) :: scale

        if(.not.analysis_target(s,args,result,item,error))return
        name=args%stringValue('name')
        if(args%contains('action'))then
            call change_playback(s,item,args,result,error)
        else
            error='Use action playback for time controls. A global range cannot have fixed bounds.'
            if(.not.only_fields(args,'|target|name|component|mesh_id|palette|lower|upper|deformation|scale|global_range|'))return
            if(.not.optional_boolean(args,'global_range'))return
            if(args%boolValue('global_range').and.args%contains('lower'))return
            error='Use a mesh field. Supply both range bounds or neither, and scale only with a deformation field.'
            if(len(name)==0.and.args%size()/=2)return
            if(args%contains('mesh_id'))then
                allocate(mesh)
                call mesh%mesh(bounded_integer(args,'mesh_id',1,huge(1)))
            end if
            if(args%contains('lower').neqv.args%contains('upper'))return
            if(args%contains('lower'))then
                allocate(lower,upper)
                if(.not.number_arg(args,'lower',lower))return
                if(.not.number_arg(args,'upper',upper))return
            end if
            if(args%contains('component'))component=bounded_integer(args,'component',0,huge(1))
            scale=1.0_rk
            if(args%contains('scale'))then
                if(len(args%stringValue('deformation'))==0)return
                if(.not.number_arg(args,'scale',scale))return
            end if
            call set_workspace_field_view(s,item,name,component,args%stringValue('palette','viridis'),lower,upper, &
                args%stringValue('deformation'),scale,issue,mesh,global_range=args%boolValue('global_range'))
            call describe_diagnostic(result,issue,error)
        end if
        if(len(error)>0)return
        call describe_playback(s,item,result)
        call result%insert('enabled',s%document%field_visible())
        if(s%document%field_visible())then
            associate(view=>s%document%field_view)
                call result%insert('name',view%name)
                call result%insert('mesh_id',view%mesh)
                call result%insert('component',view%component)
                call result%insert('palette',view%palette)
                call result%insert('lower',view%lower)
                call result%insert('upper',view%upper)
                call result%insert('automatic',view%automatic)
                call result%insert('deformation',view%deformation)
                call result%insert('scale',view%scale)
            end associate
        end if
        if(.not.args%contains('action'))then
            call refresh_inspector(s)
            call sync_controls(s)
        end if
    end subroutine set_field_view

    subroutine probe_field(s,args,result,error)
        type(studio_t), intent(inout), target :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(project_document), target :: project
        type(selection_target_t) :: item
        real(rk), allocatable :: values(:),times(:)
        character(:), allocatable :: name
        integer :: row,k,first,last,i,n,id,component
        type(QJsonArray) :: memberships
        character(11) :: location

        if(.not.analysis_target(s,args,result,item,error))return
        call attach_project(project,s%document)
        name=args%stringValue('name')
        row=bounded_integer(args,'row',1,huge(1))
        error='Use history=true with a component index or zero for magnitude.'
        if(.not.optional_boolean(args,'history'))return
        if(.not.args%boolValue('history').and.args%contains('component'))return
        call project%probe_field(item,name,row,values)
        call describe_diagnostic(result,project%err,error)
        if(len(error)>0)return
        k=s%document%field_index(item)
        associate(data=>s%document%fields%entries(k)%data)
            id=data%field_id(name)
            call describe_field(data,id,result)
            call result%insert('row',row)
            call describe_playback(s,item,result)
            if(args%boolValue('history'))then
                error='Choose a recorded field and valid component or zero for magnitude.'
                if(.not.data%is_transient(id).or.data%step_count()==0)return
                component=bounded_integer(args,'component',0,data%components(id),fallback=merge(1,0,data%components(id)==1))
                if(component<0)return
                call result_page(args,result,data%step_count(),first,last)
                if(first<=last)then
                    call data%history(name,row,times,values,component,first=first,last=last)
                    if(size(times)/=last-first+1)return
                else
                    allocate(times(0))
                    deallocate(values)
                    allocate(values(0))
                end if
                call result%insert('component',component)
                call insert_numbers(result,'times',times)
                call insert_numbers(result,'values',values)
                error=''
            else
                call result_page(args,result,size(values),first,last)
                call insert_numbers(result,'values',values(first:last))
            end if
            if(args%boolValue('include_sets'))then
                location=data%field_location(id)
                n=0
                memberships=QJsonArray()
                do i=1,data%set_count()
                    if(data%set_location(i)/=location.and..not.(location=='cell'.and.data%set_location(i)=='side'))cycle
                    if(.not.data%in_set(i,row))cycle
                    n=n+1
                    if(n<=max_scene_page)call memberships%append(data%set_name(i))
                end do
                call result%insert('sets',memberships)
                call result%insert('set_count',n)
                call memberships%delete()
            end if
        end associate
    end subroutine probe_field

end module forcad_studio_mcp_fields
