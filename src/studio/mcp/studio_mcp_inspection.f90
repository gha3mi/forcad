module studio_mcp_inspection
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QJsonObject, QJsonArray
    use studio_diagnostics, only: studio_diagnostic_summary
    use studio_document, only: document_mesh_freshness,mesh_current,mesh_freshness_label,mesh_freshness_hint
    use studio_edit_history, only: document_undo_stamp, document_can_redo
    use studio_mcp_arguments, only: only_fields, bounded_integer, vector_arg
    use studio_multipatch_collection, only: count_multipatches,multipatch_validation_current
    use studio_multipatch_controls, only: multipatch_controls_t, read_document_multipatch_controls
    use studio_geometry_operations, only: read_geometry_target
    use studio_measurements, only: measure_document_selection, measurement_t, measurement_label, measurement_unit, measurement_warning
    use studio_scene, only: project_patch_exists, project_geometry_targets, studio_scene_is_visible, get_studio_material
    use studio_selection, only: selection_target_t, selection_patch, selection_assembly, selection_control, selection_mesh
    use studio_single_patch, only: patch_inspection, single_patch_name, single_patch_revision, &
        read_patch_inspection,patch_projection,project_single_patch,single_patch_link,single_patch_lineage
    use studio_link_recipe_types, only: linked_recipe_t
    use studio_problem_scan, only: studio_problem_t,scan_studio_problems
    use studio_problem_navigation, only: focus_problem_interface
    use studio_link_report, only: studio_link_row,scan_patch_links,link_state_label,link_operation_label
    use studio_state, only: studio_t, dp, studio_mesh_count, studio_mesh_source_group
    use studio_units, only: unit_symbol
    use studio_viewport_scene, only: pick_face, pick_edge, pick_vertex
    use studio_workspace_selection, only: primary_workspace_target, selection_measurement_targets
    implicit none(type, external)
    private

    public :: inspect_scene, inspect_patch, inspect_assembly, measure_geometry, describe_selection, describe_probe, query_closest_point
    public :: patch_identity, assembly_identity, mesh_identity, active_rank, patch_kind, revision_text,inspect_problems
    public :: focus_join_problem

    integer, parameter, public :: default_scene_page=64, max_scene_page=128
    integer, parameter :: inline_member_count=16
    character(8), parameter :: rank_names(3)=[character(8)::'curve','surface','volume']
    character(6), parameter :: interface_feature_name(3)=[character(6)::'vertex','edge','face']

contains

    subroutine inspect_scene(s,result,offset,limit,scope)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        integer,intent(in) :: offset,limit
        character(*),intent(in) :: scope
        type(QJsonObject) :: item
        type(QJsonArray) :: objects,assemblies,meshes
        integer,allocatable :: targets(:,:)
        integer :: i,kind,id,total,count,last
        character(:),allocatable :: diagnostic

        total=0
        call result%insert('project_open',.not.s%home_active)
        call result%insert('unit',unit_name(s%document%model_unit))
        call result%insert('document_revision',revision_text(s%document%document_revision))
        if(scope=='all'.or.scope=='objects')then
            objects=QJsonArray()
            count=0
            if(.not.s%home_active)then
                targets=project_geometry_targets(s%document%show_templates,patches=s%document%patches)
                count=size(targets,2)
                do i=min(offset,count)+1,page_end(offset,limit,count)
                    item=patch_identity(s,targets(1,i),targets(2,i))
                    call objects%append(item)
                    call item%delete()
                end do
            end if
            call result%insert('objects',objects)
            call objects%delete()
            call result%insert('object_count',count)
            total=count
        end if
        if(scope=='all'.or.scope=='assemblies')then
            assemblies=QJsonArray()
            count=0
            if(.not.s%home_active)count=count_multipatches(s%document%multipatches)
            do id=min(offset,count)+1,page_end(offset,limit,count)
                item=assembly_identity(s,id,summary=.true.)
                call assemblies%append(item)
                call item%delete()
            end do
            call result%insert('assemblies',assemblies)
            call assemblies%delete()
            call result%insert('assembly_count',count)
            total=max(total,count)
        end if
        if(scope=='all'.or.scope=='meshes')then
            meshes=QJsonArray()
            count=0
            if(.not.s%home_active)count=studio_mesh_count(s)
            do id=min(offset,count)+1,page_end(offset,limit,count)
                item=mesh_identity(s,id,summary=.true.)
                call meshes%append(item)
                call item%delete()
            end do
            call result%insert('meshes',meshes)
            call meshes%delete()
            call result%insert('mesh_count',count)
            total=max(total,count)
        end if
        if(scope=='all')then
            call describe_selection(s,result,offset=offset,limit=limit)
            total=max(total,result%intValue('selected_count'))
        end if
        last=page_end(offset,limit,total)
        call result%insert('offset',offset)
        call result%insert('next_offset',last)
        call result%insert('has_more',last<total)
        if(scope=='all'.and..not.s%home_active)then
            kind=active_rank(s)
            if(kind>0)call describe_probe(s,kind,result)
            call result%insert('undo_available',document_undo_stamp(s%document)>0_int64)
            call result%insert('redo_available',document_can_redo(s%document))
            diagnostic=studio_diagnostic_summary(s)
            if(len(diagnostic)>0)call result%insert('diagnostic',diagnostic)
        end if
    end subroutine inspect_scene

    integer function page_end(offset,limit,total) result(last)
        integer,intent(in) :: offset,limit,total
        integer :: first

        first=min(offset,total)
        last=first+min(limit,total-first)
    end function page_end

    subroutine describe_selection(s,result,offset,limit)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        integer,optional,intent(in) :: offset,limit
        type(QJsonObject) :: selection
        type(QJsonArray) :: selected
        type(selection_target_t) :: target
        integer :: i,first,page,total
        logical :: shared_controls,paged

        first=0
        page=huge(0)
        total=0
        paged=present(limit)
        if(present(offset))first=offset
        if(present(limit))page=limit
        selected=QJsonArray()
        if(.not.s%home_active)then
            shared_controls=s%selected_multipatch>0.and.s%shared_controls%valid.and.s%selected_control>0
            if(shared_controls.and.allocated(s%selected_shared_controls))then
                total=size(s%selected_shared_controls)
                do i=min(first,total)+1,page_end(first,page,total)
                    target=selection_target_t(selection_assembly,s%selected_multipatch,item=s%selected_shared_controls(i))
                    call append_selection_target(selected,target)
                end do
            else if(shared_controls)then
                total=1
                target=selection_target_t(selection_assembly,s%selected_multipatch,item=s%selected_control)
                if(first==0)call append_selection_target(selected,target)
            else if(allocated(s%selection%items))then
                total=s%selection%count()
                do i=min(first,total)+1,page_end(first,page,total)
                    call append_selection_target(selected,s%selection%items(i))
                end do
            else
                target=primary_workspace_target(s)
                if(target%id>0)then
                    total=1
                    if(first==0)call append_selection_target(selected,target)
                end if
            end if
        end if
        if(paged)call result%insert('selected_count',total)
        call result%insert('selected_items',selected)
        call selected%delete()
        if(s%home_active)then
            call result%insertNull('selection')
            return
        end if
        if(s%selected_mesh>0)then
            selection=mesh_identity(s,s%selected_mesh,summary=paged)
        else if(s%selected_multipatch>0)then
            selection=assembly_identity(s,s%selected_multipatch,summary=paged)
        else if(s%live_scene%valid)then
            selection=patch_identity(s,s%entity_kind,s%live_scene%variant)
        else
            call result%insertNull('selection')
            return
        end if
        call result%insert('selection',selection)
        call selection%delete()
    end subroutine describe_selection

    subroutine append_selection_target(items,target)
        type(QJsonArray), intent(inout) :: items
        type(selection_target_t), intent(in) :: target
        type(QJsonObject) :: item
        character(:), allocatable :: kind,feature

        feature=''
        select case(target%category)
        case(selection_assembly)
            kind='assembly'
            if(target%item>0)feature='control'
        case(selection_mesh)
            kind='mesh'
            if(target%item>0)feature='cell'
        case(selection_patch,selection_control)
            if(target%rank<1.or.target%rank>size(rank_names))return
            kind=trim(rank_names(target%rank))
            if(target%category==selection_control)then
                feature='control'
            else
                select case(target%feature)
                case(pick_face); feature='face'
                case(pick_edge); feature='edge'
                case(pick_vertex); feature='vertex'
                case default; continue
                end select
            end if
        case default; return
        end select
        item=QJsonObject()
        call item%insert('kind',kind)
        call item%insert('id',target%id)
        if(len(feature)>0)then
            call item%insert('feature',feature)
            call item%insert('index',target%item)
            if(target%part>0)call item%insert('part',target%part)
        end if
        call items%append(item)
        call item%delete()
    end subroutine append_selection_target

    function patch_identity(s,kind,id) result(item)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,id
        type(QJsonObject) :: item
        type(QJsonArray) :: color
        integer :: rgb(3),opacity

        item=QJsonObject()
        call item%insert('kind',trim(rank_names(kind)))
        call item%insert('id',id)
        call item%insert('name',single_patch_name(kind,id,catalog=s%document%patches))
        call item%insert('visible',studio_scene_is_visible(s%document%scene,kind,id,catalog=s%document%patches))
        call get_studio_material(s%document%scene,kind,id,rgb,opacity)
        color=QJsonArray()
        call color%appendInts(rgb)
        call item%insert('rgb',color)
        call item%insert('opacity',opacity)
        call color%delete()
        call item%insert('revision',revision_text(single_patch_revision(kind,id,catalog=s%document%patches)))
    end function patch_identity

    function assembly_identity(s,id,summary) result(item)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        logical,optional,intent(in) :: summary
        type(QJsonObject) :: item
        type(QJsonArray) :: members
        integer :: i,j,visible,count_members
        logical :: include_members

        item=QJsonObject()
        associate(group=>s%document%multipatches%groups(id))
            call item%insert('kind','assembly')
            call item%insert('id',id)
            call item%insert('name',group%definition%name)
            call item%insert('patch_kind',trim(rank_names(group%definition%kind)))
            call item%insert('valid',group%validation%valid)
            visible=count([(studio_scene_is_visible(s%document%scene,group%definition%kind,group%definition%members(i),catalog=s%document%patches), &
                i=1,size(group%definition%members))])
            call item%insert('visible',visible>0)
            call item%insert('all_members_visible',visible==size(group%definition%members))
            count_members=size(group%definition%members)
            call item%insert('member_count',count_members)
            include_members=.true.
            if(present(summary))include_members=.not.summary.or.count_members<=inline_member_count
            if(include_members)then
                members=QJsonArray()
                call members%appendInts(group%definition%members)
                call item%insert('members',members)
                call members%delete()
            else
                call item%insert('members_in_inspect_assembly',.true.)
            end if
            if(group%validation%valid.and.allocated(group%revisions))then
                do i=1,size(group%definition%members)
                    j=group%definition%members(i)
                    if(single_patch_revision(group%definition%kind,j,catalog=s%document%patches)==group%revisions(i))cycle
                    call item%insert('valid',.false.)
                    call item%insert('diagnostic','A member changed since assembly validation.')
                    return
                end do
            end if
            if(allocated(group%validation%message))call item%insert('diagnostic',group%validation%message)
        end associate
    end function assembly_identity

    subroutine inspect_assembly(s,args,result,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item,join
        type(QJsonArray) :: joins,flip,derivatives
        integer :: id,offset,limit,total,last,i,control_offset,control_limit

        character(:),allocatable :: detail
        logical :: list_members,list_joins,list_controls

        error='Supply an assembly ID with summary, members, joins, controls or full detail.'
        if(.not.only_fields(args,'|id|detail|join_offset|join_limit|control_offset|control_limit|'))return
        id=bounded_integer(args,'id',1,count_multipatches(s%document%multipatches))
        offset=bounded_integer(args,'join_offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'join_limit',1,128,fallback=64)
        control_offset=bounded_integer(args,'control_offset',0,huge(1),fallback=0)
        control_limit=bounded_integer(args,'control_limit',1,128,fallback=64)
        if(id<1.or.min(offset,control_offset)<0.or.min(limit,control_limit)<1)return
        detail='summary'
        list_controls=args%contains('control_offset').or.args%contains('control_limit')
        if(list_controls.or.args%contains('join_offset').or.args%contains('join_limit'))detail='paged'
        if(args%contains('detail'))then
            detail=args%stringValue('detail')
            select case(detail)
            case('summary','members','joins','controls','full')
            case default
                return
            end select
        end if
        list_members=detail=='members'.or.detail=='full'.or.detail=='paged'
        list_joins=detail=='joins'.or.detail=='full'.or.detail=='paged'
        list_controls=detail=='controls'.or.detail=='full'.or.(detail=='paged'.and.list_controls)
        item=assembly_identity(s,id,summary=.not.list_members)
        call result%insert('assembly',item)
        call item%delete()
        total=0
        if(allocated(s%document%multipatches%groups(id)%definition%joins))total=size(s%document%multipatches%groups(id)%definition%joins)
        call result%insert('join_count',total)
        error=''
        if(list_controls)call describe_assembly_controls(s,id,control_offset,control_limit,result,error)
        if(.not.list_joins.or.len(error)>0)return
        joins=QJsonArray()
        associate(definition=>s%document%multipatches%groups(id)%definition)
            last=page_end(offset,limit,total)
            do i=min(offset,total)+1,last
                associate(spec=>definition%joins(i))
                    join=QJsonObject()
                    flip=QJsonArray()
                    call flip%append(spec%flip(1))
                    call flip%append(spec%flip(2))
                    call join%insert('patch_a',spec%patch_a)
                    call join%insert('side_a',spec%side_a)
                    call join%insert('patch_b',spec%patch_b)
                    call join%insert('side_b',spec%side_b)
                    call join%insert('continuity',spec%continuity)
                    call join%insert('geometric',spec%geometric)
                    call join%insert('reverse',spec%reverse)
                    call join%insert('swap',spec%swap)
                    call join%insert('flip',flip)
                    if(spec%continuity>0.and.allocated(spec%reparameterization))then
                        derivatives=QJsonArray()
                        call derivatives%appendDoubles(spec%reparameterization)
                        call join%insert('reparameterization',derivatives)
                        call derivatives%delete()
                    end if
                    call joins%append(join)
                    call flip%delete()
                    call join%delete()
                end associate
            end do
        end associate
        call result%insert('joins',joins)
        call result%insert('next_join_offset',last)
        call result%insert('joins_have_more',last<total)
        call joins%delete()
    end subroutine inspect_assembly

    subroutine describe_assembly_controls(s,id,offset,limit,result,error)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id,offset,limit
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(multipatch_controls_t) :: controls
        type(QJsonArray) :: items,position
        type(QJsonObject) :: item
        integer :: first,last,count,i

        call read_document_multipatch_controls(s%document,id,controls)
        error=controls%message
        if(.not.controls%valid)return
        count=size(controls%weights)
        first=min(offset,count)
        last=first+min(limit,count-first)
        items=QJsonArray()
        do i=first+1,last
            item=QJsonObject()
            position=QJsonArray()
            call position%appendDoubles(controls%points(:,i))
            call item%insert('point',i)
            call item%insert('position',position)
            call item%insert('weight',controls%weights(i))
            call item%insert('copies',controls%copies(i))
            call items%append(item)
            call position%delete()
            call item%delete()
        end do
        call result%insert('controls',items)
        call result%insert('control_count',count)
        call result%insert('control_offset',first)
        call result%insert('next_control_offset',last)
        call result%insert('controls_have_more',last<count)
        call result%insert('unit',unit_name(s%document%model_unit))
        call items%delete()
    end subroutine describe_assembly_controls

    subroutine measure_geometry(s,args,result,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(selection_target_t),allocatable :: targets(:)
        character(:),allocatable :: kind_name,name
        integer,allocatable :: members(:)
        integer :: kind,rank,patch,assembly,id,i

        error='Open a project before measuring geometry.'
        if(s%home_active)return
        error='Measure the selection, or supply an available patch or assembly kind and ID.'
        if(.not.only_fields(args,'|kind|id|'))return
        name='Selection'
        if(args%isEmpty())then
            targets=selection_measurement_targets(s)
            if(size(targets)==1)name=single_patch_name(targets(1)%rank,targets(1)%id,catalog=s%document%patches)
        else
            kind_name=args%stringValue('kind')
            id=bounded_integer(args,'id',1,huge(1))
            if(id<1)return
            kind=0
            patch=0
            assembly=0
            if(kind_name=='assembly')then
                assembly=id
            else
                kind=patch_kind(kind_name)
                if(kind==0)return
                if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
                patch=id
            end if
            call read_geometry_target(s%document,kind,patch,assembly,rank,members,name)
            targets=[(selection_target_t(selection_patch,members(i),rank),i=1,size(members))]
        end if
        call measure_items(s,targets,name,result,error)
    end subroutine measure_geometry

    subroutine measure_items(s,targets,name,result,error)
        type(studio_t), intent(in) :: s
        type(selection_target_t), intent(in) :: targets(:)
        character(*), intent(in) :: name
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(QJsonArray) :: measurements
        type(QJsonObject) :: item
        type(measurement_t) :: values(3)
        integer :: rank

        error='Select a curve, edge, surface, face, volume, or assembly to measure.'
        if(size(targets)==0)return
        call measure_document_selection(s%document,targets,values)
        if(all(values%count==0))return
        do rank=1,3
            if(values(rank)%count==0)cycle
            error=values(rank)%error
            if(len(error)>0)return
        end do
        measurements=QJsonArray()
        do rank=1,3
            if(values(rank)%count==0)cycle
            item=QJsonObject()
            call write_measurement(s,rank,values(rank),item)
            call measurements%append(item)
            call item%delete()
        end do
        call result%insert('name',name)
        call result%insert('measurements',measurements)
        call measurements%delete()
        if(count(values%count>0)==1)then
            rank=findloc(values%count>0,.true.,dim=1)
            call write_measurement(s,rank,values(rank),result)
        end if
    end subroutine measure_items

    subroutine write_measurement(s,rank,value,result)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: rank
        type(measurement_t), intent(in) :: value
        type(QJsonObject), intent(inout) :: result
        character(:),allocatable :: warning

        call result%insert('quantity',measurement_label(rank))
        call result%insert('value',value%value)
        call result%insert('unit',measurement_unit(s%document,rank))
        warning=measurement_warning(value)
        if(len(warning)>0)call result%insert('warning',warning)
    end subroutine write_measurement

    function mesh_identity(s,id,summary) result(item)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        logical,optional,intent(in) :: summary
        type(QJsonObject) :: item
        type(QJsonArray) :: counts,parts
        type(QJsonObject) :: patch
        integer :: part,freshness
        logical :: include_parts

        item=QJsonObject()
        associate(mesh=>s%document%meshes(id))
            call item%insert('kind','mesh')
            call item%insert('id',id)
            call item%insert('name',mesh%name)
            call item%insert('visible',mesh%visible)
            freshness=document_mesh_freshness(s%document,id)
            call item%insert('valid',freshness==mesh_current)
            call item%insert('freshness',mesh_freshness_label(freshness))
            if(freshness/=mesh_current)call item%insert('freshness_hint',mesh_freshness_hint(freshness))
            call item%insert('conforming',allocated(mesh%connected_cells))
            call item%insert('nodes',mesh%nodes)
            call item%insert('elements',mesh%elements)
            call item%insert('source_patch',mesh%variant)
            call item%insert('source_assembly',studio_mesh_source_group(s,id))
            call item%insert('source_kind',trim(rank_names(mesh%kind)))
            counts=QJsonArray()
            call counts%appendInts(mesh%samples(:mesh%kind)-1)
            call item%insert('cells',counts)
            call counts%delete()
            call item%insert('per_patch_sizing',mesh%per_patch_sizing)
            if(mesh%target_size>0.0_dp)then
                call item%insert('target_size',real(mesh%target_size,dp))
                call item%insert('synchronize',mesh%synchronize)
            end if
            if(.not.allocated(mesh%parts))return
            if(mesh%per_patch_sizing.or.any([(any(mesh%parts(part)%samples(:mesh%kind)/=mesh%samples(:mesh%kind)),part=1,size(mesh%parts))]))then
                include_parts=.true.
                if(present(summary))include_parts=.not.summary.or.size(mesh%parts)<=8
                if(.not.include_parts)then
                    call item%insert('patch_cell_count',size(mesh%parts))
                    call item%insert('patch_cells_in_select',.true.)
                    return
                end if
                parts=QJsonArray()
                do part=1,size(mesh%parts)
                    patch=QJsonObject()
                    counts=QJsonArray()
                    call counts%appendInts(mesh%parts(part)%samples(:mesh%kind)-1)
                    call patch%insert('patch_id',mesh%parts(part)%variant)
                    call patch%insert('cells',counts)
                    call parts%append(patch)
                    call counts%delete()
                    call patch%delete()
                end do
                call item%insert('patch_cells',parts)
                call parts%delete()
            end if
        end associate
    end function mesh_identity

    subroutine inspect_problems(s,args,result,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(studio_problem_t),allocatable :: rows(:)
        type(QJsonArray) :: page,boundaries
        type(QJsonObject) :: row,member
        integer :: i,j,offset,limit,total,count
        integer(int64) :: signature
        character(:),allocatable :: kind,revision

        error='Use a nonnegative offset and a limit from 1 to 128.'
        if(.not.only_fields(args,'|offset|limit|report_revision|'))return
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,max_scene_page,fallback=default_scene_page)
        if(offset<0.or.limit<1)return
        allocate(rows(limit))
        call scan_studio_problems(s%document,offset,rows,total,count,signature)
        revision=revision_text(s%document%document_revision)//'/'//revision_text(document_undo_stamp(s%document))//'/'// &
            revision_text(signature)
        if(offset>0.or.args%contains('report_revision'))then
            error='The problem list changed or no revision was supplied. Restart at offset 0.'
            if(args%stringValue('report_revision')/=revision)return
        end if
        call result%insert('report_revision',revision)
        page=QJsonArray()
        do i=1,count
            associate(issue=>rows(i))
                select case(issue%target%category)
                case(selection_patch)
                    kind=trim(rank_names(issue%target%rank))
                case(selection_assembly)
                    kind='assembly'
                case(selection_mesh)
                    kind='mesh'
                case default
                    cycle
                end select
                row=QJsonObject()
                call row%insert('kind',kind)
                call row%insert('id',issue%target%id)
                call row%insert('name',issue%name)
                call row%insert('code',issue%code)
                call row%insert('message',issue%detail)
                if(issue%interface>0)call row%insert('interface',issue%interface)
                if(all(issue%boundaries%id>0))then
                    boundaries=QJsonArray()
                    do j=1,2
                        associate(target=>issue%boundaries(j))
                            member=QJsonObject()
                            call member%insert('kind',trim(rank_names(target%rank)))
                            call member%insert('id',target%id)
                            call member%insert('feature',trim(interface_feature_name(target%rank)))
                            call member%insert('index',target%item)
                            call boundaries%append(member)
                            call member%delete()
                        end associate
                    end do
                    call row%insert('boundaries',boundaries)
                    call boundaries%delete()
                end if
                call page%append(row)
                call row%delete()
            end associate
        end do
        call result%insert('problems',page)
        call page%delete()
        call result%insert('total',total)
        call result%insert('next_offset',min(offset,total)+count)
        call result%insert('has_more',min(offset,total)+count<total)
        call result%insert('document_revision',revision_text(s%document%document_revision))
        error=''
    end subroutine inspect_problems

    subroutine focus_join_problem(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(studio_problem_t) :: scratch(0)
        integer :: group,index,total,used
        integer(int64) :: signature
        character(:),allocatable :: revision,detail
        logical :: framed

        error='Use an assembly ID, interface number, and report_revision from inspect_problems.'
        if(.not.only_fields(args,'|id|interface|report_revision|'))return
        group=bounded_integer(args,'id',1,count_multipatches(s%document%multipatches))
        index=bounded_integer(args,'interface',1,huge(1))
        if(group<1.or.index<1)return
        call scan_studio_problems(s%document,0,scratch,total,used,signature)
        revision=revision_text(s%document%document_revision)//'/'//revision_text(document_undo_stamp(s%document))//'/'// &
            revision_text(signature)
        error='The problem list changed. Inspect it again before focusing an interface.'
        if(args%stringValue('report_revision')/=revision)return
        error='This interface no longer has a recorded problem.'
        if(.not.multipatch_validation_current(s%document%multipatches,group,s%document%patches))return
        associate(validation=>s%document%multipatches%groups(group)%validation)
            if(.not.allocated(validation%joins))return
            if(index>size(validation%joins))return
            associate(join=>validation%joins(index))
                if(.not.join%recorded.or.join%valid.or..not.allocated(join%message))return
                detail=join%message
            end associate
        end associate
        call focus_problem_interface(s,group,index,error,framed,detail=detail)
        if(len(error)>0)return
        call result%insert('framed',framed)
        call describe_selection(s,result)
    end subroutine focus_join_problem

    subroutine inspect_patch(s,args,result,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item,control
        type(QJsonArray) :: axes,knots,points,coordinates,degree
        type(patch_inspection) :: data
        character(:),allocatable :: detail
        logical :: list_knots,list_controls
        integer :: kind,id,offset,limit,i,upper,knot_offset,knot_limit,knot_count,lo,hi

        error='Use a curve, surface or volume ID with summary, knots, controls or full detail.'
        if(.not.only_fields(args, '|kind|id|detail|offset|limit|knot_offset|knot_limit|links_revision|'))return
        if(s%home_active)return
        kind=patch_kind(args%stringValue('kind'))
        id=bounded_integer(args,'id',1,huge(1))
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,128,fallback=64)
        knot_offset=bounded_integer(args,'knot_offset',0,huge(1),fallback=0)
        knot_limit=bounded_integer(args,'knot_limit',1,128,fallback=128)
        if(min(kind,id,limit,knot_limit)<1.or.min(offset,knot_offset)<0)return
        detail='summary'
        if(args%contains('offset').or.args%contains('limit').or.args%contains('knot_offset').or.args%contains('knot_limit'))detail='full'
        if(args%contains('detail'))detail=args%stringValue('detail')
        select case(detail)
        case('links')
            if(args%contains('knot_offset').or.args%contains('knot_limit'))return
            call describe_patch_links(s,kind,id,offset,limit,args,result,error)
            return
        case('summary','knots','controls','full')
            if(args%contains('links_revision'))return
        case default
            return
        end select
        list_knots=detail=='knots'.or.detail=='full'
        list_controls=detail=='controls'.or.detail=='full'
        error='That patch is unavailable in this project.'
        if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
        call read_patch_inspection(kind,id,s%document%patches,data,knot_offset,merge(knot_limit,0,list_knots),offset,merge(limit,0,list_controls))
        if(.not.data%valid)return
        item=patch_identity(s,kind,id)
        call result%insert('patch',item)
        call item%delete()
        call describe_linked_sources(s,kind,id,result)
        call result%insert('unit',unit_name(s%document%model_unit))
        degree=QJsonArray()
        call degree%appendInts(data%degree(:kind))
        call result%insert('degree',degree)
        call degree%delete()
        axes=QJsonArray()
        do i=1,kind
            item=QJsonObject()
            call item%insert('min',data%bounds(1,i))
            call item%insert('max',data%bounds(2,i))
            call item%insert('control_count',data%control_counts(i))
            knot_count=data%knot_counts(i)
            call item%insert('knot_count',knot_count)
            if(list_knots)then
                lo=min(knot_offset,knot_count)
                hi=lo+min(knot_limit,knot_count-lo)
                call item%insert('knot_offset',lo)
                call item%insert('next_knot_offset',hi)
                call item%insert('knots_have_more',hi<knot_count)
                knots=QJsonArray()
                call knots%appendDoubles(data%axes(i)%knots)
                call item%insert('knots',knots)
                call knots%delete()
            end if
            call axes%append(item)
            call item%delete()
        end do
        call result%insert('axes',axes)
        call axes%delete()
        call result%insert('control_count',real(data%control_count,dp))
        error=''
        if(.not.list_controls)return
        points=QJsonArray()
        lo=int(min(int(offset,int64),data%control_count))
        upper=lo+size(data%weights)
        do i=1,size(data%weights)
            control=QJsonObject()
            coordinates=QJsonArray()
            call coordinates%appendDoubles(real(data%points(:,i),dp))
            call control%insert('point',lo+i)
            call control%insert('position',coordinates)
            call control%insert('weight',real(data%weights(i),dp))
            call points%append(control)
            call coordinates%delete()
            call control%delete()
        end do
        call result%insert('controls',points)
        call result%insert('offset',offset)
        call result%insert('next_offset',upper)
        call result%insert('has_more',upper<data%control_count)
        call points%delete()
        error=''
    end subroutine inspect_patch

    subroutine describe_patch_links(s,kind,id,offset,limit,args,result,error)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,id,offset,limit
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(studio_link_row),allocatable :: rows(:)
        type(QJsonArray) :: page
        type(QJsonObject) :: row
        integer :: i,total,used
        character(:),allocatable :: revision

        error='That patch is unavailable in this project.'
        if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
        revision=revision_text(s%document%document_revision)//'/'//revision_text(document_undo_stamp(s%document))//'/'// &
            revision_text(single_patch_lineage(s%document%patches,kind,id))
        if(offset>0.or.args%contains('links_revision'))then
            error='The project changed or no links revision was supplied. Restart at offset 0.'
            if(args%stringValue('links_revision')/=revision)return
        end if
        allocate(rows(limit))
        call scan_patch_links(s%document,kind,id,offset,rows,total,used)
        page=QJsonArray()
        do i=1,used
            associate(link=>rows(i))
                row=QJsonObject()
                if(link%source)then
                    call row%insert('relationship','source')
                else
                    call row%insert('relationship','dependent')
                end if
                call row%insert('operation',link_operation_label(link%operation))
                call row%insert('status',link_state_label(link%state))
                call row%insert('slot',link%slot)
                if(link%blocker%id>0)then
                    call row%insert('upstream_kind',trim(rank_names(link%blocker%rank)))
                    call row%insert('upstream_id',link%blocker%id)
                    call row%insert('upstream_slot',link%blocker_slot)
                    call row%insert('upstream_name',link%blocker_name)
                end if
                call row%insert('kind',trim(rank_names(link%target%rank)))
                if(link%target%id>0)then
                    call row%insert('id',link%target%id)
                    call row%insert('name',link%name)
                end if
                call page%append(row)
                call row%delete()
            end associate
        end do
        call result%insert('links',page)
        call page%delete()
        call result%insert('links_revision',revision)
        call result%insert('total',total)
        call result%insert('next_offset',min(offset,total)+used)
        call result%insert('has_more',min(offset,total)+used<total)
        error=''
    end subroutine describe_patch_links

    subroutine describe_linked_sources(s,kind,id,result)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,id
        type(QJsonObject),intent(inout) :: result
        type(linked_recipe_t) :: recipe
        type(QJsonArray) :: sources
        type(QJsonObject) :: row
        integer(int64) :: lineage
        integer :: i,rank,source_id
        character(:),allocatable :: status

        call single_patch_link(s%document%patches,kind,id,recipe)
        if(.not.allocated(recipe%profiles))return
        sources=QJsonArray()
        do i=1,size(recipe%profiles)
            rank=recipe%profiles(i)%target%rank
            if(rank<1.or.rank>size(rank_names))cycle
            source_id=recipe%profiles(i)%target%id
            lineage=single_patch_lineage(s%document%patches,rank,source_id)
            row=QJsonObject()
            call row%insert('slot',i)
            call row%insert('kind',trim(rank_names(rank)))
            status='missing'
            if(lineage==recipe%profiles(i)%lineage.and.lineage>0_int64)then
                status='current'
                if(single_patch_revision(rank,source_id,s%document%patches)/=recipe%profiles(i)%revision)status='changed'
                call row%insert('id',source_id)
                call row%insert('name',single_patch_name(rank,source_id,s%document%patches))
            else if(lineage>0_int64)then
                status='replaced'
            end if
            call row%insert('status',status)
            call sources%append(row)
            call row%delete()
        end do
        call result%insert('linked_sources',sources)
        call sources%delete()
    end subroutine describe_linked_sources

    subroutine query_closest_point(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(patch_projection) :: hit
        real(dp) :: query(3)
        integer :: kind,id,face

        error='Supply a patch kind, its ID and a point [x,y,z] in model units.'
        if(.not.only_fields(args,'|kind|id|point|face|'))return
        if(.not.vector_arg(args,'point',query))return
        kind=patch_kind(args%stringValue('kind'))
        id=bounded_integer(args,'id',1,huge(1))
        if(kind<1.or.id<1)return
        error='That patch is unavailable in this project.'
        if(s%home_active)return
        if(.not.project_patch_exists(s%document%show_templates,kind,id,s%document%patches))return
        face=bounded_integer(args,'face',1,6,fallback=0)
        call project_single_patch(kind,id,face,query,s%document%patches,hit,error)
        if(len(error)>0)return
        call result%insert('kind',trim(rank_names(kind)))
        call result%insert('id',id)
        if(kind==3)call result%insert('face',hit%face)
        call result%insert('unit',unit_name(s%document%model_unit))
        call result%insert('distance',hit%distance)
        call insert_numbers(result,'position',hit%position)
        call insert_numbers(result,'parameters',hit%parameters(:kind))
    end subroutine query_closest_point

    subroutine insert_numbers(object,key,numbers)
        type(QJsonObject),intent(inout) :: object
        character(*),intent(in) :: key
        real(dp),intent(in) :: numbers(:)
        type(QJsonArray) :: values

        values=QJsonArray()
        call values%appendDoubles(numbers)
        call object%insert(key,values)
        call values%delete()
    end subroutine insert_numbers

    subroutine describe_probe(s,kind,result)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: item,derivatives,spans,support
        real(dp) :: normalized(3)
        character(*),parameter :: axes='UVW'
        integer :: i

        item=QJsonObject()
        call item%insert('unit',unit_name(s%document%model_unit))
        call item%insert('valid',s%live_probe%valid)
        normalized=[s%u,s%v,s%w]
        call insert_numbers(item,'normalized',normalized(:kind))
        associate(probe=>s%live_probe)
            if(probe%valid)then
                call insert_numbers(item,'parameters',probe%parameters(:kind))
                call insert_numbers(item,'position',probe%point)
                derivatives=QJsonObject()
                spans=QJsonObject()
                support=QJsonObject()
                do i=1,kind
                    call insert_numbers(derivatives,axes(i:i),probe%jacobian(:,i))
                    call insert_numbers(spans,axes(i:i),probe%cell(:,i))
                    call insert_numbers(support,axes(i:i),probe%support(:,i))
                end do
                call item%insert('derivatives',derivatives)
                call item%insert('knot_spans',spans)
                call item%insert('basis_support',support)
                call derivatives%delete()
                call spans%delete()
                call support%delete()
            end if
            if(allocated(probe%diagnostic))then
                call item%insert('diagnostic',probe%diagnostic)
            else if(.not.probe%valid.and.allocated(probe%message))then
                call item%insert('diagnostic',probe%message)
            end if
        end associate
        call result%insert('probe',item)
        call item%delete()
    end subroutine describe_probe

    integer function active_rank(s) result(kind)
        type(studio_t),intent(in) :: s

        kind=0
        if(s%selected_multipatch==0.and.s%selected_mesh==0.and.s%live_scene%valid)kind=s%entity_kind
    end function active_rank

    integer function patch_kind(name) result(kind)
        character(*),intent(in) :: name
        kind=findloc(rank_names,name,dim=1)
    end function patch_kind

    function unit_name(unit) result(name)
        integer,intent(in) :: unit
        character(:),allocatable :: name

        name=trim(unit_symbol(unit))
        if(name=='')name='unitless'
    end function unit_name

    function revision_text(revision) result(text)
        integer(int64),intent(in) :: revision
        character(:),allocatable :: text
        character(24) :: buffer

        write(buffer,'(i0)')revision
        text=trim(buffer)
    end function revision_text

end module studio_mcp_inspection
