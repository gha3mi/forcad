module forcad_studio_mcp_refinement
    use fordebug, only: debug
    use qt, only: QJsonArray, QJsonObject
    use forcad_studio_state, only: studio_t, dp
    use forcad_core, only: rk, splines
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_geometry_fit, only: bezier_output_count
    use forcad_studio_patch, only: patch_inspection
    use forcad_studio_multipatch_tools, only: joined_patch_assembly
    use forcad_studio_multipatch_refine, only: plan_multipatch_refinement,multipatch_refinement_plan_t,plan_document_degree
    use forcad_studio_patch_groups, only: validate_multipatch_patch_edits,count_multipatches
    use forcad_studio_scene, only: project_patch_exists
    use forcad_studio_mcp_inspection, only: describe_diagnostic,active_rank,patch_kind
    use forcad_studio_mcp_arguments, only: only_fields,bounded_integer,number_arg,axis_number,read_geometry_identity,real_array_arg
    use forcad_studio_labels, only: integer_text, number_text
    implicit none(type, external)
    private

    public :: read_degree_edit, read_mcp_refinement, preview_refinement, patch_approval_summary, patch_target, read_parameter_edit

    character(*), parameter :: axes='UVW'
    integer, parameter :: summary_rows=6, default_page_size=64, max_page_size=128

contains

    subroutine patch_target(s,args,op,kind,id,assembly,direction,axis,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: op
        integer,intent(out) :: kind,id,axis
        logical,intent(out) :: assembly
        character(:),allocatable,intent(out) :: direction,error
        character(:),allocatable :: kind_name

        assembly=.false.
        if(args%contains('target'))then
            error='Supply an available curve, surface, volume, or assembly target with its kind and ID.'
            if(.not.read_geometry_identity(args,kind_name,id))return
            if(kind_name=='assembly'.or.kind_name=='multipatch')then
                assembly=.true.
                error=''
                return
            end if
            kind=patch_kind(kind_name)
            if(kind==0)return
            if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
        else
            error='Select one patch or multipatch, or supply an explicit target.'
            if(s%selection%count()>1)return
            if(s%selected_multipatch>0)then
                assembly=.true.
                id=s%selected_multipatch
                error=''
                return
            end if
            kind=active_rank(s)
            error='Select a curve, surface or volume patch before editing.'
            if(kind==0)return
            id=s%document%patches%active_id(kind)
        end if
        if(op=='reverse')then
            error='Detach this patch from its multipatch before reversing it.'
            if(s%document%in_multipatch(kind,id))return
        end if
        direction=args%stringValue('axis')
        axis=axis_number(direction,'UVW')
        if(args%contains('member'))then
            error='arguments.member: use a member ID only when target is a multipatch assembly.'
            return
        end if
        if(args%contains('axis').and.direction/='all')then
            if(axis<1.or.axis>kind)then
                error='arguments.axis: choose an active parameter direction for this patch from '//axes(:kind)//'.'
                return
            end if
        end if
        error=''
    end subroutine patch_target

    ! Approval and execution decode the same values. Moving a knot needs no sampled scene.
    subroutine read_parameter_edit(s,args,op,kind,id,axis,knots,first,last,repeats,error,tolerance)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: op
        integer,intent(in) :: kind,id,axis
        real(dp),allocatable,intent(out) :: knots(:)
        real(dp),intent(out) :: first,last
        integer,intent(out) :: repeats
        real(dp),allocatable,intent(out) :: tolerance
        character(:),allocatable,intent(out) :: error
        type(patch_inspection) :: patch

        error='Supply the fields required by this patch edit.'
        if(axis<1.or.axis>kind)return
        select case(op)
        case('move_knot')
            if(.not.only_fields(args,'|op|target|axis|value|to|'))return
            if(.not.number_arg(args,'value',first).or..not.number_arg(args,'to',last))return
            call s%document%patches%inspect(kind,id,patch,0,huge(1),0,0)
            error='ForCAD could not read the current knot vector.'
            if(.not.patch%valid)return
            call move_alloc(patch%axes(axis)%knots,knots)
            error='That value is absent from the current knot vector.'
            if(.not.any(knots==first))return
            where(knots==first)knots=last
        case('set_knot_values')
            if(.not.only_fields(args,'|op|target|axis|values|'))return
            if(.not.real_array_arg(args,'values',knots))return
        case('insert_knot','remove_knot')
            if(op=='remove_knot')then
                if(.not.only_fields(args,'|op|target|axis|value|count|tolerance|'))return
                if(args%contains('tolerance'))then
                    allocate(tolerance)
                    if(.not.number_arg(args,'tolerance',tolerance))return
                end if
            else
                if(.not.only_fields(args,'|op|target|axis|value|count|'))return
            end if
            repeats=bounded_integer(args,'count',1,huge(1),fallback=1)
            if(repeats<1.or..not.number_arg(args,'value',first))return
        case('split')
            if(.not.only_fields(args,'|op|target|axis|value|'))return
            if(.not.number_arg(args,'value',first))return
            last=first
        case('extract','set_interval')
            if(.not.only_fields(args,'|op|target|axis|lower|upper|'))return
            if(.not.number_arg(args,'lower',first).or..not.number_arg(args,'upper',last))return
        case default
            return
        end select
        error=''
    end subroutine read_parameter_edit

    subroutine read_degree_edit(args,op,axis,steps,parts,tolerance,error)
        type(QJsonObject), intent(in) :: args
        character(*), intent(in) :: op
        integer, intent(in) :: axis
        integer, intent(out) :: steps,parts
        real(dp), intent(out) :: tolerance
        character(:), allocatable, intent(out) :: error

        tolerance=0.0_dp
        parts=1
        error='Supply the fields required by this patch edit.'
        if (op=='refine') then
            if (.not.only_fields(args,'|op|target|axis|divisions|degree_steps|')) return
            parts=bounded_integer(args,'divisions',1,huge(1),fallback=1)
            steps=bounded_integer(args,'degree_steps',0,huge(1),fallback=0)
            if (parts<1.or.steps<0) return
        else
            if (axis<1.or..not.only_fields(args,'|op|target|axis|count|tolerance|')) return
            steps=bounded_integer(args,'count',1,huge(1),fallback=1)
            if (steps<1) return
            if (args%contains('tolerance')) then
                if (op/='reduce_degree') return
                if (.not.number_arg(args,'tolerance',tolerance)) return
            end if
        end if
        error=''
    end subroutine

    subroutine patch_approval_summary(s,args,summary,error,diagnostic)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable,intent(out) :: summary,error
        type(debug),intent(out) :: diagnostic
        type(studio_native_patch) :: candidate(1)
        type(multipatch_refinement_plan_t) :: plan
        type(patch_inspection) :: patch
        character(:),allocatable :: op,direction
        integer :: kind,id,axis,repeats,accepted,group,parts,members
        real(dp),allocatable :: knots(:)
        real(rk),allocatable :: mapped(:)
        real(dp) :: first,last,removal_bound
        real(dp),allocatable :: removal_tolerance
        logical :: assembly

        summary=''
        error=''
        op=args%stringValue('op')
        select case(op)
        case('sketch')
            summary='Create sketch · '//args%stringValue('name')
            return
        case('sketch_edge','elevate_degree','reduce_degree','refine','move_knot','set_knot_values','insert_knot','remove_knot','set_interval','split','extract', &
             'bezier','fit_bspline','fit_nurbs','extract_edge','extract_face','extract_section','reverse')
            call patch_target(s,args,op,kind,id,assembly,direction,axis,error)
            if(len(error)>0)return
        case default
            return
        end select
        if(assembly)then
            if(op=='insert_knot'.or.op=='elevate_degree')then
                call refinement_approval_summary(s,args,summary,error,diagnostic)
            else
                error='Select a member patch for this edit. Assembly targets support insert_knot and elevate_degree.'
            end if
            return
        end if
        select case(op)
        case('sketch_edge')
            if(kind/=1)then
                error='Choose a linked sketch curve.'
            else
                summary='Link sketch segment '//integer_text(args%intValue('segment'))//' · '//s%document%patches%patch_name(1,id)
            end if
            return
        case('bezier')
            call bezier_output_count(s%document,kind,id,bounded_integer(args,'element',1,huge(1),0),members,error)
            if(len(error)==0)summary=s%document%patches%patch_name(kind,id)//' · Bézier patches '//integer_text(members)
            return
        case('fit_bspline','fit_nurbs','extract_edge','extract_face','extract_section','reverse')
            summary=op//' · '//s%document%patches%patch_name(kind,id)
            return
        case default
            continue
        end select
        if(op=='elevate_degree'.or.op=='reduce_degree'.or.op=='refine')then
            call degree_summary()
            return
        end if
        call read_parameter_edit(s,args,op,kind,id,axis,knots,first,last,repeats,error,removal_tolerance)
        if(len(error)>0)return
        group=joined_patch_assembly(s%document,kind,id)
        select case(op)
        case('move_knot','set_knot_values')
            call s%document%patches%stage_knot_values(kind,axis,knots,candidate(1),error,id,diagnostic)
        case('insert_knot','remove_knot')
            if(group>0.and.op=='insert_knot')then
                call plan_multipatch_refinement(s%document,group,id,axis,repeats,plan,error,first,diagnostic)
                if(len(error)==0)summary='Knot insertion · '//integer_text(size(plan%rows))//' linked directions'
                return
            end if
            call s%document%patches%stage_knot(kind,axis,first,repeats,op=='remove_knot',accepted,candidate(1), &
                error,id,diagnostic,removal_tolerance,removal_bound)
            if(len(error)==0)then
                summary='Knot copies · '//integer_text(accepted)//' of '//integer_text(repeats)
                if(op=='remove_knot')summary=summary//' · Error bound '//number_text(removal_bound)//' model units'
            end if
        case('set_interval','split','extract')
            call s%document%patches%inspect(kind,id,patch,0,merge(huge(1),0,op=='set_interval'),0,0)
            if(.not.patch%valid)then
                error='ForCAD could not read the parameter interval.'
                return
            end if
            associate(domain=>patch%bounds(:,axis))
                select case(op)
                case('set_interval')
                    call splines%reparameterize_knots(real(patch%axes(axis)%knots,rk),patch%control_counts(axis),patch%degree(axis), &
                        real(first,rk),real(last,rk),mapped,diagnostic,'parameterization')
                case('split')
                    call splines%check_interior_parameter(real(first,rk),real(domain(1),rk),real(domain(2),rk), &
                        trim(merge('split_member','split       ',group>0)),diagnostic)
                case default
                    call splines%check_parameter_range(real(first,rk),real(last,rk),diagnostic,real(domain,rk))
                end select
            end associate
            if(diagnostic%has_error())error=trim(diagnostic%get_message())
            return
        case default
            return
        end select
        if(len(error)>0.or.group==0.or..not.allocated(candidate(1)%geometry))return
        call validate_multipatch_patch_edits(s%document%multipatches,group,kind,[id],candidate,s%document%patches,error,diagnostic=diagnostic)
    contains
        subroutine degree_summary()
            real(dp) :: tolerance,bound

            call read_degree_edit(args,op,axis,repeats,parts,tolerance,error)
            if(len(error)>0)return
            call plan_document_degree(s%document,kind,id,axis,op,repeats,parts,tolerance,accepted,bound,members,error,diagnostic)
            if(len(error)>0)return
            if(members==0)then
                summary='No geometry change'
                if(.not.diagnostic%ok)summary=trim(diagnostic%get_message())
                return
            end if
            if(axis==0)direction='all directions'
            summary=s%document%patches%patch_name(kind,id)//' · '//direction
            select case(op)
            case('reduce_degree')
                summary=summary//' · Reduce degree by '//integer_text(accepted)//' of '//integer_text(repeats)// &
                    ' · Error bound '//number_text(bound)
            case('refine')
                summary=summary//' · Divisions '//integer_text(parts)//' · Degree +'//integer_text(accepted)
            case default
                summary=summary//' · Degree +'//integer_text(accepted)
            end select
            if(members>1)summary=summary//' · '//integer_text(members)//' linked patches'
        end subroutine
    end subroutine patch_approval_summary

    subroutine read_mcp_refinement(args,op,member,axis,steps,knot,error,paginated)
        type(QJsonObject), intent(in) :: args
        character(*), intent(in) :: op
        integer, intent(out) :: member,axis,steps
        real(dp), intent(out) :: knot
        character(:), allocatable, intent(out) :: error
        logical, intent(in), optional :: paginated
        character(:), allocatable :: allowed

        member=0
        axis=0
        steps=0
        knot=0.0_dp
        error='Use insert_knot or elevate_degree to refine a multipatch.'
        if(op/='insert_knot'.and.op/='elevate_degree')return
        allowed='|op|target|member|axis|count|'
        if(op=='insert_knot')allowed=allowed//'value|'
        if(present(paginated))then
            if(paginated)allowed=allowed//'offset|limit|'
        end if
        error='Supply a starting member patch ID, parameter direction and positive count.'
        if(.not.only_fields(args,allowed))return
        member=bounded_integer(args,'member',1,huge(1))
        axis=axis_number(args%stringValue('axis'),axes)
        steps=bounded_integer(args,'count',1,huge(1),fallback=1)
        if(member<1)then
            error='arguments.member: supply the starting member patch ID from inspect_assembly for this multipatch.'
            return
        end if
        if(axis<1.or.steps<1)return
        if(op=='insert_knot')then
            error='Supply a finite interior knot value in the starting member’s interval.'
            if(.not.number_arg(args,'value',knot))return
        end if
        error=''
    end subroutine read_mcp_refinement

    subroutine preview_refinement(s,args,result,error)
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(multipatch_refinement_plan_t) :: plan
        type(debug) :: issue
        type(QJsonArray) :: directions
        type(QJsonObject) :: target,row
        character(:), allocatable :: op
        integer :: assembly,offset,limit,first,last,n,i,axis
        logical :: is_assembly

        call refinement_target(s,args,assembly,is_assembly)
        error='Select one multipatch or supply its assembly ID.'
        if(.not.is_assembly.or.assembly<1)return
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,max_page_size,fallback=default_page_size)
        error='Supply a zero-based offset and a page size from 1 to '//integer_text(max_page_size)//'.'
        if(offset<0.or.limit<1)return

        op=args%stringValue('op')
        call prepare_refinement(s,args,assembly,op,plan,error,paginated=.true.,diagnostic=issue)
        if(.not.issue%ok)call describe_diagnostic(result,issue,error)
        if(len(error)>0)return
        n=size(plan%rows)
        if(offset>=n)then
            error='The offset exceeds the available refinement directions.'
            return
        end if
        first=offset+1
        last=offset+min(limit,n-offset)
        target=QJsonObject()
        call target%insert('kind','assembly')
        call target%insert('id',assembly)
        call target%insert('name',s%document%multipatches%groups(assembly)%definition%name)
        call result%insert('target',target)
        call target%delete()

        directions=QJsonArray()
        do i=first,last
            row=QJsonObject()
            axis=plan%rows(i)%axis
            call row%insert('member',plan%rows(i)%member)
            call row%insert('name',member_name(s,plan%kind,plan%rows(i)%member))
            call row%insert('axis',axes(axis:axis))
            if(plan%inserting)call row%insert('knot',plan%rows(i)%knot)
            call directions%append(row)
            call row%delete()
        end do
        call result%insert('op',op)
        call result%insert('count',plan%steps)
        call result%insert('affected_patches',affected_patches(plan))
        call result%insert('total_directions',n)
        call result%insert('offset',offset)
        call result%insert('next_offset',last)
        call result%insert('has_more',last<n)
        call result%insert('directions',directions)
        call result%insert('summary',refinement_summary(s,plan,first,last))
        call directions%delete()
    end subroutine preview_refinement

    subroutine refinement_approval_summary(s,args,summary,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(in) :: args
        character(:), allocatable, intent(out) :: summary,error
        type(multipatch_refinement_plan_t) :: plan
        character(:), allocatable :: op
        integer :: assembly
        logical :: is_assembly

        summary=''
        error=''
        op=args%stringValue('op')
        if(op/='insert_knot'.and.op/='elevate_degree')return
        call refinement_target(s,args,assembly,is_assembly)
        if(.not.is_assembly)return

        call prepare_refinement(s,args,assembly,op,plan,error,paginated=.false.,diagnostic=diagnostic)
        if(len(error)==0)summary=refinement_summary(s,plan,1,size(plan%rows))
    end subroutine refinement_approval_summary

    subroutine refinement_target(s,args,assembly,is_assembly)
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(in) :: args
        integer, intent(out) :: assembly
        logical, intent(out) :: is_assembly
        character(:), allocatable :: kind
        logical :: valid

        assembly=0
        is_assembly=.false.
        if(args%contains('target'))then
            valid=read_geometry_identity(args,kind,assembly)
            if(.not.allocated(kind))return
            is_assembly=kind=='assembly'.or.kind=='multipatch'
            if(.not.valid)assembly=0
        else
            is_assembly=s%selected_multipatch>0
            if(s%selection%count()<=1)assembly=s%selected_multipatch
        end if
    end subroutine refinement_target

    subroutine prepare_refinement(s,args,assembly,op,plan,error,paginated,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(in) :: args
        integer, intent(in) :: assembly
        character(*), intent(in) :: op
        type(multipatch_refinement_plan_t), intent(out) :: plan
        character(:), allocatable, intent(out) :: error
        logical, intent(in) :: paginated
        integer :: member,axis,steps
        real(dp) :: knot

        error='Select an available multipatch.'
        if(assembly<1.or.assembly>count_multipatches(s%document%multipatches))return
        call read_mcp_refinement(args,op,member,axis,steps,knot,error,paginated)
        if(len(error)>0)return
        if(op=='insert_knot')then
            call plan_multipatch_refinement(s%document,assembly,member,axis,steps,plan,error,knot=knot,diagnostic=diagnostic)
        else
            call plan_multipatch_refinement(s%document,assembly,member,axis,steps,plan,error,diagnostic=diagnostic)
        end if
    end subroutine prepare_refinement

    integer function affected_patches(plan) result(patches)
        type(multipatch_refinement_plan_t), intent(in) :: plan
        integer :: i,previous

        patches=0
        previous=0
        do i=1,size(plan%rows)
            if(plan%rows(i)%member/=previous)patches=patches+1
            previous=plan%rows(i)%member
        end do
    end function affected_patches

    function refinement_summary(s,plan,first,last) result(summary)
        type(studio_t), intent(in) :: s
        type(multipatch_refinement_plan_t), intent(in) :: plan
        integer, intent(in) :: first,last
        character(:), allocatable :: summary,operation,name,line
        character, parameter :: newline=new_line('a')
        integer :: i,shown,n

        operation='Elevate degree by '//integer_text(plan%steps)
        if(plan%inserting)operation='Insert knot · Count '//integer_text(plan%steps)
        name=summary_name(s%document%multipatches%groups(plan%assembly)%definition%name)
        n=size(plan%rows)
        summary=operation//' in '//name//newline//integer_text(affected_patches(plan))//' affected patches · '// &
            integer_text(n)//' parameter directions'
        shown=min(last,first+summary_rows-1)
        do i=first,shown
            associate(row=>plan%rows(i))
                line=summary_name(member_name(s,plan%kind,row%member))//' (#'//integer_text(row%member)//') · '//axes(row%axis:row%axis)
                if(plan%inserting)line=line//' · Knot '//number_text(row%knot)
                summary=summary//newline//line
            end associate
        end do
        if(first>1.or.shown<n)then
            if(shown>=first)summary=summary//newline//'Showing directions '//integer_text(first)//'–'//integer_text(shown)//' of '//integer_text(n)
            summary=summary//newline//'The preview_refinement tool can return all direction rows in pages.'
        end if
    end function refinement_summary

    function member_name(s,kind,member) result(name)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: kind,member
        character(:), allocatable :: name

        name=s%document%patches%patch_name(kind,member)
    end function member_name

    function summary_name(name) result(display)
        character(*), intent(in) :: name
        character(:), allocatable :: display
        integer, parameter :: name_bytes=56
        integer :: last

        display=name
        if(len(display)<=name_bytes)return
        last=name_bytes
        do while(iand(iachar(display(last+1:last+1)),192)==128)
            last=last-1
        end do
        display=display(:last)//'…'
    end function summary_name

end module forcad_studio_mcp_refinement
