module studio_mcp_interfaces
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QJsonObject,QJsonArray,QJsonValue,QJsonValue_Array,QJsonValue_Object,QJsonValue_Bool
    use studio_state, only: studio_t,dp
    use studio_edit_history, only: document_undo_stamp
    use studio_mcp_arguments, only: only_fields,bounded_integer,integer_array_arg,optional_boolean,number_arg,real_array_arg
    use fordebug, only: debug
    use studio_mcp_inspection, only: describe_diagnostic,patch_kind,default_scene_page,max_scene_page,revision_text
    use studio_multipatch_collection, only: count_multipatches
    use studio_single_patch, only: single_patch_count
    use studio_scene, only: project_patch_exists
    use studio_forcad, only: multipatch_join,multipatch_side_label
    use studio_multipatch, only: multipatch_draft,same_join,inspect_multipatch,multipatch_result
    use studio_interface_preview, only: preview_patch_interfaces,interface_review,plan_interface_joins,interface_row,interface_join,interface_status, &
        unjoined,matched,ambiguous,missing,wrong_orientation,open_boundary,continuity_mismatch,unconstrained
    use studio_presentation_text, only: integer_text
    implicit none(type,external)
    private
    public :: read_assembly,assembly_approval_summary
    public :: preview_interfaces,interface_preview_revision,read_expected,interface_item,read_interface,reviewed_assembly
contains
    subroutine preview_interfaces(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(interface_review),allocatable :: fresh
        character(:),allocatable :: revision,scope,filter
        integer :: offset,limit
        integer(int64) :: tick
        logical :: reuse

        error='Open a project before previewing interfaces.'
        if(s%home_active)return
        error='Use an assembly id, a patch kind and members, or a previous preview_revision.'
        if(.not.only_fields(args,'|id|kind|members|expected|joins|filter|offset|limit|preview_revision|'))return
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,max_scene_page,fallback=default_scene_page)
        filter=args%stringValue('filter','interfaces')
        error='Use a nonnegative offset, a page limit from 1 to 128, and a supported filter.'
        if(offset<0.or.limit<1)return
        if(filter/='interfaces'.and.filter/='all'.and.filter/='issues'.and..not.any(interface_status==filter))return
        revision=interface_preview_revision(s)
        if(args%contains('preview_revision'))then
            error='Page a preview_revision using only filter, offset and limit.'
            if(.not.only_fields(args,'|preview_revision|filter|offset|limit|'))return
            if(.not.current_review(s,args,error))return
        else
            scope=interface_scope(args)
            reuse=.false.
            if(allocated(s%interfaces))reuse=s%interfaces%revision==revision.and.s%interfaces%scope==scope
            if(.not.reuse)then
                allocate(fresh)
                call prepare_interface_review(s,args,fresh,error)
                if(len(error)>0)return
                call system_clock(tick)
                s%interface_serial=max(tick,s%interface_serial+1_int64)
                fresh%ticket='interfaces/'//revision//'/'//revision_text(s%interface_serial)
                fresh%revision=revision
                fresh%scope=scope
                call move_alloc(fresh,s%interfaces)
            end if
        end if
        call interface_page(s%interfaces,filter,offset,limit,result)
        error=''
    end subroutine

    function interface_scope(args) result(key)
        type(QJsonObject),intent(in) :: args
        character(:),allocatable :: key
        character(8),parameter :: fields(*)=[character(8)::'id','kind','members','expected','joins']
        type(QJsonObject) :: obj
        type(QJsonValue) :: value
        integer :: i
        obj=QJsonObject()
        do i=1,size(fields)
            if(.not.args%contains(trim(fields(i))))cycle
            value=args%value(trim(fields(i)))
            call obj%insert(trim(fields(i)),value)
            call value%delete()
        end do
        key=obj%toJson(.true.)
        call obj%delete()
    end function

    subroutine prepare_interface_review(s,args,review,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(interface_review),intent(out) :: review
        character(:),allocatable,intent(out) :: error
        type(multipatch_join),allocatable :: expected(:),requested(:)
        integer,allocatable :: members(:)
        logical,allocatable :: oriented(:),requested_orientation(:)
        integer :: id,kind,saved_count,available,i

        error='Supply an assembly id or a patch kind and member IDs.'
        saved_count=0
        id=0
        if(args%contains('id'))then
            if(args%contains('kind').or.args%contains('members'))return
            id=bounded_integer(args,'id',1,count_multipatches(s%document%multipatches))
            if(id<1)return
            associate(draft=>s%document%multipatches%groups(id)%definition)
                kind=draft%kind
                members=draft%members
                if(allocated(draft%joins).and..not.args%contains('joins'))saved_count=size(draft%joins)
            end associate
        else
            kind=patch_kind(args%stringValue('kind'))
            if(kind==0)return
            available=single_patch_count(kind,catalog=s%document%patches)
            if(.not.integer_array_arg(args,'members',members,2,available,available))return
            do i=1,size(members)
                if(.not.project_patch_exists(s%document%show_templates,kind,members(i),patches=s%document%patches))return
            end do
        end if
        error='An expected interface needs two member IDs and side numbers, with optional orientation flags for that rank.'
        if(args%contains('joins').and.args%contains('expected'))then
            error='Choose joins for a complete replacement or expected to audit additional interfaces.'
            return
        end if
        if(args%contains('joins'))then
            if(.not.read_expected(args,kind,requested,requested_orientation,error,'joins'))return
        else
            if(.not.read_expected(args,kind,requested,requested_orientation,error))return
        end if
        allocate(expected(saved_count+size(requested)),oriented(saved_count+size(requested)))
        if(saved_count>0)expected(:saved_count)=s%document%multipatches%groups(id)%definition%joins
        oriented(:saved_count)=.true.
        expected(saved_count+1:)=requested
        oriented(saved_count+1:)=requested_orientation

        call preview_patch_interfaces(s%document%patches,kind,members,expected,oriented,review%report,error)
        if(len(error)>0)return
        call move_alloc(members,review%members)
        review%id=id
        review%kind=kind
        review%saved_count=saved_count
        call plan_interface_joins(review%report,kind,review%members,saved_count, &
            id==0.and..not.args%contains('joins').and..not.args%contains('expected'),review%joins,review%blocked)
    end subroutine

    subroutine interface_page(review,filter,offset,limit,result)
        type(interface_review),intent(in) :: review
        character(*),intent(in) :: filter
        integer,intent(in) :: offset,limit
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: totals,item,alternative,join
        type(QJsonArray) :: items
        integer :: i,total,next,seen
        character(:),allocatable :: summary
        associate(report=>review%report,expected=>review%report%intended,id=>review%id,kind=>review%kind, &
            members=>review%members,saved_count=>review%saved_count)
            totals=QJsonObject()
            do i=1,size(interface_status)
                call totals%insert(trim(interface_status(i)),report%totals(i))
            end do
            call result%insert('counts',totals)
            call totals%delete()
            call result%insert('ambiguous_boundaries',report%ambiguous_sides)
            call result%insert('member_count',size(members))
            call result%insert('preview_revision',review%ticket)
            call result%insert('can_apply',len(review%blocked)==0)
            call result%insert('proposed_join_count',size(review%joins))
            if(len(review%blocked)>0)call result%insert('apply_issue',review%blocked)
            if(id>0)call result%insert('assembly_id',id)
            summary=integer_text(report%totals(matched))//' expected matches, '//integer_text(report%totals(unjoined))//' unjoined candidates, '// &
                integer_text(report%ambiguous_sides)//' sides with multiple geometric matches, '//integer_text(report%totals(missing))//' missing expected joins, '// &
                integer_text(report%totals(wrong_orientation))//' orientation mismatches, '//integer_text(report%totals(continuity_mismatch))//' continuity mismatches, '// &
                integer_text(report%totals(unconstrained))//' unconstrained, '//integer_text(report%totals(open_boundary))//' open boundaries.'
            call result%insert('summary',summary)
            items=QJsonArray()
            select case(filter)
            case('all')
                total=report%count
            case('interfaces')
                total=report%count-report%totals(open_boundary)
            case('issues')
                total=sum(report%totals([ambiguous,missing,wrong_orientation,continuity_mismatch]))
            case default
                total=report%totals(findloc(interface_status,filter,dim=1))
            end select
            seen=0
            do i=1,report%count
                if(offset>=total.or.items%size()>=limit)exit
                associate(row=>report%rows(i))
                    select case(filter)
                    case('interfaces')
                        if(row%status==open_boundary)cycle
                    case('issues')
                        if(.not.any(row%status==[ambiguous,missing,wrong_orientation,continuity_mismatch]))cycle
                    case('all')
                    case default
                        if(interface_status(row%status)/=filter)cycle
                    end select
                    seen=seen+1
                    if(seen<=offset)cycle
                    item=interface_item(kind,members,row,saved_count,expected)
                    if(row%alternative>0)then
                        if(expected(row%intent_index)%continuity==0.and.report%rows(row%alternative)%intent_index==0)then
                            alternative=interface_item(kind,members,report%rows(row%alternative),saved_count,expected)
                            join=alternative%objectValue('join')
                            call item%insert('suggested_join',join)
                            call join%delete()
                            call alternative%delete()
                        end if
                    end if
                    call items%append(item)
                    call item%delete()
                end associate
            end do
            next=min(offset,total)+items%size()
            call result%insert('items',items)
            call result%insert('total',total)
            call result%insert('next_offset',next)
            call result%insert('has_more',next<total)
            call items%delete()
        end associate
    end subroutine

    logical function current_review(s,args,error) result(valid)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable,intent(out) :: error
        valid=.false.
        error='The project or requested plan changed after the interface preview. Run preview_interfaces again.'
        if(.not.allocated(s%interfaces))return
        if(s%interfaces%ticket/=args%stringValue('preview_revision').or.s%interfaces%revision/=interface_preview_revision(s))return
        valid=.true.
        error=''
    end function

    subroutine read_assembly(s,args,id,draft,error,diagnostic)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        integer,intent(out) :: id
        type(multipatch_draft),intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(debug),intent(out) :: diagnostic
        integer :: i,available
        logical,allocatable :: oriented(:)

        error='Supply a name, one patch kind, member IDs, and explicit joins.'
        if(.not.only_fields(args,'|id|name|kind|members|joins|preview_revision|'))return
        if(args%contains('preview_revision'))then
            call reviewed_assembly(s,args,id,draft,error,diagnostic)
            if(len(error)>0)return
        else
            draft%name=trim(args%stringValue('name'))
            if(len(draft%name)==0.or.index(draft%name,achar(0))/=0)return
            draft%kind=patch_kind(args%stringValue('kind'))
            if(draft%kind==0)return
            available=single_patch_count(draft%kind,catalog=s%document%patches)
            if(.not.integer_array_arg(args,'members',draft%members,2,available,available))return
            do i=1,size(draft%members)
                if(.not.project_patch_exists(s%document%show_templates,draft%kind,draft%members(i),patches=s%document%patches))return
            end do
            if(args%valueType('joins')/=QJsonValue_Array)return
            if(.not.read_expected(args,draft%kind,draft%joins,oriented,error,'joins'))return
            id=bounded_integer(args,'id',1,count_multipatches(s%document%multipatches),fallback=0)
            if(id<0)then
                error='The assembly ID is unavailable.'
                return
            end if
        end if
        error=''
    end subroutine

    subroutine assembly_approval_summary(s,args,summary,error,diagnostic)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable,intent(out) :: summary,error
        type(debug),intent(out) :: diagnostic
        type(multipatch_draft) :: draft
        type(multipatch_result) :: checked
        integer :: id

        summary=''
        call read_assembly(s,args,id,draft,error,diagnostic)
        if(len(error)>0)return
        call inspect_multipatch(draft,checked,catalog=s%document%patches)
        if(.not.checked%valid)then
            diagnostic=checked%diagnostic
            error=checked%message
            return
        end if
        summary='Apply multipatch '//draft%name//' with '//integer_text(size(draft%members))// &
            ' members and '//integer_text(size(draft%joins))//' joins?'
    end subroutine

    subroutine reviewed_assembly(s,args,id,draft,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        integer :: i
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        integer,intent(out) :: id
        type(multipatch_draft),intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(multipatch_join),allocatable :: joins(:)
        integer,allocatable :: members(:)
        logical,allocatable :: oriented(:)
        if(.not.current_review(s,args,error))return
        associate(review=>s%interfaces)
            error=review%blocked
            if(len(error)>0)then
                do i=1,review%report%count
                    associate(row=>review%report%rows(i))
                        if(.not.row%proposed.or..not.allocated(row%diagnostic))cycle
                        if(present(diagnostic))diagnostic=row%diagnostic
                        error=trim(row%diagnostic%get_message())
                        exit
                    end associate
                end do
                return
            end if
            error='The assembly target, members or joins differ from the reviewed plan. Run preview_interfaces for the intended edit.'
            id=review%id
            if(args%contains('id'))then
                if(bounded_integer(args,'id',1,huge(1))/=id)return
            end if
            if(args%contains('kind'))then
                if(patch_kind(args%stringValue('kind'))/=review%kind)return
            end if
            if(args%contains('members'))then
                if(.not.integer_array_arg(args,'members',members,size(review%members),size(review%members),huge(1)))return
                if(any(members/=review%members))return
            end if
            if(args%contains('joins'))then
                if(.not.read_expected(args,review%kind,joins,oriented,error,'joins'))return
                error='The submitted joins differ from the reviewed plan. Omit joins to apply the complete plan or preview the intended replacement.'
                if(.not.same_join_set(joins,review%joins))return
            end if
            draft%name=trim(args%stringValue('name'))
            error='Supply a name for the assembly.'
            if(len(draft%name)==0.or.index(draft%name,achar(0))/=0)return
            draft%kind=review%kind
            draft%members=review%members
            draft%joins=review%joins
        end associate
        error=''
    end subroutine

    pure logical function same_join_set(given,planned) result(same)
        type(multipatch_join),intent(in) :: given(:),planned(:)
        integer :: head(size(planned)),next(size(planned)),i,j,k,bucket
        same=.false.
        if(size(given)/=size(planned))return
        head=0
        do i=1,size(planned)
            bucket=1+modulo(planned(i)%patch_a,size(head))
            next(i)=head(bucket)
            head(bucket)=i
        end do
        do i=1,size(given)
            bucket=1+modulo(given(i)%patch_a,size(head))
            j=head(bucket)
            k=0
            do while(j>0)
                if(same_join(given(i),planned(j)))exit
                k=j
                j=next(j)
            end do
            if(j==0)return
            if(k==0)then
                head(bucket)=next(j)
            else
                next(k)=next(j)
            end if
        end do
        same=.true.
    end function

    function interface_preview_revision(s) result(revision)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: revision

        revision=revision_text(s%document%document_revision)//'/'//revision_text(document_undo_stamp(s%document))
    end function

    logical function read_expected(args,kind,expected,oriented,error,field) result(valid)
        type(QJsonObject),intent(in) :: args
        integer,intent(in) :: kind
        type(multipatch_join),allocatable,intent(out) :: expected(:)
        logical,allocatable,intent(out) :: oriented(:)
        character(:),allocatable,intent(inout) :: error
        character(*),optional,intent(in) :: field
        character(:),allocatable :: key
        type(QJsonArray) :: list
        type(QJsonObject) :: obj
        integer :: i
        valid=.true.
        key='expected'
        if(present(field))key=field
        if(.not.args%contains(key))then
            allocate(expected(0),oriented(0))
            return
        end if
        valid=.false.
        if(args%valueType(key)/=QJsonValue_Array)return
        list=args%arrayValue(key)
        allocate(expected(list%size()),oriented(list%size()))
        valid=.true.
        do i=1,size(expected)
            valid=list%typeAt(i-1)==QJsonValue_Object
            if(.not.valid)then
                error=key//'['//integer_text(i-1)//']: supply an interface object.'
                exit
            end if
            obj=list%objectAt(i-1)
            valid=read_interface(obj,kind,expected(i),oriented(i),error)
            if(.not.valid)error=key//'['//integer_text(i-1)//']: '//error
            call obj%delete()
            if(.not.valid)exit
        end do
        call list%delete()
    end function

    logical function read_interface(obj,kind,spec,oriented,error) result(valid)
        type(QJsonObject),intent(in) :: obj
        integer,intent(in) :: kind
        type(multipatch_join),intent(out) :: spec
        logical,intent(out) :: oriented
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: flags
        real(dp) :: order

        valid=.false.
        error='Use member IDs, numbered sides, orientation flags and optional continuity fields.'
        if(.not.only_fields(obj,'|patch_a|side_a|patch_b|side_b|reverse|swap|flip|continuity|geometric|reparameterization|'))return
        spec%patch_a=bounded_integer(obj,'patch_a',1,huge(1))
        spec%patch_b=bounded_integer(obj,'patch_b',1,huge(1))
        spec%side_a=bounded_integer(obj,'side_a',1,2*kind)
        spec%side_b=bounded_integer(obj,'side_b',1,2*kind)
        if(min(spec%patch_a,spec%patch_b,spec%side_a,spec%side_b)<1)return
        if(.not.optional_boolean(obj,'reverse').or..not.optional_boolean(obj,'swap').or..not.optional_boolean(obj,'geometric'))return
        spec%reverse=obj%boolValue('reverse')
        spec%swap=obj%boolValue('swap')
        oriented=obj%contains('reverse').or.obj%contains('swap').or.obj%contains('flip')
        if(obj%contains('flip'))then
            if(obj%valueType('flip')/=QJsonValue_Array)return
            flags=obj%arrayValue('flip')
            valid=flags%size()==2.and.flags%typeAt(0)==QJsonValue_Bool.and.flags%typeAt(1)==QJsonValue_Bool
            if(valid)spec%flip=[flags%boolAt(0),flags%boolAt(1)]
            call flags%delete()
            if(.not.valid)return
            valid=.false.
        end if
        if(kind<3.and.(spec%swap.or.any(spec%flip)))return
        if(kind==1)oriented=.false.
        if(obj%contains('continuity'))then
            error='continuity must be a whole number starting at -1.'
            if(.not.number_arg(obj,'continuity',order))return
            if(order< -1.0_dp.or.order>real(huge(1),dp).or.order/=aint(order))return
            spec%continuity=int(order)
        end if
        spec%geometric=obj%boolValue('geometric')
        if(spec%geometric.and.spec%continuity>0)then
            error='reparameterization needs '//integer_text(spec%continuity)//' finite normal transition derivatives from patch A to patch B.'
            if(.not.real_array_arg(obj,'reparameterization',spec%reparameterization,spec%continuity))return
        else if(obj%contains('reparameterization'))then
            error='Supply reparameterization only for geometric continuity of positive order.'
            return
        end if
        valid=.true.
        error=''
    end function

    function interface_item(kind,members,row,saved_count,expected) result(item)
        integer,intent(in) :: kind,members(:),saved_count
        type(interface_row),intent(in) :: row
        type(multipatch_join),intent(in) :: expected(:)
        type(QJsonObject) :: item,join
        type(QJsonArray) :: flags
        type(multipatch_join) :: spec
        character(:),allocatable :: detail
        spec=interface_join(kind,members,row,expected)
        item=QJsonObject()
        if(allocated(row%diagnostic))call describe_diagnostic(item,row%diagnostic,detail)
        call item%insert('status',trim(interface_status(row%status)))
        call item%insert('proposed',row%proposed)
        if(row%intent_index>saved_count)then
            call item%insert('expected_index',row%intent_index-saved_count)
        else if(row%intent_index>0)then
            call item%insert('saved_join_index',row%intent_index)
        end if
        call item%insert('side_a_label',multipatch_side_label(kind,spec%side_a))
        if(row%b==0)then
            call item%insert('patch_a',spec%patch_a)
            call item%insert('side_a',spec%side_a)
            return
        end if
        call item%insert('side_b_label',multipatch_side_label(kind,spec%side_b))
        join=QJsonObject()
        call join%insert('patch_a',spec%patch_a)
        call join%insert('side_a',spec%side_a)
        call join%insert('patch_b',spec%patch_b)
        call join%insert('side_b',spec%side_b)
        call join%insert('continuity',spec%continuity)
        if(spec%geometric)call join%insert('geometric',.true.)
        if(spec%continuity>0.and.allocated(spec%reparameterization))then
            flags=QJsonArray()
            call flags%appendDoubles(spec%reparameterization)
            call join%insert('reparameterization',flags)
            call flags%delete()
        end if
        if(row%orientation>=0.or.row%intent_index>0)then
            if(kind==2.or.spec%reverse)call join%insert('reverse',spec%reverse)
            if(kind==3)then
                call join%insert('swap',spec%swap)
                flags=QJsonArray()
                call flags%append(spec%flip(1))
                call flags%append(spec%flip(2))
                call join%insert('flip',flags)
                call flags%delete()
            end if
        end if
        if(row%status==ambiguous.and.row%intent_index>0)then
            call item%insert('hint','These sides match in multiple orientations. Specify reverse for an edge or swap and flip for a face.')
        end if
        if(any(row%status==[matched,unjoined,unconstrained]).or.(row%status==ambiguous.and.row%intent_index==0))then
            call item%insert('join',join)
        else
            call item%insert('expected',join)
        end if
        call join%delete()
    end function
end module studio_mcp_interfaces
