module studio_mcp_interfaces
    use qt, only: QJsonObject,QJsonArray,QJsonValue_Array,QJsonValue_Object,QJsonValue_Bool
    use studio_state, only: studio_t,dp
    use studio_edit_history, only: document_undo_stamp
    use studio_mcp_arguments, only: only_fields,bounded_integer,integer_array_arg,optional_boolean,number_arg,real_array_arg
    use studio_mcp_inspection, only: patch_kind,default_scene_page,max_scene_page,revision_text
    use studio_multipatch_collection, only: count_multipatches
    use studio_single_patch, only: single_patch_count
    use studio_scene, only: project_patch_exists
    use studio_forcad, only: multipatch_join,multipatch_side_label
    use studio_interface_preview, only: preview_patch_interfaces,interface_report,interface_row,interface_join,interface_status, &
        unjoined,matched,ambiguous,missing,wrong_orientation,open_boundary,continuity_mismatch
    use studio_presentation_text, only: integer_text
    implicit none(type,external)
    private
    public :: preview_interfaces,interface_preview_revision,read_expected,interface_item,read_interface
contains
    subroutine preview_interfaces(s,args,result,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(interface_report) :: report
        type(multipatch_join),allocatable :: expected(:),requested(:)
        type(QJsonObject) :: totals,item,alternative,join
        type(QJsonArray) :: items
        integer,allocatable :: members(:)
        logical,allocatable :: oriented(:),requested_orientation(:)
        integer :: kind,id,i,offset,limit,total,next,available,saved_count
        character(:),allocatable :: filter,summary

        error='Open a project and supply an assembly id or a patch kind and member IDs.'
        if(s%home_active)return
        if(.not.only_fields(args,'|id|kind|members|expected|filter|offset|limit|'))return
        saved_count=0
        id=0
        if(args%contains('id'))then
            if(args%contains('kind').or.args%contains('members'))return
            id=bounded_integer(args,'id',1,count_multipatches(s%document%multipatches))
            if(id<1)return
            associate(draft=>s%document%multipatches%groups(id)%definition)
                kind=draft%kind
                members=draft%members
                if(allocated(draft%joins))saved_count=size(draft%joins)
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
        if(.not.read_expected(args,kind,requested,requested_orientation,error))return
        allocate(expected(saved_count+size(requested)),oriented(saved_count+size(requested)))
        if(saved_count>0)expected(:saved_count)=s%document%multipatches%groups(id)%definition%joins
        oriented(:saved_count)=.true.
        expected(saved_count+1:)=requested
        oriented(saved_count+1:)=requested_orientation

        error='Use a nonnegative offset, a page limit from 1 to 128, and a supported filter.'
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,max_scene_page,fallback=default_scene_page)
        if(offset<0.or.limit<1)return
        filter='interfaces'
        if(args%contains('filter'))filter=args%stringValue('filter')
        if(filter/='interfaces'.and.filter/='all'.and.filter/='issues'.and..not.any(interface_status==filter))return
        call preview_patch_interfaces(s%document%patches,kind,members,expected,oriented,report,error)
        if(len(error)>0)return
        totals=QJsonObject()
        do i=1,size(interface_status)
            call totals%insert(trim(interface_status(i)),report%totals(i))
        end do
        call result%insert('counts',totals)
        call totals%delete()
        call result%insert('ambiguous_boundaries',report%ambiguous_sides)
        call result%insert('member_count',size(members))
        call result%insert('preview_revision',interface_preview_revision(s))
        if(args%contains('id'))call result%insert('assembly_id',id)
        summary=integer_text(report%totals(matched))//' expected matches, '//integer_text(report%totals(unjoined))//' unjoined candidates, '// &
            integer_text(report%ambiguous_sides)//' ambiguous boundaries, '//integer_text(report%totals(missing))//' missing expected joins, '// &
            integer_text(report%totals(wrong_orientation))//' orientation mismatches, '//integer_text(report%totals(continuity_mismatch))//' continuity mismatches, '// &
            integer_text(report%totals(open_boundary))//' open boundaries.'
        call result%insert('summary',summary)
        items=QJsonArray()
        total=0
        do i=1,report%count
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
                total=total+1
                if(total<=offset.or.total-offset>limit)cycle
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
    end subroutine

    function interface_preview_revision(s) result(revision)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: revision

        revision=revision_text(s%document%document_revision)//'/'//revision_text(document_undo_stamp(s%document))
    end function

    logical function read_expected(args,kind,expected,oriented,error) result(valid)
        type(QJsonObject),intent(in) :: args
        integer,intent(in) :: kind
        type(multipatch_join),allocatable,intent(out) :: expected(:)
        logical,allocatable,intent(out) :: oriented(:)
        character(:),allocatable,intent(inout) :: error
        type(QJsonArray) :: list
        type(QJsonObject) :: obj
        integer :: i
        valid=.true.
        if(.not.args%contains('expected'))then
            allocate(expected(0),oriented(0))
            return
        end if
        valid=.false.
        if(args%valueType('expected')/=QJsonValue_Array)return
        list=args%arrayValue('expected')
        allocate(expected(list%size()),oriented(list%size()))
        valid=.true.
        do i=1,size(expected)
            valid=list%typeAt(i-1)==QJsonValue_Object
            if(.not.valid)then
                error='expected['//integer_text(i-1)//']: supply an interface object.'
                exit
            end if
            obj=list%objectAt(i-1)
            valid=read_interface(obj,kind,expected(i),oriented(i),error)
            if(.not.valid)error='expected['//integer_text(i-1)//']: '//error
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
        spec=interface_join(kind,members,row,expected)
        item=QJsonObject()
        call item%insert('status',trim(interface_status(row%status)))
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
        if(row%status==continuity_mismatch)then
            call item%insert('hint','The boundaries meet, but ForCAD rejected '//merge('G','C',spec%geometric)//integer_text(spec%continuity)// &
                '. Check the adjacent patches and any normal transition derivatives in the declared A/B order.')
        end if
        if(any(row%status==[matched,unjoined]).or.(row%status==ambiguous.and.row%intent_index==0))then
            call item%insert('join',join)
        else
            call item%insert('expected',join)
        end if
        call join%delete()
    end function
end module studio_mcp_interfaces
