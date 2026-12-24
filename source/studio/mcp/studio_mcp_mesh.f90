module studio_mcp_mesh
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QJsonArray,QJsonObject,QJsonValue_Array,QJsonValue_Object,QJsonValue_Double,QJsonValue_String
    use studio_mesh,only: mesh_rule_t,resolve_mesh_rule,set_mesh_expression
    use studio_state, only: studio_t,dp
    use fordebug, only: debug,debug_error
    use studio_forcad, only: check_mesh_conformity,mesh_axis_conflict
    use forcad_utils, only: mesh_cell_quality
    use studio_edit_history, only: document_undo_stamp
    use studio_document, only: document_mesh_valid
    use studio_mesh_operations, only: mesh_source_t,read_document_mesh_source,request_document_mesh_cells, &
        resolve_document_mesh_cells, &
        mesh_target_fits_memory,mesh_source_revisions,require_mesh_joins
    use studio_multipatch_collection, only: refresh_multipatch
    use studio_workspace_widgets, only: mesh_sizing_t
    use studio_mcp_arguments, only: only_fields,bounded_integer,number_arg,integer_array_arg,optional_boolean,read_geometry_identity
    use studio_mcp_inspection, only: describe_diagnostic,patch_kind,revision_text,default_scene_page,max_scene_page
    use studio_mcp_interfaces, only: interface_preview_revision
    use studio_presentation_text, only: integer_text,number_text
    use studio_mcp_arguments, only: unit_name
    implicit none(type,external)
    private
    public :: mesh_finding_revision,inspect_mesh_quality,preview_mesh,mesh_plan,prepare_mesh,mesh_approval_summary,mesh_change_summary

    character(*), parameter :: sizing_fields='|target|cells|patch_cells|target_size|synchronize|conforming|',axes='UVW'

    type :: mesh_plan
        type(debug) :: diagnostic
        type(mesh_source_t) :: source
        type(mesh_sizing_t) :: sizing
        integer, allocatable :: requested(:,:),synchronized(:,:)
        type(mesh_axis_conflict), allocatable :: conflicts(:)
        character(:), allocatable :: blocked,revision
        integer :: total=0,requested_total=0,changed=0
    end type

contains

    function mesh_finding_revision(s,id) result(revision)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        character(:),allocatable :: revision
        revision=''
        if(.not.document_mesh_valid(s%document,id))return
        revision=revision_text(s%document%document_revision)//'/'//revision_text(document_undo_stamp(s%document))//'/'// &
            revision_text(s%document%meshes(id)%content_revision)
    end function

    subroutine inspect_mesh_quality(s,args,result,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: row
        type(QJsonArray) :: findings
        integer :: id,offset,limit,total,last,base,part,cell,global,node,ndim,n,rank,inverted,near,omitted
        real(dp) :: points(3,8),jacobian,ratio,threshold
        character(:),allocatable :: issue

        error='Choose a current mesh ID, optional cell offset and limit, and a threshold from zero to one.'
        if(.not.only_fields(args,'|id|offset|limit|threshold|'))return
        id=bounded_integer(args,'id',1,huge(1))
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,huge(1),fallback=8192)
        if(id<=0.or.offset<0.or.limit<=0)return
        threshold=0.02_dp
        if(args%contains('threshold'))then
            if(.not.number_arg(args,'threshold',threshold))return
            if(threshold<0.or.threshold>1)return
        end if
        error='The mesh is missing or out of date. Regenerate it before checking cell quality.'
        if(.not.document_mesh_valid(s%document,id))return
        associate(mesh=>s%document%meshes(id))
            total=mesh%elements
            error='The offset exceeds the mesh cell count.'
            if(offset>total)return
            last=offset+min(total-offset,limit)
            rank=mesh%kind
            error='The mesh has unsupported cell geometry.'
            if(rank<1.or.rank>3)return
            n=2**rank
            findings=QJsonArray()
            inverted=0
            near=0
            omitted=-1
            base=0
            do part=1,size(mesh%parts)
                if(base>=last)exit
                associate(data=>mesh%parts(part))
                    ndim=size(data%points,2)
                    if(ndim<1.or.ndim>3.or.size(data%cells,2)/=n)then
                        call findings%delete()
                        return
                    end if
                    do cell=max(1,offset-base+1),min(size(data%cells,1),last-base)
                        points=0.0_dp
                        do node=1,n
                            points(:ndim,node)=data%points(data%cells(cell,node),:)
                        end do
                        call mesh_cell_quality(points(:,:n),rank,jacobian,ratio)
                        if(jacobian<0)then
                            issue='inverted'
                            inverted=inverted+1
                        else if(min(jacobian,ratio)<=threshold)then
                            issue='near_degenerate'
                            near=near+1
                        else
                            cycle
                        end if
                        global=base+cell
                        if(findings%size()>=16)then
                            if(omitted<0)omitted=global-1
                            cycle
                        end if
                        row=QJsonObject()
                        call row%insert('cell',global)
                        call row%insert('patch_id',data%variant)
                        call row%insert('part_cell',cell)
                        call row%insert('issue',issue)
                        call row%insert('min_scaled_jacobian',jacobian)
                        call row%insert('min_edge_ratio',ratio)
                        call findings%append(row)
                        call row%delete()
                    end do
                    base=base+size(data%cells,1)
                end associate
            end do
            call result%insert('mesh_id',id)
            call result%insert('mesh_revision',revision_text(mesh%content_revision))
        end associate
        call result%insert('finding_revision',mesh_finding_revision(s,id))
        call result%insert('total_cells',total)
        call result%insert('inspected_cells',last-offset)
        call result%insert('next_offset',last)
        call result%insert('has_more',last<total)
        call result%insert('inverted',inverted)
        call result%insert('near_degenerate',near)
        if(omitted>=0)call result%insert('next_finding_offset',omitted)
        call result%insert('findings',findings)
        call findings%delete()
        call result%insert('summary','Checked '//integer_text(last-offset)//' of '//integer_text(total)//' cells at corners and centre. '// &
            integer_text(inverted)//' inverted, '//integer_text(near)//' near-degenerate.')
        error=''
    end subroutine

    ! Preserve literal axes alongside expressions when a mesh is regenerated.
    logical function read_mesh_expressions(args,rank,rule) result(ok)
        type(QJsonObject),intent(in) :: args
        integer,intent(in) :: rank
        type(mesh_rule_t),intent(out) :: rule
        type(QJsonArray) :: values
        integer :: i,count
        real(dp) :: number

        ok=.false.
        if(args%valueType('cells')/=QJsonValue_Array)return
        values=args%arrayValue('cells')
        if(values%size()==rank)then
            do i=1,rank
                select case(values%typeAt(i-1))
                case(QJsonValue_String)
                    if(.not.set_mesh_expression(rule,i,values%stringAt(i-1)))exit
                case(QJsonValue_Double)
                    number=values%doubleAt(i-1)
                    if(.not.(number>=1.and.number<=huge(1)-1))exit
                    count=int(number)
                    if(real(count,dp)/=number)exit
                    rule%text(i)=integer_text(count)
                case default
                    exit
                end select
            end do
            ok=i>rank
        end if
        call values%delete()
    end function

    subroutine prepare_mesh(s,args,plan,error,preview)
        type(studio_t), intent(inout) :: s
        type(QJsonObject), intent(in) :: args
        type(mesh_plan), intent(out) :: plan
        character(:), allocatable, intent(out) :: error
        logical, intent(in) :: preview
        integer, allocatable :: uniform(:),samples(:,:)
        integer :: rank,n,group
        character(:), allocatable :: fields

        fields=sizing_fields
        if(preview)then
            fields=fields//'detail|offset|limit|'
        else
            fields=fields//'preview_revision|'
        end if
        error='Choose exactly one sizing method: cells, patch_cells or target_size. Supply boolean synchronize and conforming options.'
        if(.not.only_fields(args,fields))return
        if(.not.optional_boolean(args,'conforming').or..not.optional_boolean(args,'synchronize'))return
        if(count([args%contains('cells'),args%contains('patch_cells'),args%contains('target_size')])/=1)return
        if(.not.resolve_mesh_source(s,args,plan%source,error))return
        associate(source=>plan%source,sizing=>plan%sizing)
            rank=source%kind
            group=source%assembly_id
            n=size(source%members)
            sizing%synchronize=args%boolValue('synchronize',args%contains('target_size'))
            if(source%mesh_id>0)sizing%conforming=allocated(s%document%meshes(source%mesh_id)%connected_cells)
            if(args%contains('conforming'))sizing%conforming=args%boolValue('conforming')
            if(group>0)call refresh_multipatch(s%document%multipatches,group,.false.,catalog=s%document%patches)
            if(args%contains('target_size'))then
                error='Enter a positive finite target size in model units.'
                if(args%valueType('target_size')==QJsonValue_String)then
                    allocate(sizing%rule,uniform(rank))
                    if(.not.set_mesh_expression(sizing%rule,1,args%stringValue('target_size')))return
                    call resolve_mesh_rule(sizing%rule,s%document%patches%design,s%document%model_unit,.true., &
                        uniform,sizing%target_size,error)
                    if(len(error)>0)return
                else if(.not.number_arg(args,'target_size',sizing%target_size))then
                    return
                end if
                call request_document_mesh_cells(s%document,source,sizing%target_size,plan%requested,error,plan%diagnostic)
                if(len(error)>0)return
            else if(args%contains('cells'))then
                error='Supply one positive cell count per active parameter direction.'
                if(.not.integer_array_arg(args,'cells',uniform,rank,rank,huge(1)-1))then
                    allocate(sizing%rule)
                    if(.not.read_mesh_expressions(args,rank,sizing%rule))return
                    if(.not.allocated(uniform))allocate(uniform(rank))
                    call resolve_mesh_rule(sizing%rule,s%document%patches%design,s%document%model_unit,.false., &
                        uniform,sizing%target_size,error)
                    if(len(error)>0)return
                end if
                plan%requested=spread(uniform,2,n)
            else
                if(.not.read_member_cell_counts(source,args,plan%requested,error))return
            end if
            call resolve_document_mesh_cells(s%document,source,plan%requested,sizing%cells,sizing%synchronize, &
                error,plan%diagnostic,total=plan%total,requested_total=plan%requested_total, &
                synchronized=plan%synchronized,conflicts=plan%conflicts)
            if(len(error)>0)return
            plan%changed=count(any(plan%synchronized/=plan%requested,dim=1))
            sizing%per_patch=group>0.and.(.not.args%contains('cells').or.any(sizing%cells/=plan%requested))
            if(sizing%target_size>0.0_dp)then
                allocate(samples(3,n),source=1)
                samples(:rank,:)=sizing%cells+1
                if(.not.mesh_target_fits_memory(rank,samples,plan%diagnostic))then
                    error=trim(plan%diagnostic%get_message())
                    return
                end if
                sizing%preview_revisions=mesh_source_revisions(s%document,source)
            end if
            plan%blocked=''
            if(sizing%conforming)then
                call require_mesh_joins(s%document,source,plan%diagnostic)
                call check_mesh_conformity(size(plan%conflicts)>0.and..not.sizing%synchronize,plan%diagnostic)
                if(plan%diagnostic%has_error())then
                    plan%blocked=trim(plan%diagnostic%get_message())//' '//trim(plan%diagnostic%get_suggestion())
                end if
            end if
            plan%revision=mesh_revision(s,plan,args%contains('cells'))
        end associate
        if(args%contains('preview_revision'))then
            if(args%stringValue('preview_revision')/=plan%revision)then
                call plan%diagnostic%set(code=2042,category='workspace',location='mesh',severity=debug_error, &
                    message='The project, target or sizing changed after the mesh preview.', &
                    suggestion='Run preview_mesh again before Apply.')
                error=trim(plan%diagnostic%get_message())
                return
            end if
        end if
        error=''
    end subroutine

    function mesh_revision(s,plan,uniform) result(revision)
        type(studio_t), intent(in) :: s
        type(mesh_plan), intent(in) :: plan
        logical, intent(in) :: uniform
        character(:), allocatable :: revision
        integer(int64) :: fingerprint(2)
        integer(int64), parameter :: primes(2)=[2147483647_int64,2147483629_int64],bases(2)=[65599_int64,1000003_int64]
        integer :: i,d
        fingerprint=0
        do i=1,size(plan%source%members)
            fingerprint=modulo(fingerprint*bases+plan%source%members(i),primes)
            do d=1,plan%source%kind
                fingerprint=modulo(fingerprint*bases+plan%requested(d,i),primes)
            end do
        end do
        if(allocated(plan%sizing%rule))then
            do i=1,plan%source%kind
                associate(field=>plan%sizing%rule%text(i))
                    fingerprint=modulo(fingerprint*bases+len_trim(field),primes)
                    do d=1,len_trim(field)
                        fingerprint=modulo(fingerprint*bases+iachar(field(d:d)),primes)
                    end do
                end associate
            end do
        end if
        revision=interface_preview_revision(s)//'/'//revision_text(s%document%mesh_generation)//'/'// &
            integer_text(plan%source%kind)//'/'//integer_text(plan%source%assembly_id)//'/'//integer_text(plan%source%mesh_id)//'/'// &
            merge('U','P',uniform)//merge('S','E',plan%sizing%synchronize)//merge('C','I',plan%sizing%conforming)//'/'// &
            revision_text(transfer(plan%sizing%target_size,0_int64))//'/'//revision_text(fingerprint(1))//'/'//revision_text(fingerprint(2))
    end function

    function mesh_summary(plan) result(summary)
        type(mesh_plan), intent(in) :: plan
        character(:), allocatable :: summary
        character(8), parameter :: units(3)=[character(8)::'segments','quads','hexes']
        integer :: a,b
        summary=plan%source%name//' · '//integer_text(plan%total)//' '//trim(units(plan%source%kind))//'.'
        if(size(plan%source%members)>1)summary=summary//' Patches: '//integer_text(size(plan%source%members))//'.'
        if(size(plan%conflicts)>0)then
            summary=summary//' Conflicting interface directions: '//integer_text(size(plan%conflicts))//'. '
            associate(c=>plan%conflicts(1))
                a=c%axis_a
                b=c%axis_b
                summary=summary//'Patch '//integer_text(plan%source%members(c%member_a))//' '//axes(a:a)//' requests '// &
                    integer_text(plan%requested(a,c%member_a))//', patch '//integer_text(plan%source%members(c%member_b))// &
                    ' '//axes(b:b)//' requests '//integer_text(plan%requested(b,c%member_b))// &
                    '. Synchronized count: '//integer_text(plan%synchronized(a,c%member_a))//'.'
            end associate
            if(plan%sizing%synchronize)then
                summary=summary//' Cells before synchronization: '//integer_text(plan%requested_total)//'. Patches adjusted: '// &
                    integer_text(plan%changed)//'.'
            else
                summary=summary//' Requested counts are kept.'
            end if
        end if
        if(len(plan%blocked)>0)summary=summary//' '//plan%blocked
    end function

    subroutine mesh_approval_summary(s,args,summary,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_t), intent(inout) :: s
        type(QJsonObject), intent(in) :: args
        character(:), allocatable, intent(out) :: summary,error
        type(mesh_plan) :: plan
        summary=''
        call prepare_mesh(s,args,plan,error,.false.)
        if(present(diagnostic))diagnostic=plan%diagnostic
        if(len(error)>0)return
        error=plan%blocked
        if(len(error)>0)return
        summary=mesh_change_summary(s,plan,.false.)
    end subroutine

    function mesh_change_summary(s,plan,completed) result(summary)
        type(studio_t),intent(in) :: s
        type(mesh_plan),intent(in) :: plan
        logical,intent(in) :: completed
        character(:),allocatable :: summary
        character(*),parameter :: line=new_line('a')
        character(8),parameter :: cells(*)=[character(8)::'segments','quads','hexes']
        character(:),allocatable :: totals,unit,spacing
        integer :: id

        id=plan%source%mesh_id
        unit=unit_name(s%document%model_unit)
        totals=integer_text(plan%total)
        spacing=''
        if(plan%sizing%target_size>0.0_dp)spacing=number_text(plan%sizing%target_size)//' '//unit
        if(id>0)then
            summary=trim(merge('Replaced mesh','Replace mesh ',completed))//' · '//plan%source%name
            associate(mesh=>s%document%meshes(id))
                totals=integer_text(mesh%elements)//' → '//totals
                if(mesh%target_size>0.0_dp.and.len(spacing)>0)spacing=number_text(mesh%target_size)//' '//unit//' → '//spacing
            end associate
        else
            summary=trim(merge('Generated mesh','Generate mesh ',completed))//' · '//plan%source%name
        end if
        if(len(spacing)>0)summary=summary//line//'Target size · '//spacing
        summary=summary//line//totals//' '//trim(cells(plan%source%kind))
        if(plan%source%assembly_id>0)then
            if(plan%source%kind==3)summary=summary//merge(' · Conforming     ',' · Separate blocks',plan%sizing%conforming)
            summary=trim(summary)//line//'Patches · '//integer_text(size(plan%source%members))
            associate(group=>s%document%multipatches%groups(plan%source%assembly_id)%definition)
                if(allocated(group%joins))summary=summary//'   Joins · '//integer_text(size(group%joins))
            end associate
            if(size(plan%conflicts)>0)then
                if(plan%sizing%synchronize)then
                    summary=summary//' · Synchronized counts on '//integer_text(plan%changed)
                else
                    summary=summary//line//'Unsynchronized interfaces · '//integer_text(size(plan%conflicts))
                end if
            end if
        end if
    end function mesh_change_summary

    subroutine preview_mesh(s,args,result,error)
        type(studio_t), intent(inout) :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(mesh_plan) :: plan
        type(QJsonArray) :: parts,conflicts
        type(QJsonObject) :: row
        character(:), allocatable :: detail,reason
        integer :: offset,limit,i,seen,last,available
        detail=args%stringValue('detail','all')
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,max_scene_page,fallback=default_scene_page)
        error='Choose all, changes or summary, a nonnegative offset and a valid page limit.'
        if(offset<0.or.limit<1.or..not.any(detail==[character(7)::'all','changes','summary']))return
        call prepare_mesh(s,args,plan,error,.true.)
        if(len(error)>0)then
            if(plan%diagnostic%has_error())call describe_diagnostic(result,plan%diagnostic,error)
            return
        end if
        call result%insert('preview_revision',plan%revision)
        call result%insert('summary',mesh_summary(plan))
        call result%insert('member_count',size(plan%source%members))
        call result%insert('requested_total_cells',plan%requested_total)
        call result%insert('total_cells',plan%total)
        call result%insert('conflict_count',size(plan%conflicts))
        call result%insert('patches_to_synchronize',plan%changed)
        call result%insert('synchronize',plan%sizing%synchronize)
        call result%insert('conforming',plan%sizing%conforming)
        call result%insert('can_apply',len(plan%blocked)==0)
        if(len(plan%blocked)>0)call result%insert('reason',plan%blocked)
        if(plan%diagnostic%has_error())call describe_diagnostic(result,plan%diagnostic,reason)
        if(plan%sizing%target_size>0.0_dp)call result%insert('target_size',plan%sizing%target_size)
        if(plan%source%assembly_id==0)call add_counts(result,'cells',plan%sizing%cells(:,1))
        if(detail=='summary')return
        available=size(plan%source%members)
        if(detail=='changes')available=plan%changed
        available=max(available,size(plan%conflicts))
        last=min(offset,available)+min(limit,max(0,available-offset))
        seen=0
        parts=QJsonArray()
        do i=1,size(plan%source%members)
            if(detail=='changes'.and.all(plan%requested(:,i)==plan%synchronized(:,i)))cycle
            seen=seen+1
            if(seen<=offset)cycle
            if(seen>last)exit
            row=QJsonObject()
            call row%insert('patch_id',plan%source%members(i))
            call add_counts(row,'requested',plan%requested(:,i))
            call add_counts(row,'synchronized',plan%synchronized(:,i))
            call add_counts(row,'cells',plan%sizing%cells(:,i))
            call parts%append(row)
            call row%delete()
        end do
        conflicts=QJsonArray()
        do i=min(offset,size(plan%conflicts))+1,min(last,size(plan%conflicts))
            associate(c=>plan%conflicts(i))
                row=QJsonObject()
                call row%insert('join_index',c%interface_id)
                call row%insert('patch_a',plan%source%members(c%member_a))
                call row%insert('side_a',c%side_a)
                call row%insert('axis_a',axes(c%axis_a:c%axis_a))
                call row%insert('requested_a',plan%requested(c%axis_a,c%member_a))
                call row%insert('patch_b',plan%source%members(c%member_b))
                call row%insert('side_b',c%side_b)
                call row%insert('axis_b',axes(c%axis_b:c%axis_b))
                call row%insert('requested_b',plan%requested(c%axis_b,c%member_b))
                call row%insert('synchronized',plan%synchronized(c%axis_a,c%member_a))
                call conflicts%append(row)
                call row%delete()
            end associate
        end do
        call result%insert('patch_cells',parts)
        call result%insert('conflicts',conflicts)
        call result%insert('has_more',last<available)
        call result%insert('next_offset',last)
        call parts%delete()
        call conflicts%delete()
    end subroutine

    subroutine add_counts(row,key,values)
        type(QJsonObject), intent(inout) :: row
        character(*), intent(in) :: key
        integer, intent(in) :: values(:)
        type(QJsonArray) :: array
        array=QJsonArray()
        call array%appendInts(values)
        call row%insert(key,array)
        call array%delete()
    end subroutine

    logical function resolve_mesh_source(s,args,source,error) result(valid)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(mesh_source_t),intent(out) :: source
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: kind_name
        integer :: id,kind,patch

        valid=.false.
        if(args%contains('target'))then
            error='Supply an available patch, assembly, or mesh target with its kind and ID.'
            if(.not.read_geometry_identity(args,kind_name,id))return
            select case(kind_name)
            case('assembly')
                source=read_document_mesh_source(s%document,0,0,id,0)
            case('mesh')
                source=read_document_mesh_source(s%document,0,0,0,id)
            case default
                kind=patch_kind(kind_name)
                if(kind==0)return
                source=read_document_mesh_source(s%document,kind,id,0,0)
            end select
        else
            error='Select a patch or assembly with an available mesh source.'
            patch=0
            if(s%live_scene%valid)patch=s%live_scene%variant
            source=read_document_mesh_source(s%document,s%entity_kind,patch,s%selected_multipatch,s%selected_mesh)
        end if
        if(.not.allocated(source%members))return
        valid=size(source%members)>0
        if(valid)error=''
    end function resolve_mesh_source

    logical function read_member_cell_counts(source,args,counts,error) result(valid)
        type(mesh_source_t),intent(in) :: source
        type(QJsonObject),intent(in) :: args
        integer,allocatable,intent(out) :: counts(:,:)
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: rows
        type(QJsonObject) :: row
        integer,allocatable :: values(:)
        integer :: i,id,column

        valid=.false.
        error='Select a multipatch or its mesh to set per-patch cell counts.'
        if(source%assembly_id<1.or..not.allocated(source%members))return
        if(size(source%members)==0.or.source%kind<1.or.source%kind>3)return
        error='Supply one patch_cells row per member, with its patch_id and one positive count per active direction.'
        if(args%valueType('patch_cells')/=QJsonValue_Array)return
        rows=args%arrayValue('patch_cells')
        if(rows%size()==size(source%members))then
            allocate(counts(source%kind,size(source%members)),source=0)
            do i=0,rows%size()-1
                if(rows%typeAt(i)/=QJsonValue_Object)exit
                row=rows%objectAt(i)
                id=bounded_integer(row,'patch_id',1,huge(1))
                column=findloc(source%members,id,dim=1)
                valid=only_fields(row,'|patch_id|cells|').and.column>0
                if(valid)valid=all(counts(:,column)==0)
                if(valid)valid=integer_array_arg(row,'cells',values,source%kind,source%kind,huge(1)-1)
                call row%delete()
                if(.not.valid)exit
                counts(:,column)=values
            end do
            valid=all(counts>0)
        end if
        call rows%delete()
        if(valid)error=''
    end function read_member_cell_counts

end module studio_mcp_mesh
