! The patch catalog owns a lazy Core design. Bind by handle and geometry
! revision, never by a user-visible patch name or its position in the tree.
module studio_dimensions
    use fordebug, only: debug
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: geometry_pattern,linear_pattern,parametric_model, coordinate_frame, nurbs_curve, nurbs_surface, nurbs_volume, rk
    use forcad_model_operations, only: rectangle,circle,box,polyline,arc,cylinder,tube,extrusion,revolution,translation,pattern,instance,deformation
    use studio_forcad, only: studio_native_patch, rectangle_shape, box_shape, circle_shape, arc_shape, &
        line_shape, cylinder_shape, tube_shape, extrude_operation, revolve_operation
    use studio_history_storage, only: history_blob,create_history_blob,open_history_blob,release_history_blob
    use studio_project_stream, only: write_text,read_text,remaining_file_units,integer_units
    use studio_units, only: unitless, model_units, unit_symbol
    use studio_presentation_text, only: integer_text
    implicit none(type,external)
    private

    public :: store_design_change,replay_design_change,store_design_branch,frame_key
    public :: feature_action, studio_design_t, dimension_edit, dimension_field, feature_name, field_expression, &
        resolve_fields, apply_design_change, read_design_geometry, take_design_error

    type :: dimension_field
        character(:),allocatable :: name,formula
        logical :: angle=.false.,number=.false.
    end type

    integer,parameter :: creation=1,formula_change=2,frame_change=3,detach=4,transfer=5,pattern_change=9

    integer,parameter,public :: add_parameter=6,rename_parameter=7,delete_parameter=8
    integer,parameter,public :: retired=-2

    type :: design_binding
        integer :: kind=0, variant=0, source=0
        logical :: frozen=.false.,independent=.false.,number=.false.,pattern=.false.,deformation=.false.
        integer(int64) :: stamp=0
        logical :: angle=.false.
    end type

    type :: studio_design_t
        type(parametric_model) :: model
        type(design_binding),allocatable :: links(:)
        integer :: unit=unitless,removed=0
        integer(int64) :: state=0
        integer,allocatable :: handles(:,:)
        integer,allocatable :: saved_ids(:)
    contains
        procedure :: persistent_id,local_handle
    end type

    ! Creation stores the field definitions and placement. A formula change
    ! stores only the two expressions and handles of replaced patches.
    type :: dimension_edit
        integer :: shape=0,kind=0,variant=0,source=0,keep=0
        integer :: frame_index=0,management=0
        integer :: handle=0,row=0,nc(3)=0
        logical :: angle=.false.,number=.false.
        type(coordinate_frame) :: placement,base,old_frame
        logical :: move_frame=.false.,freeze=.false.
        real(rk) :: axis(3)=0,origin(3)=0
        type(geometry_pattern),allocatable :: pattern
        integer,allocatable :: pattern_ids(:,:)
        type(dimension_field),allocatable :: fields(:)
        character(:),allocatable :: parameter,before,after
        integer,allocatable :: outputs(:)
    end type

contains

    ! Core handles are dense and local to the loaded branch. Retain the
    ! original identities across pruning and allocate new ones above them.
    integer function persistent_id(design,handle) result(id)
        class(studio_design_t),intent(in) :: design
        integer,intent(in) :: handle
        integer :: n
        id=handle
        if(.not.allocated(design%saved_ids).or.handle<1)return
        n=size(design%saved_ids)
        if(handle<=n)then
            id=design%saved_ids(handle)
        else
            id=design%saved_ids(n)+(handle-n)
        end if
    end function

    ! A reopened branch can have gaps in its stored definition IDs.
    integer function local_handle(design,id) result(handle)
        class(studio_design_t),intent(in) :: design
        integer,intent(in) :: id
        integer :: lo,hi,mid,key
        handle=0
        lo=1
        hi=design%model%definition_count()
        do while(lo<=hi)
            mid=lo+(hi-lo)/2
            key=design%persistent_id(mid)
            if(key==id)then
                if(design%links(mid)%kind/=retired)handle=mid
                return
            else if(key<id)then
                lo=mid+1
            else
                hi=mid-1
            end if
        end do
    end function

    function feature_action(operation) result(op)
        integer,intent(in) :: operation
        character(:),allocatable :: op
        select case(operation)
        case(polyline)
            op='line'
        case(rectangle)
            op='rectangle'
        case(box)
            op='box'
        case(circle)
            op='circle'
        case(arc)
            op='arc'
        case(cylinder)
            op='cylinder'
        case(tube)
            op='tube'
        case(extrusion)
            op='extrude'
        case(revolution)
            op='revolve'
        case(pattern)
            op='pattern'
        case(instance)
            op='instance'
        case(translation)
            op='move'
        case(deformation)
            op='deform'
        case default
            op='fixed'
        end select
    end function

    function feature_name(kind,variant) result(name)
        integer,intent(in) :: kind,variant
        character(:),allocatable :: name
        character(7),parameter :: prefix(*)=[character(7)::'Curve','Surface','Volume']
        name=trim(prefix(kind))//integer_text(variant)
    end function

    ! Plain literals use the unit printed on the control. Expressions always
    ! go through Core so identifiers, units and precedence have one meaning.
    function field_expression(text,unit,angle) result(formula)
        character(*),intent(in) :: text
        integer,intent(in) :: unit
        logical,intent(in) :: angle
        character(:),allocatable :: formula
        integer :: comma,i
        formula=trim(adjustl(text))
        if(len(formula)==0.or.verify(formula,'0123456789-+.,eEdD')/=0)return
        do i=2,len(formula)
            if(index('+-',formula(i:i))>0.and.index('eEdD',formula(i-1:i-1))==0)return
        end do
        comma=index(formula,',')
        if(comma>0)formula(comma:comma)='.'
        if(angle)then
            formula=formula//' deg'
        else if(unit/=unitless)then
            formula=formula//' '//trim(unit_symbol(unit))
        end if
    end function

    subroutine take_design_error(design,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        class(studio_design_t),intent(inout) :: design
        character(:),allocatable,intent(out) :: error
        error=''
        if(design%model%err%ok)return
        error=design%model%message()
        if(present(diagnostic))diagnostic=design%model%err
        call design%model%err%reset()
    end subroutine

    subroutine bind_fields(design,fields,error,values,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        class(studio_design_t),intent(inout) :: design
        type(dimension_field),intent(in) :: fields(:)
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(out) :: values(:)
        character(:),allocatable :: names(:),formulas(:)
        integer :: i,n,m,powers(2,size(fields))

        n=1
        m=1
        do i=1,size(fields)
            n=max(n,len(fields(i)%name))
            m=max(m,len(fields(i)%formula))
        end do
        allocate(character(n)::names(size(fields)))
        allocate(character(m)::formulas(size(fields)))
        do i=1,size(fields)
            names(i)=fields(i)%name
            formulas(i)=fields(i)%formula
            if(design%model%id(names(i))==0)cycle
            error=trim(names(i))//' already exists. Enter its name alone to link it.'
            return
        end do
        if(present(values))then
            call design%model%evaluate_inputs(names,formulas,values,powers)
        else
            call design%model%set_parameters(names,formulas)
        end if
        call take_design_error(design,error,diagnostic)
        if(len(error)>0.or..not.present(values))return
        do i=1,size(fields)
            if(all(powers(:,i)==0))cycle
            if(fields(i)%number)then
                error='Expected a dimensionless number.'
            else if(fields(i)%angle)then
                if(any(powers(:,i)/=[0,1]))error='Expected an angle in degrees or radians.'
            else
                if(any(powers(:,i)/=[1,0]))error='Expected a length.'
            end if
            if(len(error)>0)return
        end do
    end subroutine

    ! Resolve all entries as one batch so later fields can drive earlier ones.
    subroutine resolve_fields(design,unit,kind,variant,labels,text,display,fields,values,error,number_field)
        integer,optional,intent(in) :: number_field
        class(studio_design_t),allocatable,intent(inout) :: design
        integer,intent(in) :: unit,kind,variant,display
        character(*),intent(in) :: labels(:),text(:)
        type(dimension_field),allocatable,intent(out) :: fields(:)
        real(rk),intent(out) :: values(:)
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: label
        integer :: i,j,pos

        if(.not.allocated(design))allocate(studio_design_t::design)
        call design%model%set_length_unit(trim(model_units(unit)))
        call take_design_error(design,error)
        if(len(error)>0)return
        design%unit=unit
        allocate(fields(size(labels)))
        do i=1,size(labels)
            associate(f=>fields(i))
                f%angle=index(labels(i),'°')>0
                pos=index(text(i),'=')
                if(pos>0)then
                    f%name=trim(adjustl(text(i)(:pos-1)))
                else
                    label=trim(labels(i))
                    j=index(label,'°')
                    if(j>0)label=trim(label(:j-1))
                    do j=1,len(label)
                        if(label(j:j)==' ')label(j:j)='_'
                    end do
                    f%name=feature_name(kind,variant)//'_'//label
                end if
                if(present(number_field))f%number=i==number_field
                f%formula=field_expression(text(i)(pos+1:),merge(unitless,display,f%number),f%angle)
                if(len(f%name)==0.or.len(f%formula)==0)then
                    error='Enter a value, a parameter name or a definition such as Width = 20.'
                    return
                end if
            end associate
        end do
        call bind_fields(design,fields,error,values)
    end subroutine

    subroutine read_design_geometry(design,id,kind,object,error)
        class(studio_design_t),intent(inout) :: design
        integer,intent(in) :: id,kind
        type(studio_native_patch),intent(out) :: object
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: name

        name=design%model%name(id)
        select case(kind)
        case(1)
            allocate(nurbs_curve::object%geometry)
            select type(g=>object%geometry)
            type is(nurbs_curve)
                call design%model%get_curve(name,g)
            end select
        case(2)
            allocate(nurbs_surface::object%geometry)
            select type(g=>object%geometry)
            type is(nurbs_surface)
                call design%model%get_surface(name,g)
            end select
        case(3)
            allocate(nurbs_volume::object%geometry)
            select type(g=>object%geometry)
            type is(nurbs_volume)
                call design%model%get_volume(name,g)
            end select
        case default
            error='Choose a curve, surface or volume.'
            return
        end select
        call take_design_error(design,error)
    end subroutine

    ! Evaluate one append or one edit. Undo/redo use the very same Core
    ! definitions as creation, and the patch history owns the NURBS snapshots.
    subroutine apply_design_change(design,edit,forward,error,changed,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        class(studio_design_t),intent(inout) :: design
        type(dimension_edit),intent(in) :: edit
        logical,intent(in) :: forward
        character(:),allocatable,intent(out) :: error
        integer,optional,allocatable,intent(out) :: changed(:)
        character(:),allocatable :: key,reference
        integer :: i,id,frame
        associate(model=>design%model,f=>edit%fields)
            select case(edit%management)
            case(add_parameter)
                if(forward)then
                    error='This parameter name is already in use.'
                    if(model%id(edit%parameter)/=0)return
                    call model%set_parameter(edit%parameter,edit%after)
                    call take_design_error(design,error,diagnostic)
                    if(len(error)>0)return
                    id=model%id(edit%parameter)
                    call reserve_links(design,id)
                    design%links(id)=design_binding(independent=.true.,angle=edit%angle,number=edit%number)
                else
                    call model%discard_appended(edit%keep)
                    call take_design_error(design,error,diagnostic)
                end if
                return
            case(rename_parameter)
                if(forward)then
                    call model%rename(edit%parameter,edit%after)
                else
                    call model%rename(edit%after,edit%parameter)
                end if
                call take_design_error(design,error,diagnostic)
                return
            case(delete_parameter)
                if(forward)then
                    call model%remove_parameter(edit%parameter)
                else
                    call model%restore_parameter(edit%source,edit%parameter,edit%before)
                end if
                call take_design_error(design,error,diagnostic)
                if(len(error)>0)return
                design%links(edit%source)%kind=merge(retired,0,forward)
                design%removed=design%removed+merge(1,-1,forward)
                return
            case default
                ! Ordinary feature and dimension edits follow below.
            end select
            if(edit%freeze)then
                call model%freeze_features(edit%outputs,forward)
                call take_design_error(design,error,diagnostic)
                if(len(error)==0)design%links(edit%outputs)%frozen=forward
                return
            end if
            if(edit%move_frame)then
                key=frame_key(edit%frame_index)
                if(forward)then
                    call model%set_frame(key,edit%base,changed=changed)
                else
                    call model%set_frame(key,edit%old_frame,changed=changed)
                end if
                call take_design_error(design,error,diagnostic)
                return
            end if
            if(allocated(edit%parameter))then
                if(forward)then
                    call model%set_parameter(edit%parameter,edit%after,changed)
                else
                    call model%set_parameter(edit%parameter,edit%before,changed)
                end if
                call take_design_error(design,error,diagnostic)
                return
            end if
            if(.not.forward)then
                call model%discard_appended(edit%keep)
                call take_design_error(design,error,diagnostic)
                return
            end if
            if(allocated(edit%pattern))then
                call append_pattern(design,edit,error,diagnostic)
                if(len(error)>0)call model%discard_appended(edit%keep)
                return
            end if
            key=feature_name(edit%kind,edit%variant)
            error='This feature identifier is already in use.'
            if(model%id(key)/=0)return
            do i=1,size(f)
                if(f(i)%name==key)return
            end do
            frame=0
            ! A lattice always follows its working frame. Omitting World here
            ! would instead inherit a tilted source's placement.
            if(edit%frame_index>0.or.edit%shape==-deformation)then
                reference=frame_key(edit%frame_index)
                if(edit%frame_index==0)reference='Studio World'
                frame=model%id(reference)
                if(frame==0)then
                    call model%set_frame(reference,edit%base)
                    call take_design_error(design,error,diagnostic)
                    if(len(error)>0)return
                    frame=model%id(reference)
                end if
            end if
            call bind_fields(design,f,error,diagnostic=diagnostic)
            if(len(error)==0)call construct(design,edit,key,error,reference,diagnostic)
            id=model%id(key)
            if(len(error)>0.or.id<=edit%keep+size(f))then
                if(len(error)==0)error='Choose a parameter name distinct from the feature.'
                call model%discard_appended(edit%keep)
                return
            end if
            call reserve_links(design,id)
            if(frame>edit%keep)design%links(frame)=design_binding(kind=-1)
            do i=1,size(f)
                design%links(id-size(f)+i-1)=design_binding(angle=f(i)%angle,number=f(i)%number)
            end do
            design%links(id)=design_binding(kind=edit%kind,variant=edit%variant,source=edit%source, &
                deformation=edit%shape==-deformation)
        end associate
    end subroutine

    ! One private Core pattern per source, one public instance per copy.
    ! Replay uses the original source handles and the same fixed slot order.
    subroutine append_pattern(design,edit,error,diagnostic)
        class(studio_design_t),intent(inout) :: design
        type(dimension_edit),intent(in) :: edit
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        character(:),allocatable :: key,source,name,vector(:)
        character(32) :: component
        integer :: i,j,n,k,source_id,pattern_id,rank,variant,id

        n=size(edit%outputs)/edit%pattern%copies
        if(edit%pattern%mode==linear_pattern)then
            allocate(character(len(edit%after)+36)::vector(3))
            do k=1,3
                write(component,'(es26.17e3)')edit%axis(k)
                vector(k)=trim(adjustl(component))//'*'//edit%after
            end do
        end if
        call reserve_links(design,edit%keep+n+size(edit%outputs))
        associate(model=>design%model)
            do i=1,n
                source_id=edit%pattern_ids(2,i)
                rank=edit%pattern_ids(1,i)
                source=model%name(source_id)
                pattern_id=model%definition_count()+1
                key='Pattern '//integer_text(design%persistent_id(pattern_id))
                if(allocated(vector))then
                    call model%pattern(key,source,edit%pattern,direction=vector)
                else
                    call model%pattern(key,source,edit%pattern,angle=edit%after)
                end if
                call take_design_error(design,error,diagnostic)
                if(len(error)>0)return
                design%links(pattern_id)=design_binding(kind=rank,source=source_id,pattern=.true.)
                do j=1,edit%pattern%copies
                    k=(j-1)*n+i
                    variant=edit%pattern_ids(3,k)
                    name=feature_name(rank,variant)
                    call model%instance(name,key,j)
                    call take_design_error(design,error,diagnostic)
                    if(len(error)>0)return
                    id=model%id(name)
                    if(id/=edit%outputs(k))then
                        error='The pattern instance order has changed.'
                        return
                    end if
                    design%links(id)=design_binding(kind=rank,variant=variant,source=pattern_id)
                end do
            end do
        end associate
    end subroutine

    function frame_key(index) result(name)
        integer,intent(in) :: index
        character(:),allocatable :: name
        name='Frame '//integer_text(index)
    end function

    subroutine reserve_links(design,id)
        class(studio_design_t),intent(inout) :: design
        integer,intent(in) :: id
        type(design_binding),allocatable :: grown(:)
        integer :: capacity
        capacity=0
        if(allocated(design%links))capacity=size(design%links)
        if(id<=capacity)return
        allocate(grown(max(id,16,2*capacity)))
        if(capacity>0)grown(:capacity)=design%links
        call move_alloc(grown,design%links)
    end subroutine

    subroutine construct(design,edit,key,error,reference,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        class(studio_design_t),intent(inout) :: design
        type(dimension_edit),intent(in) :: edit
        character(*),intent(in) :: key
        character(:),allocatable,intent(out) :: error
        character(*),optional,intent(in) :: reference
        character(:),allocatable :: profile,endpoint(:)
        integer :: i
        associate(model=>design%model,f=>edit%fields)
            if(edit%source>0)profile=model%name(edit%source)
            select case(edit%shape)
            case(rectangle_shape)
                call model%rectangle(key,f(1)%name,f(2)%name,edit%placement,reference)
            case(box_shape)
                call model%box(key,f(1)%name,f(2)%name,f(3)%name,edit%placement,reference)
            case(circle_shape)
                call model%circle(key,f(1)%name,edit%placement,reference)
            case(arc_shape)
                call model%arc(key,f(1)%name,f(2)%name,f(3)%name,edit%placement,reference)
            case(cylinder_shape)
                call model%cylinder(key,f(1)%name,f(2)%name,edit%placement,reference)
            case(tube_shape)
                call model%tube(key,f(1)%name,f(2)%name,f(3)%name,edit%placement,reference)
            case(line_shape)
                if(size(f)==2)then
                    allocate(character(len(f(1)%name)+len(f(2)%name)+6)::endpoint(3))
                    endpoint(1)=f(1)%name//'*cos('//f(2)%name//')'
                    endpoint(2)=f(1)%name//'*sin('//f(2)%name//')'
                    endpoint(3)='0'
                    call model%line(key,[0,0,0],endpoint,edit%placement,reference)
                else
                    allocate(character(max(len(f(1)%name),len(f(2)%name),len(f(3)%name)))::endpoint(3))
                    do i=1,3
                        endpoint(i)=f(i)%name
                    end do
                    call model%line(key,edit%origin,endpoint,edit%placement,reference)
                end if
            case(-deformation)
                allocate(character(max(len(f(1)%name),len(f(2)%name),len(f(3)%name)))::endpoint(3))
                do i=1,3
                    endpoint(i)=f(i)%name
                end do
                call model%deform(key,profile,edit%handle,endpoint,nc=edit%nc,row=edit%row, &
                    handle_weight=f(4)%name,frame_name=reference)
            case(-extrude_operation)
                call model%extrude(key,profile,f(1)%name,direction=edit%axis)
            case(-revolve_operation)
                call model%revolve(key,profile,edit%axis,f(1)%name,edit%origin)
            case default
                error='Unsupported linked feature.'
                return
            end select
            call take_design_error(design,error,diagnostic)
        end associate
    end subroutine

    ! Keep expressions and placements on disk beside the native patch snapshots.
    ! The history stack retains only a blob handle and the previous save stamp.
    subroutine store_design_change(edit,project,blob,error)
        type(dimension_edit),intent(in) :: edit
        character(*),intent(in) :: project
        type(history_blob),intent(out) :: blob
        character(:),allocatable,intent(out) :: error
        integer :: unit,status,action,i
        error='Could not save dimension history.'
        call create_history_blob(blob,unit,status,project)
        if(status/=0)return
        action=creation
        if(allocated(edit%parameter))action=formula_change
        if(edit%move_frame)action=frame_change
        if(edit%freeze)action=detach
        if(allocated(edit%pattern))action=pattern_change
        if(edit%management/=0)action=edit%management
        write(unit,iostat=status)action,edit%keep,size(edit%outputs),edit%outputs
        if(status==0)then
            select case(action)
            case(pattern_change)
                write(unit,iostat=status)edit%pattern,edit%axis,edit%pattern_ids
                if(status==0)call write_text(unit,edit%after,status)
            case(creation)
                write(unit,iostat=status)edit%shape,edit%kind,edit%variant,edit%source,edit%placement,edit%axis,edit%origin, &
                    edit%frame_index,edit%base,size(edit%fields)
                if(status==0.and.edit%shape==-deformation)write(unit,iostat=status)edit%handle,edit%row,edit%nc
                do i=1,size(edit%fields)
                    if(status/=0)exit
                    associate(f=>edit%fields(i))
                        call write_text(unit,f%name,status)
                        if(status==0)call write_text(unit,f%formula,status)
                        if(status==0)write(unit,iostat=status)f%angle,f%number
                    end associate
                end do
            case(formula_change,add_parameter,rename_parameter,delete_parameter)
                if(action/=formula_change)then
                    write(unit,iostat=status)edit%source,edit%angle,edit%number
                end if
                if(status==0)call write_text(unit,edit%parameter,status)
                if(status==0.and.(action==formula_change.or.action==delete_parameter))call write_text(unit,edit%before,status)
                if(status==0.and.(action==formula_change.or.action==add_parameter.or.action==rename_parameter))call write_text(unit,edit%after,status)
            case(frame_change)
                write(unit,iostat=status)edit%frame_index,edit%old_frame,edit%base
            case default
                ! Detach only needs the stored output IDs.
                if(action/=detach)status=1
            end select
        end if
        call finish_record(unit,status,blob,error)
    end subroutine

    subroutine finish_record(unit,status,blob,error)
        integer,intent(in) :: unit,status
        type(history_blob),intent(inout) :: blob
        character(:),allocatable,intent(inout) :: error
        integer :: closed
        close(unit,iostat=closed)
        if(status==0.and.closed==0)then
            error=''
        else
            call release_history_blob(blob)
        end if
    end subroutine

    subroutine replay_design_change(design,blob,forward,edit,error,frames)
        use studio_coordinate_frames, only: frame_collection
        class(studio_design_t),intent(inout) :: design
        type(history_blob),intent(in) :: blob
        logical,intent(in) :: forward
        type(dimension_edit),intent(out) :: edit
        character(:),allocatable,intent(out) :: error
        type(frame_collection),optional,intent(inout) :: frames
        integer :: unit,status,action,n,i

        error='Could not read dimension history.'
        call open_history_blob(blob,unit,status)
        if(status/=0)return
        read(unit,iostat=status)action,edit%keep,n
        if(status==0)then
            if(n<0.or.n>remaining_file_units(unit)/integer_units)status=1
        end if
        if(status==0)then
            allocate(edit%outputs(n))
            read(unit,iostat=status)edit%outputs
        end if
        if(status==0)then
            select case(action)
            case(pattern_change)
                allocate(edit%pattern,edit%pattern_ids(3,n))
                read(unit,iostat=status)edit%pattern,edit%axis,edit%pattern_ids
                if(status==0)then
                    if(edit%pattern%copies<1.or.edit%pattern%copies>n)status=1
                end if
                if(status==0)call read_text(unit,edit%after,status)
            case(creation)
                read(unit,iostat=status)edit%shape,edit%kind,edit%variant,edit%source,edit%placement,edit%axis,edit%origin, &
                    edit%frame_index,edit%base,n
                if(status==0.and.edit%shape==-deformation)then
                    if(n/=4)status=1
                    if(status==0)read(unit,iostat=status)edit%handle,edit%row,edit%nc
                end if
                if(status==0)then
                    if(n<1.or.n>remaining_file_units(unit)/integer_units)status=1
                end if
                if(status==0)then
                    allocate(edit%fields(n))
                    do i=1,n
                        associate(f=>edit%fields(i))
                            call read_text(unit,f%name,status)
                            if(status==0)call read_text(unit,f%formula,status)
                            if(status==0)read(unit,iostat=status)f%angle,f%number
                            if(status/=0)exit
                        end associate
                    end do
                end if
            case(formula_change,add_parameter,rename_parameter,delete_parameter)
                if(action/=formula_change)then
                    edit%management=action
                    read(unit,iostat=status)edit%source,edit%angle,edit%number
                end if
                if(status==0)call read_text(unit,edit%parameter,status)
                if(status==0.and.(action==formula_change.or.action==delete_parameter))call read_text(unit,edit%before,status)
                if(status==0.and.(action==formula_change.or.action==add_parameter.or.action==rename_parameter))call read_text(unit,edit%after,status)
            case(frame_change)
                edit%move_frame=.true.
                read(unit,iostat=status)edit%frame_index,edit%old_frame,edit%base
                if(status==0.and..not.present(frames))status=1
                if(status==0)then
                    if(edit%frame_index<1.or.edit%frame_index>frames%count())status=1
                end if
            case(detach)
                edit%freeze=.true.
            case(transfer)
                if(forward)then
                    call import_branch(design,unit,edit,error)
                    close(unit)
                    return
                end if
            case default
                status=1
            end select
        end if
        close(unit)
        if(status/=0)return
        call apply_design_change(design,edit,forward,error)
        if(len(error)/=0.or..not.edit%move_frame)return
        frames%entries(edit%frame_index)%placement=merge(edit%base,edit%old_frame,forward)
    end subroutine

    ! Remap only selected outputs. Unselected upstream profiles remain private
    ! inputs, and copied frames never bind to a namesake in the destination.
    subroutine store_design_branch(source,roots,variants,keep,project,blob,error,offset)
        class(studio_design_t),intent(in) :: source
        integer,intent(in) :: roots(:),variants(:),keep
        character(*),intent(in) :: project
        type(history_blob),intent(out) :: blob
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(in) :: offset(3)
        real(rk) :: shift(3)
        type(design_binding),allocatable :: links(:)
        integer,allocatable :: ids(:),map(:)
        integer :: unit,status,i
        error='Could not copy feature definitions.'
        call create_history_blob(blob,unit,status,project)
        if(status/=0)return
        shift=0
        if(present(offset))shift=offset
        write(unit,iostat=status)transfer,keep,0,source%unit,shift
        if(status==0)call source%model%write_branch(unit,roots,ids,status)
        if(status==0)then
            allocate(map(0:source%model%definition_count()),source=0)
            map(ids)=[(keep+i,i=1,size(ids))]
            links=source%links(ids)
            links%variant=0
            links%stamp=0
            do i=1,size(links)
                links(i)%source=map(links(i)%source)
            end do
            links(map(roots)-keep)%variant=variants
            write(unit,iostat=status)links
        end if
        call finish_record(unit,status,blob,error)
    end subroutine

    subroutine import_branch(design,unit,edit,error)
        class(studio_design_t),intent(inout) :: design
        integer,intent(in) :: unit
        type(dimension_edit),intent(inout) :: edit
        character(:),allocatable,intent(out) :: error
        integer,allocatable :: ids(:)
        integer :: status,units,id,placed
        real(rk) :: shift(3)
        type(coordinate_frame) :: pose
        character(:),allocatable :: prefix,key
        error='The destination design has changed.'
        if(design%model%definition_count()/=edit%keep)return
        error='Could not read copied definitions.'
        read(unit,iostat=status)units,shift
        if(status/=0)return
        prefix='Copy'//integer_text(design%persistent_id(edit%keep+1))//'_'
        call design%model%read_design(unit,prefix,ids)
        call take_design_error(design,error)
        if(len(error)/=0)return
        call reserve_links(design,edit%keep+size(ids))
        read(unit,iostat=status)design%links(ids)
        if(status/=0)then
            call design%model%discard_appended(edit%keep)
            error='Could not read copied bindings.'
            return
        end if
        design%unit=units
        edit%outputs=pack(ids,design%links(ids)%variant>0)
        if(all(shift==0))return
        ! Duplicate with an offset is a Core move of the private copy.
        id=edit%outputs(1)
        key=design%model%name(id)
        call design%model%get_frame(key,pose)
        call design%model%move(prefix//'Copy placement',key,pose%vector_to_local(shift))
        call take_design_error(design,error)
        if(len(error)>0)then
            call design%model%discard_appended(edit%keep)
            return
        end if
        placed=design%model%definition_count()
        call reserve_links(design,placed)
        design%links(placed)=design_binding(kind=design%links(id)%kind,variant=design%links(id)%variant,source=id)
        design%links(id)%variant=0
        edit%outputs=[placed]
    end subroutine
end module studio_dimensions
