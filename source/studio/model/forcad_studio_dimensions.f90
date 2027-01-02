! The patch catalog owns a lazy Core design. Bind by handle and geometry
! revision, never by a user-visible patch name or its position in the tree.
module forcad_studio_dimensions
    use fordebug, only: debug
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: minimum_twist,feature,sketch_constraint,pattern_t => pattern, linear_pattern, model_t => model, frame_t => frame, curve_t => curve, &
        surface_t => surface, volume_t => volume, rk
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_primitives, only: rectangle_shape, box_shape, circle_shape, arc_shape, line_shape, cylinder_shape, &
        tube_shape
    use forcad_studio_core_create, only: extrude_operation, revolve_operation, sweep_operation, loft_operation
    use forcad_studio_history_storage, only: history_blob,create_history_blob,open_history_blob,release_history_blob
    use forcad_studio_project_stream, only: write_text,read_text,remaining_file_units,integer_units
    use forcad_studio_units, only: radians_per_degree, unitless, model_units, unit_symbol
    use forcad_studio_labels, only: integer_text
    implicit none(type,external)
    private

    public :: store_design_change,replay_design_change,store_design_branch,store_model_branch,supported_design,model_binding,frame_key
    ! Stable shape tag in the Studio edit stream, independent of Core operations.
    integer, parameter, public :: deformation_shape=-35,sketch_shape=-39,sketch_edge_shape=-40
    public :: studio_design_t, dimension_edit, dimension_field, feature_name, field_expression, &
        resolve_fields, apply_design_change, read_design_geometry, take_design_error

    type :: dimension_field
        character(:),allocatable :: name,formula
        logical :: angle=.false.,number=.false.
    end type

    integer,parameter :: creation=1,formula_change=2,frame_change=3,detach=4,transfer=5,pattern_change=9,adopt=10

    integer,parameter,public :: add_parameter=6,rename_parameter=7,delete_parameter=8
    integer,parameter,public :: retired=-2

    type :: design_binding
        integer :: kind=0, variant=0, source=0
        logical :: frozen=.false.,independent=.false.,number=.false.,pattern=.false.,deformation=.false.,sketch=.false.
        integer(int64) :: stamp=0
        logical :: angle=.false.,multiple=.false.
    end type

    type :: studio_design_t
        type(model_t) :: model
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
        type(frame_t) :: placement,base,old_frame
        logical :: move_frame=.false.,freeze=.false.
        real(rk) :: axis(3)=0,origin(3)=0
        real(rk),allocatable :: vertices(:,:)
        type(sketch_constraint),allocatable :: constraints(:)
        logical :: closed=.false.,matched=.false.
        integer,allocatable :: profiles(:)
        type(pattern_t),allocatable :: pattern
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
        hi=design%model%feature_count()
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

        if(size(fields)==0)then
            error=''
            return
        end if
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
            call design%model%set_parameter(names,formulas)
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
            allocate(curve_t::object%geometry)
            select type(g=>object%geometry)
            type is(curve_t)
                call design%model%curve(name,g)
            end select
        case(2)
            allocate(surface_t::object%geometry)
            select type(g=>object%geometry)
            type is(surface_t)
                call design%model%surface(name,g)
            end select
        case(3)
            allocate(volume_t::object%geometry)
            select type(g=>object%geometry)
            type is(volume_t)
                call design%model%volume(name,g)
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
            if(edit%shape==-sweep_operation)then
                reference=key//' attachment'
                error='Choose a distinct name for the sweep attachment.'
                if(model%id(reference)/=0)return
                call model%set_frame(reference,edit%base)
                call take_design_error(design,error,diagnostic)
                if(len(error)>0)return
                frame=model%id(reference)
            else if(edit%frame_index>0.or.edit%shape==deformation_shape)then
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
                deformation=edit%shape==deformation_shape,sketch=edit%shape==sketch_shape,multiple=allocated(edit%profiles))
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
                pattern_id=model%feature_count()+1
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
        integer :: i,n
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
            case(sketch_shape)
                n=1
                do i=1,size(f)
                    n=max(n,len(f(i)%name))
                end do
                allocate(character(n)::endpoint(size(f)))
                do i=1,size(f)
                    endpoint(i)=f(i)%name
                end do
                call model%sketch(key,edit%vertices,edit%constraints,endpoint,edit%closed,frame_name=reference)
            case(sketch_edge_shape)
                call model%sketch_edge(key,profile,edit%handle)
            case(deformation_shape)
                allocate(character(max(len(f(1)%name),len(f(2)%name),len(f(3)%name)))::endpoint(3))
                do i=1,3
                    endpoint(i)=f(i)%name
                end do
                call model%deform(key,profile,edit%handle,endpoint,counts=edit%nc,row=edit%row, &
                    handle_weight=f(4)%name,frame_name=reference)
            case(-sweep_operation)
                if(size(f)==0)then
                    call model%sweep(key,profile,model%name(edit%profiles(2)),frame_name=reference)
                else
                    call model%sweep(key,profile,model%name(edit%profiles(2)),minimum_twist,f(1)%name,reference)
                end if
            case(-loft_operation)
                n=1
                do i=1,size(edit%profiles)
                    n=max(n,len(model%name(edit%profiles(i))))
                end do
                allocate(character(n)::endpoint(size(edit%profiles)))
                do i=1,size(edit%profiles)
                    endpoint(i)=model%name(edit%profiles(i))
                end do
                call model%loft(key,endpoint,degree=f(1)%name,match=edit%matched)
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
                associate(p=>edit%pattern)
                    write(unit,iostat=status)p%mode,p%copies,p%direction,p%origin,p%rotation/radians_per_degree,p%spacing, &
                        edit%axis,edit%pattern_ids
                end associate
                if(status==0)call write_text(unit,edit%after,status)
            case(creation)
                write(unit,iostat=status)edit%shape,edit%kind,edit%variant,edit%source,edit%placement,edit%axis,edit%origin, &
                    edit%frame_index,edit%base,size(edit%fields)
                if(status==0.and.allocated(edit%profiles))then
                    write(unit,iostat=status)size(edit%profiles),edit%matched,edit%profiles
                end if
                if(status==0.and.edit%shape==deformation_shape)write(unit,iostat=status)edit%handle,edit%row,edit%nc
                if(status==0.and.edit%shape==sketch_edge_shape)write(unit,iostat=status)edit%handle
                if(status==0.and.edit%shape==sketch_shape)then
                    write(unit,iostat=status)shape(edit%vertices),size(edit%constraints),edit%closed,edit%vertices,edit%constraints
                end if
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
        use forcad_studio_coordinate_frames, only: frame_collection
        class(studio_design_t),intent(inout) :: design
        type(history_blob),intent(in) :: blob
        logical,intent(in) :: forward
        type(dimension_edit),intent(out) :: edit
        character(:),allocatable,intent(out) :: error
        type(frame_collection),optional,intent(inout) :: frames
        integer :: unit,status,action,n,i,rows,cols,rules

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
                associate(p=>edit%pattern)
                    read(unit,iostat=status)p%mode,p%copies,p%direction,p%origin,p%rotation,p%spacing,edit%axis,edit%pattern_ids
                    if(status==0)p%rotation=p%rotation*radians_per_degree
                end associate
                if(status==0)then
                    if(edit%pattern%copies<1.or.edit%pattern%copies>n)status=1
                end if
                if(status==0)call read_text(unit,edit%after,status)
            case(creation)
                read(unit,iostat=status)edit%shape,edit%kind,edit%variant,edit%source,edit%placement,edit%axis,edit%origin, &
                    edit%frame_index,edit%base,n
                if(status==0.and.any(edit%shape==[-sweep_operation,-loft_operation]))then
                    read(unit,iostat=status)rows,edit%matched
                    if(status==0)then
                        if(rows<2.or.rows>remaining_file_units(unit)/integer_units)status=1
                        if(edit%shape==-loft_operation.and.n/=1)status=1
                        if(edit%shape==-sweep_operation.and.(rows/=2.or.n>1))status=1
                    end if
                    if(status==0)allocate(edit%profiles(rows),stat=status)
                    if(status==0)read(unit,iostat=status)edit%profiles
                    if(status==0)then
                        if(any(edit%profiles<1.or.edit%profiles>edit%keep))status=1
                    end if
                end if
                if(status==0.and.edit%shape==deformation_shape)then
                    if(n/=4)status=1
                    if(status==0)read(unit,iostat=status)edit%handle,edit%row,edit%nc
                end if
                if(status==0.and.edit%shape==sketch_edge_shape)read(unit,iostat=status)edit%handle
                if(status==0.and.edit%shape==sketch_shape)then
                    read(unit,iostat=status)rows,cols,rules,edit%closed
                    if(status==0)then
                        if(rows<2.or.cols<2.or.cols>3.or.rules<1.or. &
                            rows+int(rules,int64)>remaining_file_units(unit)/integer_units)status=1
                    end if
                    if(status==0)allocate(edit%vertices(rows,cols),stat=status)
                    if(status==0)allocate(edit%constraints(rules),stat=status)
                    if(status==0)read(unit,iostat=status)edit%vertices,edit%constraints
                end if
                if(status==0)then
                    if(n==0.and..not.any(edit%shape==[sketch_shape,sketch_edge_shape,-sweep_operation]))status=1
                    if(n<0.or.n>remaining_file_units(unit)/integer_units)status=1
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
            case(transfer,adopt)
                if(forward)then
                    call import_branch(design,unit,edit,error,action==adopt)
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

    ! Validate the Studio construction vocabulary before Core evaluates it.
    ! Profile and frame references are acyclic by construction. Parameters
    ! may refer forward and are sorted and checked by Core.
    logical function supported_design(id,op,source,frame_id,arity,detached) result(ok)
        character(*),intent(in) :: op
        integer,intent(in) :: id,source,frame_id,arity
        logical,intent(in) :: detached
        ok=.false.
        if(detached)then
            ok=op=='instance'
            return
        end if
        if(source>=id.or.frame_id>=id)return
        select case(op)
        case('parameter','frame')
            ok=source==0.and.frame_id==0
        case('sketch')
            ! A sketch has no geometry input. Core stores the optional frame
            ! as its sole parent and exposes it through feature%frame_id().
            ok=frame_id==0
        case('rectangle','circle','box','arc','cylinder','tube','polyline','line')
            ! A named frame is the sole source unless a local placement is
            ! supplied as well. In that case Core stores the frame separately.
            ok=(source==0.or.frame_id==0).and.(op/='line'.or.arity==6)
        case('deform')
            ok=source>0.and.(arity==7.or.arity==8)
        case('pattern')
            ok=source>0.and.frame_id==0.and.arity==8
        case('extrude','instance','sketch_edge','end_face','boundary','loft','fill','fillet','chamfer', &
             'refine','insert_knot','split','extract','section','weight')
            ok=source>0.and.frame_id==0
        case('sweep','revolve','move','rotate','scale','mirror','affine','move_control')
            ok=source>0
        case default
            return
        end select
    end function

    ! Remap only selected outputs. Unselected upstream profiles remain private
    ! inputs, and copied frames never bind to a namesake in the destination.
    subroutine store_design_branch(source,roots,variants,keep,project,blob,error,offset)
        class(studio_design_t),intent(in) :: source
        integer,intent(in) :: roots(:),variants(:),keep
        character(*),intent(in) :: project
        type(history_blob),intent(out) :: blob
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(in) :: offset(3)
        call store_model_branch(source%model,source%unit,roots,variants,keep,project,blob,error,source%links,offset)
    end subroutine

    ! Reuse the Core branch stream for both a copy (private names) and
    ! publication of selected outputs from a user-defined model (original names).
    subroutine store_model_branch(model,units,roots,variants,keep,project,blob,error,bindings,offset)
        type(model_t),intent(in) :: model
        integer,intent(in) :: units,roots(:),variants(:),keep
        character(*),intent(in) :: project
        type(history_blob),intent(out) :: blob
        character(:),allocatable,intent(out) :: error
        type(design_binding),optional,intent(in) :: bindings(:)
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
        write(unit,iostat=status)merge(transfer,adopt,present(bindings)),keep,0,units,shift
        if(status==0)call model%write_branch(unit,roots,ids,status)
        if(status==0)then
            allocate(map(0:model%feature_count()),source=0)
            map(ids)=[(keep+i,i=1,size(ids))]
            if(present(bindings))then
                links=bindings(ids)
                links%variant=0
                links%stamp=0
            else
                allocate(links(size(ids)))
                do i=1,size(ids)
                    call model_binding(model,ids(i),links(i),status)
                    if(status/=0)exit
                end do
            end if
            if(status==0)then
                do i=1,size(links)
                    links(i)%source=map(links(i)%source)
                end do
                links(map(roots)-keep)%variant=variants
                write(unit,iostat=status)links
            end if
        end if
        call finish_record(unit,status,blob,error)
    end subroutine

    ! Project files and adopted Core branches must support the same
    ! feature graph. Only saved projects carry editor-specific flags.
    subroutine model_binding(model,id,link,status,flags)
        use forcad_core, only: circular_pattern,pattern_step,pattern_extent
        type(model_t),intent(in) :: model
        integer,intent(in) :: id
        type(design_binding),intent(out) :: link
        integer,intent(out) :: status
        integer,optional,intent(in) :: flags
        type(feature) :: info,parent
        character(:),allocatable :: op
        real(rk) :: value
        integer :: powers(2)
        logical :: found

        status=1
        call model%feature(id,info)
        op=info%operation()
        if(op=='frame'.and..not.present(flags))then
            if(index(model%name(id),'Frame ')==1)return
        end if
        link%kind=merge(-1,info%rank(),op=='frame')
        link%source=info%source()
        link%frozen=info%is_detached()
        link%sketch=op=='sketch'
        link%multiple=op=='sweep'.or.op=='loft'.or.op=='fill'
        if(link%multiple)then
            ! Studio replays and exports definitions in dependency order.
            if(any(info%sources()>=id))return
        end if
        link%pattern=op=='pattern'
        link%deformation=op=='deform'
        if(link%source==0.and.info%frame_id()>0)then
            call model%feature(info%frame_id(),parent)
            if(parent%operation()/='frame')return
        end if
        if(link%pattern)then
            if(link%source<1.or.link%source>=id)return
            call model%feature(link%source,parent)
            link%kind=parent%rank()
            if(link%kind<1.or.link%kind>3)return
            if(.not.info%has_pattern())return
            associate(p=>info%pattern())
                if(.not.any(p%mode==[linear_pattern,circular_pattern]))return
                if(.not.any(p%spacing==[pattern_step,pattern_extent]))return
                if(p%copies<1.or.info%has_expression(1))return
                if(info%input_value(1)/=p%copies)return
            end associate
        end if
        if(present(flags))then
            if(op/='parameter'.and.flags/=0)return
            link%angle=btest(flags,0)
            link%independent=btest(flags,1)
            link%number=btest(flags,2)
            if(link%number.and.link%angle)return
        else if(op=='parameter')then
            call model%parameter(id,value,found,powers)
            if(.not.found)return
            link%independent=.true.
            link%number=all(powers==0)
            link%angle=all(powers==[0,1])
            if(.not.(link%number.or.link%angle.or.all(powers==[1,0])))return
        end if
        status=0
    end subroutine

    subroutine import_branch(design,unit,edit,error,preserve_names)
        class(studio_design_t),intent(inout) :: design
        integer,intent(in) :: unit
        type(dimension_edit),intent(inout) :: edit
        character(:),allocatable,intent(out) :: error
        logical,intent(in) :: preserve_names
        integer,allocatable :: ids(:)
        integer :: status,units,id,placed
        real(rk) :: shift(3)
        type(frame_t) :: pose
        character(:),allocatable :: prefix,key
        error='The destination design has changed.'
        if(design%model%feature_count()/=edit%keep)return
        error='Could not read copied definitions.'
        read(unit,iostat=status)units,shift
        if(status/=0)return
        prefix='Copy'//integer_text(design%persistent_id(edit%keep+1))//'_'
        if(preserve_names)prefix=''
        call design%model%read_design(unit,prefix,ids,accept=supported_design)
        if(design%model%err%ok)call design%model%set_length_unit(trim(model_units(units)))
        call take_design_error(design,error)
        if(len(error)/=0)then
            if(design%model%feature_count()>edit%keep)call design%model%discard_appended(edit%keep)
            return
        end if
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
        call design%model%frame(key,pose)
        call design%model%move(prefix//'Copy placement',key,pose%vector_to_local(shift))
        call take_design_error(design,error)
        if(len(error)>0)then
            call design%model%discard_appended(edit%keep)
            return
        end if
        placed=design%model%feature_count()
        call reserve_links(design,placed)
        design%links(placed)=design_binding(kind=design%links(id)%kind,variant=design%links(id)%variant,source=id)
        design%links(id)%variant=0
        edit%outputs=[placed]
    end subroutine
end module forcad_studio_dimensions
