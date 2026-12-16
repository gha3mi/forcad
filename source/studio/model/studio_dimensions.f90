! The patch catalog owns a lazy Core design. Bind by handle and geometry
! revision, never by a user-visible patch name or its position in the tree.
module studio_dimensions
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: parametric_model, coordinate_frame, nurbs_curve, nurbs_surface, nurbs_volume, rk
    use studio_forcad, only: studio_native_patch, rectangle_shape, box_shape, circle_shape, arc_shape, &
        line_shape, cylinder_shape, tube_shape, extrude_operation, revolve_operation
    use studio_units, only: unitless, model_units, unit_symbol
    use studio_presentation_text, only: integer_text
    implicit none(type,external)
    private

    public :: studio_design_t, dimension_edit, dimension_field, feature_name, field_expression, &
        resolve_fields, apply_design_change, read_design_geometry, take_design_error

    type :: dimension_field
        character(:),allocatable :: name,formula
        logical :: angle=.false.
    end type

    type :: design_binding
        integer :: kind=0, variant=0, source=0
        integer(int64) :: stamp=0
        logical :: angle=.false.
    end type

    type :: studio_design_t
        type(parametric_model) :: model
        type(design_binding),allocatable :: links(:)
        integer :: unit=unitless
    end type

    ! Creation stores the field definitions and placement. A formula change
    ! stores only the two expressions and handles of replaced patches.
    type :: dimension_edit
        integer :: shape=0,kind=0,variant=0,source=0,keep=0
        type(coordinate_frame) :: placement
        real(rk) :: axis(3)=0,origin(3)=0
        type(dimension_field),allocatable :: fields(:)
        character(:),allocatable :: parameter,before,after
        integer,allocatable :: outputs(:)
    end type

contains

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

    subroutine take_design_error(design,error)
        class(studio_design_t),intent(inout) :: design
        character(:),allocatable,intent(out) :: error
        error=''
        if(design%model%err%ok)return
        error=design%model%message()
        call design%model%err%reset()
    end subroutine

    subroutine bind_fields(design,fields,error,values)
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
        call take_design_error(design,error)
        if(len(error)>0.or..not.present(values))return
        do i=1,size(fields)
            if(all(powers(:,i)==0))cycle
            if(fields(i)%angle)then
                if(any(powers(:,i)/=[0,1]))error='Expected an angle in degrees or radians.'
            else
                if(any(powers(:,i)/=[1,0]))error='Expected a length.'
            end if
            if(len(error)>0)return
        end do
    end subroutine

    ! Resolve all entries as one batch so later fields can drive earlier ones.
    subroutine resolve_fields(design,unit,kind,variant,labels,text,display,fields,values,error)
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
                f%formula=field_expression(text(i)(pos+1:),display,f%angle)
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
    subroutine apply_design_change(design,edit,forward,error,changed)
        class(studio_design_t),intent(inout) :: design
        type(dimension_edit),intent(in) :: edit
        logical,intent(in) :: forward
        character(:),allocatable,intent(out) :: error
        integer,optional,allocatable,intent(out) :: changed(:)
        type(design_binding),allocatable :: grown(:)
        character(:),allocatable :: key,profile,endpoint(:)
        integer :: i,id,capacity

        associate(model=>design%model,f=>edit%fields)
            if(allocated(edit%parameter))then
                if(forward)then
                    call model%set_parameter(edit%parameter,edit%after,changed)
                else
                    call model%set_parameter(edit%parameter,edit%before,changed)
                end if
                call take_design_error(design,error)
                return
            end if
            if(.not.forward)then
                call model%discard_appended(edit%keep)
                call take_design_error(design,error)
                return
            end if
            key=feature_name(edit%kind,edit%variant)
            error='This feature identifier is already in use.'
            if(model%id(key)/=0)return
            do i=1,size(f)
                if(f(i)%name==key)return
            end do
            call bind_fields(design,f,error)
            if(len(error)>0)return
            if(edit%source>0)profile=model%name(edit%source)
            select case(edit%shape)
            case(rectangle_shape)
                call model%rectangle(key,f(1)%name,f(2)%name,edit%placement)
            case(box_shape)
                call model%box(key,f(1)%name,f(2)%name,f(3)%name,edit%placement)
            case(circle_shape)
                call model%circle(key,f(1)%name,edit%placement)
            case(arc_shape)
                call model%arc(key,f(1)%name,f(2)%name,f(3)%name,edit%placement)
            case(cylinder_shape)
                call model%cylinder(key,f(1)%name,f(2)%name,edit%placement)
            case(tube_shape)
                call model%tube(key,f(1)%name,f(2)%name,f(3)%name,edit%placement)
            case(line_shape)
                if(size(f)==2)then
                    allocate(character(len(f(1)%name)+len(f(2)%name)+6)::endpoint(3))
                    endpoint(1)=f(1)%name//'*cos('//f(2)%name//')'
                    endpoint(2)=f(1)%name//'*sin('//f(2)%name//')'
                    endpoint(3)='0'
                    call model%line(key,[0,0,0],endpoint,edit%placement)
                else
                    allocate(character(max(len(f(1)%name),len(f(2)%name),len(f(3)%name)))::endpoint(3))
                    do i=1,3
                        endpoint(i)=f(i)%name
                    end do
                    call model%line(key,edit%origin,endpoint,edit%placement)
                end if
            case(-extrude_operation)
                call model%extrude(key,profile,f(1)%name,direction=edit%axis)
            case(-revolve_operation)
                call model%revolve(key,profile,edit%axis,f(1)%name,edit%origin)
            case default
                error='Unsupported linked feature.'
                call model%discard_appended(edit%keep)
                return
            end select
            call take_design_error(design,error)
            id=model%id(key)
            if(len(error)>0.or.id<=edit%keep+size(f))then
                if(len(error)==0)error='Choose a parameter name distinct from the feature.'
                call model%discard_appended(edit%keep)
                return
            end if
            capacity=0
            if(allocated(design%links))capacity=size(design%links)
            if(id>capacity)then
                allocate(grown(max(id,16,2*capacity)))
                if(capacity>0)grown(:capacity)=design%links
                call move_alloc(grown,design%links)
            end if
            do i=1,size(f)
                design%links(edit%keep+i)=design_binding(angle=f(i)%angle)
            end do
            design%links(id)=design_binding(kind=edit%kind,variant=edit%variant,source=edit%source)
        end associate
    end subroutine
end module studio_dimensions
