module forcad_studio_mcp_arguments
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_c_binding, only: dp=>c_double
    use forcad_core, only: frame_t => frame
    use forcad_studio_coordinate_frames, only: frame_collection
    use forcad_studio_units, only: unitless,unit_ft,unit_symbol,display_length
    use qt, only: QJsonValue_String, QJsonObject, QJsonArray, QJsonValue_Array, QJsonValue_Bool, QJsonValue_Double, &
        QJsonValue_Object, qt_string

    implicit none(type, external)
    private

    public :: describe_frame,mcp_coordinates,read_coordinates,describe_coordinates,describe_point,insert_numbers,unit_name
    character(4),parameter,public :: constraint_keys(5)=[character(4)::"free","x","y","z","xy"]
    type :: mcp_coordinates
        type(frame_t) :: frame
        character(:),allocatable :: name
        integer :: model_unit,unit
    contains
        procedure :: local_position
    end type

    public :: frame_argument,read_geometry_identity,number_rows,read_orbit
    character(*),parameter,public :: orbit_fields='frames|fps|fps_denominator|rotation_degrees|axis|pivot|translation|include_endpoint'
    public :: only_fields, bounded_integer, number_arg, vector_arg, real_array_arg, integer_array_arg, optional_boolean, axis_number

contains

    subroutine read_orbit(args,motion,relative,error)
        use forcad_render, only: frame_plan
        use forcad_studio_units, only: radians_per_degree
        type(QJsonObject),intent(in) :: args
        type(frame_plan),intent(out) :: motion
        logical,intent(out) :: relative
        character(:),allocatable,intent(out) :: error
        real(dp) :: angle

        error='Supply positive integer frames and fps with a finite rotation_degrees.'
        motion%frames=bounded_integer(args,'frames',1,huge(0))
        motion%numerator=bounded_integer(args,'fps',1,huge(0))
        if(.not.number_arg(args,'rotation_degrees',angle))return
        motion%denominator=bounded_integer(args,'fps_denominator',1,huge(0),1)
        if(min(motion%frames,motion%numerator,motion%denominator)<=0)return
        motion%rotation=angle*radians_per_degree
        error='Use a boolean include_endpoint and finite World vectors. Supply a nonzero axis and pivot together.'
        if(.not.optional_boolean(args,'include_endpoint'))return
        motion%include_endpoint=args%boolValue('include_endpoint',.true.)
        relative=.not.args%contains('axis')
        if(relative.neqv.(.not.args%contains('pivot')))return
        if(.not.relative)then
            if(.not.vector_arg(args,'axis',motion%axis))return
            if(.not.vector_arg(args,'pivot',motion%pivot))return
        end if
        if(args%contains('translation'))then
            if(.not.vector_arg(args,'translation',motion%translation))return
        end if
        if(motion%is_valid())error=''
    end subroutine read_orbit

    subroutine read_coordinates(args,frames,model_unit,coordinates,error,lattice_frame)
        type(QJsonObject),intent(in) :: args
        type(frame_collection),intent(in) :: frames
        integer,intent(in) :: model_unit
        type(mcp_coordinates),intent(out) :: coordinates
        character(:),allocatable,intent(out) :: error
        type(frame_t),optional,intent(in) :: lattice_frame
        character(:),allocatable :: name
        integer :: id
        error='arguments.working_frame: supply true or false and omit frame, or use frame on its own.'
        if(.not.optional_boolean(args,'working_frame'))return
        if(args%contains('frame').and.args%contains('working_frame'))return
        coordinates%name='World'
        if(args%contains('frame'))then
            name=args%stringValue('frame')
            if(name=='lattice'.and.present(lattice_frame))then
                coordinates%frame=lattice_frame
                coordinates%name='lattice'
            else
                error='arguments.frame: supply World, a saved frame name, or a valid temporary frame definition.'
                if(.not.frame_argument(args,'frame',frames,coordinates%frame))return
                coordinates%name=trim(adjustl(name))
                if(args%valueType('frame')==QJsonValue_Object)coordinates%name='Temporary frame'
            end if
        else if(args%boolValue('working_frame',.false.))then
            coordinates%frame=frames%current()
            coordinates%name=frames%name_at(frames%active)
        end if
        coordinates%model_unit=model_unit
        coordinates%unit=model_unit
        if(args%contains('unit'))then
            do id=unitless+1,unit_ft
                if(args%stringValue('unit')==unit_symbol(id))exit
            end do
            error='arguments.unit: choose mm, cm, m, in or ft, or omit unit for project coordinates.'
            if(id>unit_ft)return
            error='arguments.unit: set the project model unit before supplying a physical length unit.'
            if(model_unit==unitless)return
            coordinates%unit=id
        end if
        error=''
    end subroutine

    subroutine describe_coordinates(args,coordinates,result)
        type(QJsonObject),intent(in) :: args
        type(mcp_coordinates),intent(in) :: coordinates
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: definition
        if(args%valueType('frame')==QJsonValue_Object)then
            definition=args%objectValue('frame')
            call result%insert('frame',definition)
            call definition%delete()
        else
            call result%insert('frame',coordinates%name)
        end if
        call result%insert('unit',unit_name(coordinates%unit))
        call result%insert('model_unit',unit_name(coordinates%model_unit))
    end subroutine

    pure function local_position(self,world) result(local)
        class(mcp_coordinates),intent(in) :: self
        real(dp),intent(in) :: world(3)
        real(dp) :: local(3)
        local=display_length(self%frame%point_to_local(world),self%model_unit,self%unit)
    end function

    subroutine describe_point(item,world,coordinates)
        type(QJsonObject),intent(inout) :: item
        real(dp),intent(in) :: world(3)
        type(mcp_coordinates),intent(in) :: coordinates
        call insert_numbers(item,'position',coordinates%local_position(world))
        call insert_numbers(item,'world_position',world)
    end subroutine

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

    function unit_name(unit) result(name)
        integer,intent(in) :: unit
        character(:),allocatable :: name

        name=trim(unit_symbol(unit))
        if(name=='')name='unitless'
    end function unit_name

    subroutine describe_frame(item,name,frame)
        type(QJsonObject),intent(inout) :: item
        character(*),intent(in) :: name
        type(frame_t),intent(in) :: frame
        call item%insert('name',name)
        call insert_numbers(item,'origin',frame%origin)
        call insert_numbers(item,'x_direction',frame%axes(:,1))
        call insert_numbers(item,'z_direction',frame%axes(:,3))
    end subroutine describe_frame

    logical function frame_argument(args,key,frames,frame,name) result(ok)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        type(frame_collection),intent(in) :: frames
        type(frame_t),intent(out) :: frame
        character(:),allocatable,optional,intent(out) :: name
        type(QJsonObject) :: definition
        real(dp) :: origin(3),x(3),z(3)
        integer :: i
        ok=.false.
        select case(args%valueType(key))
        case(QJsonValue_String)
            i=frames%index_of(args%stringValue(key))
            if(i<0)return
            frame=frames%placement_at(i)
            if(present(name))name=frames%name_at(i)
            ok=.true.
        case(QJsonValue_Object)
            definition=args%objectValue(key)
            ok=only_fields(definition,'|origin|x_direction|z_direction|')
            if(ok)ok=vector_arg(definition,'origin',origin)
            if(ok)ok=vector_arg(definition,'x_direction',x)
            if(ok)ok=vector_arg(definition,'z_direction',z)
            call definition%delete()
            if(ok)call frame%define(origin,x,z,ok)
            if(ok.and.present(name))name='Temporary frame'
        case default
            return
        end select
    end function frame_argument

    logical function only_fields(args,allowed) result(valid)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: allowed
        type(qt_string),allocatable :: keys(:)
        integer :: i

        keys=args%keys()
        valid=.false.
        do i=1,size(keys)
            if(len(keys(i)%s)==0.or.index(keys(i)%s,'|')>0)return
            if(index(allowed,'|'//keys(i)%s//'|')==0)return
        end do
        valid=.true.
    end function only_fields

    integer function bounded_integer(args,key,low,high,fallback) result(value)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        integer,intent(in) :: low,high
        integer,intent(in),optional :: fallback

        value=-1
        if(present(fallback).and..not.args%contains(key))then
            value=fallback
            return
        end if
        if(args%valueType(key)/=QJsonValue_Double)return
        value=args%intValue(key,fallback=-1)
        if(value<low.or.value>high)value=-1
    end function bounded_integer

    logical function number_arg(args,key,value) result(valid)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        real(dp),intent(out) :: value

        value=0.0_dp
        valid=args%valueType(key)==QJsonValue_Double
        if(.not.valid)return
        value=args%doubleValue(key)
        valid=ieee_is_finite(value)
    end function number_arg

    logical function vector_arg(args,key,vector) result(valid)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        real(dp),intent(out) :: vector(3)
        real(dp), allocatable :: values(:)

        vector=0.0_dp
        valid=real_array_arg(args,key,values,3)
        if(valid)vector=values
    end function vector_arg

    logical function number_rows(args,key,values,columns,rows,pad) result(valid)
        use forcad_studio_system_memory, only: operation_memory_budget
        type(QJsonObject), intent(in) :: args
        character(*), intent(in) :: key
        real(dp),allocatable,intent(out) :: values(:,:)
        integer,intent(in) :: columns
        integer,optional,intent(in) :: rows
        logical,optional,intent(in) :: pad
        type(QJsonArray) :: array,row
        real(dp),allocatable :: data(:)
        integer :: i,j,n,minimum,status

        valid=.false.
        if(columns<1.or.args%valueType(key)/=QJsonValue_Array)return
        minimum=columns
        if(present(pad))then
            if(pad)minimum=1
        end if
        array=args%arrayValue(key)
        n=array%size()
        valid=n>0.and.n<=operation_memory_budget()/columns/(storage_size(0.0_dp)/8)
        if(present(rows))valid=valid.and.n==rows
        if(valid)then
            allocate(values(n,columns),source=0.0_dp,stat=status)
            valid=status==0
        end if
        do i=1,n
            if(.not.valid)exit
            valid=array%typeAt(i-1)==QJsonValue_Array
            if(.not.valid)exit
            row=array%arrayAt(i-1)
            valid=row%size()>=minimum.and.row%size()<=columns
            if(valid)valid=all([(row%typeAt(j)==QJsonValue_Double,j=0,row%size()-1)])
            if(valid)then
                data=row%toDoubles()
                valid=all(ieee_is_finite(data))
                if(valid)values(i,:size(data))=data
            end if
            call row%delete()
        end do
        call array%delete()
    end function number_rows

    logical function real_array_arg(args,key,values,required_size) result(valid)
        type(QJsonObject), intent(in) :: args
        character(*), intent(in) :: key
        real(dp), allocatable, intent(out) :: values(:)
        integer, intent(in), optional :: required_size
        type(QJsonArray) :: array
        integer :: i,n

        valid=.false.
        if(args%valueType(key)/=QJsonValue_Array)return
        array=args%arrayValue(key)
        n=array%size()
        if(present(required_size))then
            if(n/=required_size)then
                call array%delete()
                return
            end if
        end if
        valid=n>0.and.all([(array%typeAt(i-1)==QJsonValue_Double,i=1,n)])
        if(valid)then
            values=array%toDoubles()
            valid=all(ieee_is_finite(values))
        end if
        call array%delete()
    end function real_array_arg

    logical function integer_array_arg(args,key,values,min_size,max_size,high,minimum) result(valid)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        integer,allocatable,intent(out) :: values(:)
        integer,intent(in) :: min_size,max_size,high
        integer,intent(in),optional :: minimum
        type(QJsonArray) :: array
        real(dp),allocatable :: numbers(:)
        integer :: n,i,low

        valid=.false.
        low=1
        if(present(minimum))low=minimum
        if(args%valueType(key)/=QJsonValue_Array)return
        array=args%arrayValue(key)
        n=array%size()
        if(n>=min_size.and.n<=max_size)then
            if(all([(array%typeAt(i-1)==QJsonValue_Double,i=1,n)]))then
                numbers=array%toDoubles()
                if(all(ieee_is_finite(numbers)))then
                    if(all(numbers>=real(low,dp).and.numbers<=real(high,dp)))then
                        values=int(numbers)
                        valid=all(real(values,dp)==numbers)
                    end if
                end if
            end if
        end if
        call array%delete()
    end function integer_array_arg

    logical function optional_boolean(args,key) result(valid)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        valid=.not.args%contains(key).or.args%valueType(key)==QJsonValue_Bool
    end function optional_boolean

    integer function axis_number(name,axes) result(axis)
        character(*),intent(in) :: name,axes
        axis=0
        if(len(name)==1)axis=index(axes,name)
    end function axis_number

    logical function read_geometry_identity(args,kind,id) result(valid)
        type(QJsonObject), intent(in) :: args
        character(:), allocatable, intent(out) :: kind
        integer, intent(out) :: id
        type(QJsonObject) :: target

        valid=.false.
        id=0
        if(args%valueType('target')/=QJsonValue_Object)return
        target=args%objectValue('target')
        kind=target%stringValue('kind')
        id=bounded_integer(target,'id',1,huge(1))
        valid=only_fields(target,'|kind|id|').and.id>0.and.len(kind)>0
        call target%delete()
    end function read_geometry_identity

end module forcad_studio_mcp_arguments
