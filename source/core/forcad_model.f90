!> An optional, associative design model above the direct NURBS API.
!! A setter evaluates its dependent subgraph immediately. set_parameters
!! accepts simultaneous edits, including forward references. On failure
!! the previous definitions and outputs survive. Inspect the diagnostic
!! and call model%err%reset() before the next edit.
!!
!! Names are case insensitive. Bare lengths use model coordinates. The
!! default length unit for explicit quantities is mm. Call set_length_unit
!! before adding definitions to choose another unit or unitless geometry.
!!
!! ```fortran
!! use forcad, only: rk, parametric_model, nurbs_volume
!! type(parametric_model) :: design
!! type(nurbs_volume) :: solid
!!
!! call design%set_parameter('Width', '20 mm')
!! call design%set_parameter('Length', '2 * Width')
!! call design%rectangle('Profile', 'Width', 'Length')
!! call design%extrude('Solid', 'Profile', '5 mm')
!! call design%set_value('Width', 30.0_rk)
!! if (.not.design%err%ok) error stop design%message()
!! call design%get_volume('Solid', solid)
!! ```
!!
!! The resulting solid measures 30 by 60 by 5 mm. Getters return independent
!! copies. Request a new copy after an edit when the named revision changes.
!! Reusing a feature name edits the same operation. Use set_parameter to
!! change a formula and set_value to adjust only a driving literal.
!! Supported expressions include +, -, *, /, parentheses, pi, abs, sqrt,
!! min, max, sin, cos and tan. Use mm, cm, m, in, ft, deg or rad after
!! numbers. Trigonometric functions take angles or scalar radians.
!!
!! References are local to the model. For example, a datum anchored on
!! the top face follows the profile when its dimensions change.
!!
!! ```fortran
!! call design%boundary('Top', 'Solid', 'w_max')
!! call design%point('Center', 'Top', [0.5_rk, 0.5_rk])
!! call design%set_frame('Seat', source='Center')
!! call design%circle('Rim', 'Width / 4', frame_name='Seat')
!! ```
!!
!! Use id and name for lookups and dependencies for direct relationships.
!! A pattern needs an explicit instance before selecting a face or point.
!! Reissue a selector with the same name to change the attachment. Detach
!! holds the last exact result, with downstream links still live.
!! write_design and read_design use native unformatted streams with the
!! same numerical representation. A prefix allows independent copies.
module forcad_model
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fordebug, only: debug
    use forcad_kinds, only: rk
    use forcad_parameters, only: name_index, expression, quantity, compile_expression, evaluate_expression, &
        length_scale, valid_parameter_name, replace_literal, remap_expression
    use forcad_utils, only: coordinate_frame, make_coordinate_frame
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume
    use forcad_nurbs_construction, only: extrude, geometry_pattern, pattern_placement, apply_pattern_placement, mirror_copy
    use forcad_multipatch, only: connection_side
    implicit none
    private
    public :: parametric_model

    integer, parameter :: scalar=1, rectangle=2, circle=3, box=4, extrusion=5, end_face=6
    integer, parameter :: work_frame=7, boundary=8, point=9, pattern=10, instance=11

    character(*), parameter :: signature='ForCAD design 1'

    type :: id_list
        integer, allocatable :: ids(:)
        integer :: count=0
    contains
        procedure :: append
        procedure :: remove
    end type

    type :: definition
        integer :: op=scalar, source=0, selector=0
        logical :: detached=.false.
        real(rk) :: parameters(3)=0
        type(geometry_pattern), allocatable :: placement
        type(coordinate_frame) :: frame
        type(expression), allocatable :: args(:)
        integer, allocatable :: parents(:)
    end type

    type :: geometry
        type(coordinate_frame) :: frame
        real(rk) :: lengths(3)=0.0_rk
        type(nurbs_curve), allocatable :: curve
        type(nurbs_surface), allocatable :: surface
        type(nurbs_volume), allocatable :: volume
    end type

    type :: node
        type(definition), allocatable :: rule
        type(geometry), allocatable :: output
        type(id_list) :: users
        integer(int64) :: revision=0
        integer :: pending=-1
        logical :: editing=.false.
    end type

    ! Setters exchange only the changed definitions. The old geometry is
    ! moved, never copied, into rollback storage until evaluation succeeds.
    type :: edit
        integer :: id=0
        type(definition), allocatable :: rule
    end type

    type :: previous_result
        type(quantity) :: number
        type(geometry), allocatable :: output
        integer(int64) :: revision
    end type

    type :: parametric_model
        private
        type(debug), public :: err
        type(name_index) :: names
        type(node), allocatable :: nodes(:)
        type(quantity), allocatable :: numbers(:)
        integer :: count=0, evaluated=0, rebuilt=0
        integer(int64) :: generation=0
        real(rk) :: scale=0.001_rk
        character(2) :: unit='mm'
        character(:), allocatable :: diagnostic
    contains
        procedure :: id => model_id
        procedure :: name => model_name
        procedure :: dependencies
        procedure :: rename => rename_definition
        procedure :: detach
        procedure :: write_design
        procedure :: read_design
        procedure :: set_frame
        procedure :: get_frame
        procedure :: point => define_point
        procedure :: get_point
        procedure :: boundary => define_boundary
        procedure :: pattern => define_pattern
        procedure :: instance => define_instance
        procedure :: set_length_unit
        procedure :: set_parameter
        procedure :: set_parameters
        procedure :: get_parameter
        procedure :: set_value
        procedure :: get_count
        procedure :: rectangle => define_rectangle
        procedure :: circle => define_circle
        procedure :: box => define_box
        procedure :: extrude => define_extrusion
        procedure :: end_face => define_end_face
        procedure :: get_curve
        procedure :: get_surface
        procedure :: get_volume
        procedure :: revision
        procedure :: statistics
        procedure :: message
    end type

contains

    subroutine append(self,id)
        class(id_list), intent(inout) :: self
        integer, intent(in) :: id
        integer, allocatable :: grown(:)
        if (.not.allocated(self%ids)) allocate(self%ids(4))
        if (self%count==size(self%ids)) then
            allocate(grown(2*self%count))
            grown(:self%count)=self%ids
            call move_alloc(grown,self%ids)
        end if
        self%count=self%count+1
        self%ids(self%count)=id
    end subroutine

    subroutine remove(self,id)
        class(id_list), intent(inout) :: self
        integer, intent(in) :: id
        integer :: i
        i=findloc(self%ids(:self%count),id,dim=1)
        if (i==0) return
        self%ids(i)=self%ids(self%count)
        self%count=self%count-1
    end subroutine

    subroutine fail(self,detail)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: detail
        self%diagnostic=detail
        call self%err%set(code=100,severity=1,category='forcad_model',location='parametric_model', &
            message=detail,suggestion='Correct the definition and retry the edit.')
    end subroutine

    function message(self) result(detail)
        class(parametric_model), intent(in) :: self
        character(:), allocatable :: detail
        detail=''
        if (.not.self%err%ok.and.allocated(self%diagnostic)) detail=self%diagnostic
    end function


    !> Model-local handles are positive and stable across renames. Zero
    !! denotes an unknown name. Import returns a map into the receiving model.
    integer function model_id(self,name) result(id)
        class(parametric_model), intent(in) :: self
        character(*), intent(in) :: name
        id=self%names%find(name)
    end function

    function model_name(self,id) result(name)
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: id
        character(:), allocatable :: name
        name=''
        if (id>0.and.id<=self%count) name=self%names%label(id)
    end function

    !> Return direct inputs and consumers without walking the rest of the model.
    subroutine dependencies(self,name,inputs,users)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        integer, optional, allocatable, intent(out) :: inputs(:),users(:)
        integer :: id
        id=self%id(name)
        if (id==0) then
            call fail(self,'Unknown definition '//trim(name))
            return
        end if
        associate(item=>self%nodes(id))
            if (present(inputs)) inputs=item%rule%parents
            if (present(users)) then
                allocate(users(item%users%count))
                if (size(users)>0) users=item%users%ids(:size(users))
            end if
        end associate
    end subroutine

    !> Renaming changes the design revision, never the evaluated result.
    subroutine rename_definition(self,name,new_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,new_name
        integer :: id,other,i,j

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        id=self%id(name)
        other=self%id(new_name)
        if (id==0) then
            call fail(self,'Unknown definition '//trim(name))
            return
        end if
        if (other/=0.and.other/=id) then
            call fail(self,'Name already in use '//trim(new_name))
            return
        end if
        if (len_trim(new_name)==0.or.index(new_name,' ')==1.or. &
            (self%nodes(id)%rule%op==scalar.and..not.valid_parameter_name(new_name))) then
            call fail(self,'Invalid name '//trim(new_name))
            return
        end if
        if (self%name(id)==new_name) return
        call self%names%rename(id,new_name)
        if (self%nodes(id)%rule%op==scalar) then
            do i=1,self%nodes(id)%users%count
                associate(args=>self%nodes(self%nodes(id)%users%ids(i))%rule%args)
                    do j=1,size(args)
                        call remap_expression(args(j),self%names,0,id)
                    end do
                end associate
            end do
        end if
        self%generation=self%generation+1
    end subroutine

    !> Freeze a named selection at its exact current value. Reusing the
    !! same selector operation and name explicitly attaches it again.
    subroutine detach(self,name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        type(edit) :: change
        integer :: id

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        id=self%id(name)
        if (id==0) then
            call fail(self,'Unknown reference '//trim(name))
            return
        end if
        associate(rule=>self%nodes(id)%rule)
            if (rule%detached) return
            select case(rule%op)
            case(end_face,boundary,point,instance,work_frame)
                if (rule%source==0) return
            case default
                call fail(self,'Detach a face, boundary, point, instance or linked frame.')
                return
            end select
            change%id=id
            allocate(change%rule)
            change%rule%op=rule%op
            change%rule%detached=.true.
            allocate(change%rule%parents(0),change%rule%args(0))
        end associate
        call exchange_rule(self,change)
        self%generation=self%generation+1
    end subroutine

    !> Set the model length unit before construction. Changing display units
    !! later must never rescale an existing design.
    subroutine set_length_unit(self,unit)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: unit
        real(rk) :: scale
        if (.not.self%err%ok) return
        scale=length_scale(unit)
        if (scale<0) then
            call fail(self,'Choose mm, cm, m, in, ft or unitless.')
        else if (self%count/=0.and.self%scale/=scale) then
            call fail(self,'Choose the model unit before adding definitions.')
        else
            self%scale=scale
            self%unit=unit
            if (scale==0) self%unit=''
        end if
    end subroutine

    subroutine reserve(self,needed)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: needed
        type(node), allocatable :: grown(:)
        type(quantity), allocatable :: numbers(:)
        integer :: i,capacity

        capacity=0
        if (allocated(self%nodes)) capacity=size(self%nodes)
        if (needed<=capacity) return
        capacity=max(16,needed,2*capacity)
        allocate(grown(capacity),numbers(capacity))
        do i=1,self%count
            call move_alloc(self%nodes(i)%rule,grown(i)%rule)
            call move_alloc(self%nodes(i)%output,grown(i)%output)
            call move_alloc(self%nodes(i)%users%ids,grown(i)%users%ids)
            grown(i)%users%count=self%nodes(i)%users%count
            grown(i)%revision=self%nodes(i)%revision
            grown(i)%editing=self%nodes(i)%editing
        end do
        if (self%count>0) numbers(:self%count)=self%numbers(:self%count)
        call move_alloc(grown,self%nodes)
        call move_alloc(numbers,self%numbers)
    end subroutine

    subroutine set_parameter(self,name,formula)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,formula
        call self%set_parameters([name],[formula])
    end subroutine

    !> Commit a batch atomically. References can point to any member of
    !! the batch, regardless of the order in which the caller supplies it.
    subroutine set_parameters(self,names,formulas)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: names(:),formulas(:)
        type(edit), allocatable :: edits(:)
        integer :: i,id,old_count
        character(:), allocatable :: error

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        if (size(names)/=size(formulas).or.size(names)==0) then
            call fail(self,'Supply a name and a definition for each parameter.')
            return
        end if
        old_count=self%count
        allocate(edits(size(names)))
        error=''
        do i=1,size(names)
            if (.not.valid_parameter_name(names(i))) then
                error='Invalid parameter name '//trim(names(i))
                exit
            end if
            id=self%names%find(names(i))
            if (id==0) then
                call reserve(self,self%count+1)
                call self%names%insert(names(i),id)
                self%count=id
            else if (self%nodes(id)%editing) then
                error='Repeated parameter '//trim(names(i))
                exit
            else if (self%nodes(id)%rule%op/=scalar) then
                error='Name already belongs to a feature '//trim(names(i))
                exit
            end if
            self%nodes(id)%editing=.true.
            edits(i)%id=id
        end do
        if (len(error)==0) then
            do i=1,size(edits)
                id=edits(i)%id
                if (id<=old_count) then
                    if (allocated(self%nodes(id)%rule%args(1)%text)) then
                        if (self%nodes(id)%rule%args(1)%text==formulas(i)) cycle
                    end if
                end if
                allocate(edits(i)%rule)
                call compile_inputs(self,edits(i)%rule,[formulas(i)],error)
                if (len(error)/=0) then
                    error=trim(names(i))//' - '//error
                    exit
                end if
            end do
        end if
        do i=1,size(edits)
            if (edits(i)%id/=0) self%nodes(edits(i)%id)%editing=.false.
        end do
        call finish_edit(self,edits,old_count,error)
    end subroutine

    subroutine compile_inputs(self,rule,formulas,error)
        class(parametric_model), intent(inout) :: self
        type(definition), intent(inout) :: rule
        character(*), intent(in) :: formulas(:)
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: refs(:)
        type(id_list) :: parents
        integer :: i,j,id

        error=''
        allocate(rule%args(size(formulas)))
        if (rule%source/=0) call parents%append(rule%source)
        do i=1,size(formulas)
            call compile_expression(formulas(i),self%names,self%scale,rule%args(i),refs,error)
            if (len(error)/=0) return
            do j=1,size(refs)
                id=refs(j)
                if (allocated(self%nodes(id)%rule)) then
                    if (self%nodes(id)%rule%op/=scalar) then
                        error='Expected a numerical parameter instead of '//self%names%label(id)
                        return
                    end if
                end if
                call parents%append(id)
            end do
        end do
        call unique_parents(self,parents)
        allocate(rule%parents(parents%count))
        if (parents%count>0) rule%parents=parents%ids(:parents%count)
    end subroutine

    ! Use the inactive sort markers to coalesce repeated operands in linear time.
    subroutine unique_parents(self,parents)
        class(parametric_model), intent(inout) :: self
        type(id_list), intent(inout) :: parents
        integer :: i,id,n
        if (parents%count<2) return
        n=0
        do i=1,parents%count
            id=parents%ids(i)
            if (self%nodes(id)%pending==0) cycle
            self%nodes(id)%pending=0
            n=n+1
            parents%ids(n)=id
        end do
        parents%count=n
        do i=1,n
            self%nodes(parents%ids(i))%pending=-1
        end do
    end subroutine

    !> Change a driving literal in model units or radians. This low-cost
    !! path cannot accidentally replace an expression with its evaluated value.
    subroutine set_value(self,name,value)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), intent(in) :: value
        integer :: id
        type(edit) :: change(1)
        character(:), allocatable :: error

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        id=self%names%find(name)
        if (id==0.or..not.ieee_is_finite(value)) then
            call fail(self,'Supply a known parameter and a finite value.')
            return
        end if
        if (self%nodes(id)%rule%op/=scalar) then
            call fail(self,'Expected a numerical parameter '//trim(name))
            return
        end if
        if (.not.self%nodes(id)%rule%args(1)%editable) then
            call fail(self,'Edit the expression or its driving parameters for '//trim(name))
            return
        end if
        if (value==self%numbers(id)%value) return
        change(1)%id=id
        allocate(change(1)%rule)
        allocate(change(1)%rule%args(1),change(1)%rule%parents(0))
        call replace_literal(change(1)%rule%args(1),quantity(value,self%numbers(id)%powers))
        error=''
        call finish_edit(self,change,self%count,error)
    end subroutine

    !> Return an exact positive integer suitable for cell or instance counts.
    subroutine get_count(self,name,count)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        integer, intent(out) :: count
        integer :: powers(2)
        real(rk) :: value

        count=0
        if (.not.self%err%ok) return
        call self%get_parameter(name,value,powers=powers)
        if (.not.self%err%ok) return
        if (any(powers/=0).or.value<1.or.value/=aint(value).or.value>=real(huge(1),rk)+1.0_rk) then
            call fail(self,'Expected a positive integer count for '//trim(name))
            return
        end if
        count=int(value)
    end subroutine

    !> Retrieve a value in model units and optionally its expression and
    !! dimensional exponents (length, angle). Angles use radians.
    subroutine get_parameter(self,name,value,formula,powers)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), intent(out) :: value
        character(:), allocatable, optional, intent(out) :: formula
        integer, optional, intent(out) :: powers(2)
        character(80) :: text
        integer :: id
        id=self%names%find(name)
        if (id>0) then
            if (self%nodes(id)%rule%op==scalar) then
                value=self%numbers(id)%value
                if (present(formula)) then
                    if (allocated(self%nodes(id)%rule%args(1)%text)) then
                        formula=self%nodes(id)%rule%args(1)%text
                    else
                        write(text,'(g0)') value
                        formula=trim(text)
                        if (self%numbers(id)%powers(1)==1) formula=formula//' '//trim(self%unit)
                        if (self%numbers(id)%powers(2)==1) formula=formula//' rad'
                    end if
                end if
                if (present(powers)) powers=self%numbers(id)%powers
                return
            end if
        end if
        value=0
        if (present(formula)) formula=''
        if (present(powers)) powers=0
        call fail(self,'Unknown parameter '//trim(name))
    end subroutine


    !> Register a reusable working frame, or follow the local frame at
    !! another output (for example a point anchored to a planar face).
    subroutine set_frame(self,name,frame,source)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: source
        call define_feature(self,name,work_frame,[character(1) ::],frame,source)
    end subroutine

    subroutine get_frame(self,name,frame)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        type(coordinate_frame), intent(out) :: frame
        integer :: id
        id=self%id(name)
        if (id>0) then
            if (allocated(self%nodes(id)%output).and.self%nodes(id)%rule%op/=pattern) then
                frame=self%nodes(id)%output%frame
                return
            end if
        end if
        call fail(self,'Expected one working frame for '//trim(name))
    end subroutine

    !> Select a parametric side by meaning, independent of display order.
    !! A volume supplies a face, a surface an edge and a curve an endpoint.
    subroutine define_boundary(self,name,source,side)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source,side
        integer :: index
        index=connection_side(side,3)
        if (index==0) index=connection_side(side,1)
        call define_feature(self,name,boundary,[character(1) ::],source=source,selector=index)
    end subroutine

    !> Anchor to normalized coordinates in the actual active knot domains.
    subroutine define_point(self,name,source,parameters)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        real(rk), intent(in) :: parameters(:)
        call define_feature(self,name,point,[character(1) ::],source=source,parameters=parameters)
    end subroutine

    subroutine get_point(self,name,xyz)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), intent(out) :: xyz(3)
        integer :: id
        id=self%id(name)
        if (id>0) then
            if (any(self%nodes(id)%rule%op==[point,boundary])) then
                if (dimension(self%nodes(id)%output)==0) then
                    xyz=self%nodes(id)%output%frame%origin
                    return
                end if
            end if
        end if
        xyz=0
        call fail(self,'Expected a point named '//trim(name))
    end subroutine

    !> A pattern stores a placement rule. Only explicitly named instances
    !! materialize geometry, even for very large copy counts.
    subroutine define_pattern(self,name,source,placement)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        type(geometry_pattern), intent(in) :: placement
        call define_feature(self,name,pattern,[character(1) ::],source=source,placement=placement)
    end subroutine

    subroutine define_instance(self,name,source,index)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: index
        call define_feature(self,name,instance,[character(1) ::],source=source,selector=index)
    end subroutine

    !> Supply a fixed frame or a named frame that follows its definition.
    !! Lengths can be literals, named parameters or complete expressions.
    subroutine define_rectangle(self,name,width,height,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,width,height
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        character(max(len(width),len(height))) :: formulas(2)
        formulas(1)=width
        formulas(2)=height
        call define_feature(self,name,rectangle,formulas,frame,frame_name)
    end subroutine

    subroutine define_circle(self,name,radius,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,radius
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        call define_feature(self,name,circle,[radius],frame,frame_name)
    end subroutine

    subroutine define_box(self,name,width,depth,height,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,width,depth,height
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        character(max(len(width),len(depth),len(height))) :: formulas(3)
        formulas(1)=width
        formulas(2)=depth
        formulas(3)=height
        call define_feature(self,name,box,formulas,frame,frame_name)
    end subroutine

    !> The signed distance follows the source frame's local Z axis.
    subroutine define_extrusion(self,name,source,distance)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source,distance
        call define_feature(self,name,extrusion,[distance],source=source)
    end subroutine

    !> Retain a reference to the final W face of a solid extrusion.
    subroutine define_end_face(self,name,source)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        call define_feature(self,name,end_face,[character(1) ::],source=source)
    end subroutine

    subroutine define_feature(self,name,op,formulas,frame,source,selector,parameters,placement)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,formulas(:)
        integer, intent(in) :: op
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: source
        integer, optional, intent(in) :: selector
        real(rk), optional, intent(in) :: parameters(:)
        type(geometry_pattern), optional, intent(in) :: placement
        type(edit) :: change(1)
        character(:), allocatable :: error
        integer :: old_count,id,parent

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        if (len_trim(name)==0.or.index(name,' ')==1) then
            call fail(self,'Choose a feature name without leading spaces.')
            return
        end if
        id=self%names%find(name)
        if (id/=0) then
            if (self%nodes(id)%rule%op/=op) then
                call fail(self,'Name belongs to another operation '//trim(name))
                return
            end if
        end if
        allocate(change(1)%rule)
        associate(rule=>change(1)%rule)
            rule%op=op
            if (present(selector)) rule%selector=selector
            if (present(parameters)) then
                if (size(parameters)<1.or.size(parameters)>3) then
                    call fail(self,'Specify one parameter per direction.')
                    return
                end if
                rule%selector=size(parameters)
                rule%parameters(:size(parameters))=parameters
            end if
            if (present(placement)) rule%placement=placement
            if (present(frame).and.present(source)) then
                call fail(self,'Choose either a fixed or a linked frame.')
                return
            end if
            if (present(frame)) then
                if (.not.frame%valid()) then
                    call fail(self,'Use a finite right-handed coordinate frame.')
                    return
                end if
                rule%frame=frame
            end if
            if (present(source)) then
                parent=self%names%find(source)
                if (parent==0) then
                    call fail(self,'Unknown feature '//trim(source))
                    return
                end if
                if (self%nodes(parent)%rule%op==scalar) then
                    call fail(self,'Expected source geometry for '//trim(name))
                    return
                end if
                rule%source=parent
            end if
            call compile_inputs(self,rule,formulas,error)
            if (len(error)/=0) then
                call fail(self,trim(name)//' - '//error)
                return
            end if
            if (id/=0) then
                if (same_inputs(self%nodes(id)%rule,rule)) return
            end if
        end associate
        old_count=self%count
        if (id==0) then
            call reserve(self,old_count+1)
            call self%names%insert(name,id)
            self%count=id
        end if
        change(1)%id=id
        call finish_edit(self,change,old_count,error)
    end subroutine

    logical function same_inputs(a,b)
        type(definition), intent(in) :: a,b
        integer :: i
        same_inputs=.false.
        if (a%source/=b%source.or.size(a%args)/=size(b%args).or.a%detached) return
        if (a%selector/=b%selector.or.any(a%parameters/=b%parameters)) return
        if (allocated(a%placement)) then
            associate(x=>a%placement,y=>b%placement)
                if (x%mode/=y%mode.or.x%copies/=y%copies.or.x%spacing/=y%spacing.or.x%angle/=y%angle) return
                if (any(x%origin/=y%origin).or.any(x%direction/=y%direction)) return
            end associate
        end if
        if (any(a%frame%origin/=b%frame%origin).or.any(a%frame%axes/=b%frame%axes)) return
        do i=1,size(a%args)
            if (a%args(i)%text/=b%args(i)%text) return
        end do
        same_inputs=.true.
    end function

    ! Each distinct input has one reverse edge. Exchanging a definition again undoes the rewire.
    subroutine exchange_rule(self,change)
        class(parametric_model), intent(inout) :: self
        type(edit), intent(inout) :: change
        type(definition), allocatable :: old
        integer :: id,i
        logical :: rewire
        id=change%id
        call move_alloc(self%nodes(id)%rule,old)
        call move_alloc(change%rule,self%nodes(id)%rule)
        call move_alloc(old,change%rule)
        rewire=.true.
        if (allocated(change%rule).and.allocated(self%nodes(id)%rule)) then
            associate(before=>change%rule%parents,after=>self%nodes(id)%rule%parents)
                if (size(before)==size(after)) rewire=any(before/=after)
            end associate
        end if
        if (.not.rewire) return
        if (allocated(change%rule)) then
            do i=1,size(change%rule%parents)
                call self%nodes(change%rule%parents(i))%users%remove(id)
            end do
        end if
        if (allocated(self%nodes(id)%rule)) then
            do i=1,size(self%nodes(id)%rule%parents)
                call self%nodes(self%nodes(id)%rule%parents(i))%users%append(id)
            end do
        end if
    end subroutine

    subroutine finish_edit(self,edits,old_count,error)
        class(parametric_model), intent(inout) :: self
        type(edit), intent(inout) :: edits(:)
        integer, value, intent(in) :: old_count
        character(:), allocatable, intent(inout) :: error
        type(id_list) :: affected
        integer :: i,id
        if (len(error)==0) then
            do i=1,size(edits)
                if (.not.allocated(edits(i)%rule)) cycle
                id=edits(i)%id
                call exchange_rule(self,edits(i))
                self%nodes(id)%editing=.true.
                self%nodes(id)%pending=0
                call affected%append(id)
            end do
            if (affected%count==0) return
            call regenerate(self,affected,error)
            do i=1,affected%count
                self%nodes(affected%ids(i))%pending=-1
                self%nodes(affected%ids(i))%editing=.false.
            end do
            if (len(error)==0) then
                self%generation=self%generation+1
                return
            end if
            do i=size(edits),1,-1
                if (allocated(edits(i)%rule).or.edits(i)%id>old_count) call exchange_rule(self,edits(i))
            end do
        end if
        call self%names%truncate(old_count)
        self%count=old_count
        self%evaluated=0
        self%rebuilt=0
        call fail(self,error)
    end subroutine

    ! Collect the downstream closure and sort only that subgraph. Neither
    ! discovery nor the cycle check recurses on the length of a dependency chain.
    subroutine regeneration_order(self,affected,order,error)
        class(parametric_model), intent(inout) :: self
        type(id_list), intent(inout) :: affected
        integer, allocatable, intent(out) :: order(:)
        character(:), allocatable, intent(out) :: error
        integer :: i,j,id,child,parent,ready
        error=''
        i=1
        do while(i<=affected%count)
            id=affected%ids(i)
            associate(users=>self%nodes(id)%users)
                do j=1,users%count
                    child=users%ids(j)
                    if (self%nodes(child)%pending>=0) cycle
                    self%nodes(child)%pending=0
                    call affected%append(child)
                end do
            end associate
            i=i+1
        end do
        allocate(order(affected%count))
        ready=0
        do i=1,affected%count
            id=affected%ids(i)
            associate(item=>self%nodes(id))
                do j=1,size(item%rule%parents)
                    parent=item%rule%parents(j)
                    if (self%nodes(parent)%pending>=0) item%pending=item%pending+1
                end do
                if (item%pending==0) then
                    ready=ready+1
                    order(ready)=id
                end if
            end associate
        end do
        i=1
        do while(i<=ready)
            associate(users=>self%nodes(order(i))%users)
                do j=1,users%count
                    child=users%ids(j)
                    self%nodes(child)%pending=self%nodes(child)%pending-1
                    if (self%nodes(child)%pending==0) then
                        ready=ready+1
                        order(ready)=child
                    end if
                end do
            end associate
            i=i+1
        end do
        if (ready==affected%count) return
        do i=1,affected%count
            id=affected%ids(i)
            if (self%nodes(id)%pending>0) then
                error='Circular dependency affecting '//self%names%label(id)
                return
            end if
        end do
    end subroutine

    subroutine regenerate(self,affected,error)
        class(parametric_model), intent(inout) :: self
        type(id_list), intent(inout) :: affected
        character(:), allocatable, intent(out) :: error
        type(previous_result), allocatable :: saved(:)
        type(geometry), allocatable :: output
        integer, allocatable :: order(:)
        integer :: i,j,id
        type(quantity) :: value

        call regeneration_order(self,affected,order,error)
        if (len(error)/=0) return
        allocate(saved(size(order)))
        do i=1,size(order)
            id=order(i)
            associate(item=>self%nodes(id))
                saved(i)%revision=item%revision
                saved(i)%number=self%numbers(id)
                if (item%rule%detached) then
                    ! A restored snapshot already owns its exact geometry.
                    item%revision=self%generation+1
                    cycle
                end if
                if (item%rule%op==scalar) then
                    call evaluate_expression(item%rule%args(1),self%numbers,value,error)
                    if (len(error)/=0) exit
                    self%numbers(id)=value
                else
                    call build_output(self,id,output,error)
                    if (len(error)/=0) exit
                    if (.not.allocated(output)) cycle
                    if (allocated(item%output).and.item%users%count>0) then
                        if (dimension(item%output)/=dimension(output)) then
                            error='Changing output dimension would invalidate existing references.'
                            exit
                        end if
                    end if
                    call move_alloc(item%output,saved(i)%output)
                    call move_alloc(output,item%output)
                    if (dimension(item%output)>0) self%rebuilt=self%rebuilt+1
                end if
                item%revision=self%generation+1
            end associate
        end do
        if (len(error)==0) then
            self%evaluated=size(order)
            return
        end if
        error=self%names%label(id)//' - '//error
        do j=1,i-1
            id=order(j)
            if (self%nodes(id)%revision<=self%generation) cycle
            self%nodes(id)%revision=saved(j)%revision
            self%numbers(id)=saved(j)%number
            call move_alloc(saved(j)%output,self%nodes(id)%output)
        end do
    end subroutine


    integer function dimension(body) result(n)
        type(geometry), intent(in) :: body
        n=0
        if (allocated(body%curve)) n=1
        if (allocated(body%surface)) n=2
        if (allocated(body%volume)) n=3
    end function

    ! Map fractions to active knot spans. A stored side never depends on
    ! tessellation, display order or a nearest-point tolerance.
    subroutine domain(body,axis,lo,hi,wrapped)
        type(geometry), intent(in) :: body
        integer, intent(in) :: axis
        real(rk), intent(out) :: lo,hi
        logical, intent(out) :: wrapped

        select case(dimension(body))
        case(1)
            associate(c=>body%curve)
                lo=c%get_knot(c%get_degree()+1)
                hi=c%get_knot(c%get_nc()+1)
                wrapped=c%get_parameter_wrapping()
            end associate
        case(2)
            associate(s=>body%surface)
                lo=s%get_knot(axis,s%get_degree(axis)+1)
                hi=s%get_knot(axis,s%get_nc(axis)+1)
                wrapped=s%get_parameter_wrapping(axis)
            end associate
        case(3)
            associate(v=>body%volume)
                lo=v%get_knot(axis,v%get_degree(axis)+1)
                hi=v%get_knot(axis,v%get_nc(axis)+1)
                wrapped=v%get_parameter_wrapping(axis)
            end associate
        case default
            lo=0
            hi=0
            wrapped=.false.
        end select
    end subroutine

    subroutine locate_point(body,parameters,xyz,error)
        type(geometry), intent(in) :: body
        real(rk), intent(in) :: parameters(:)
        real(rk), intent(out) :: xyz(3)
        character(:), allocatable, intent(out) :: error
        real(rk) :: t(3),lo,hi
        real(rk), allocatable :: position(:)
        integer :: i
        logical :: wrapped

        error='Specify one coordinate in [0,1] per parametric axis.'
        if (size(parameters)/=dimension(body).or.size(parameters)==0) return
        if (.not.all(ieee_is_finite(parameters))) return
        if (any(parameters<0).or.any(parameters>1)) return
        do i=1,size(parameters)
            call domain(body,i,lo,hi,wrapped)
            t(i)=(1-parameters(i))*lo+parameters(i)*hi
        end do
        select case(size(parameters))
        case(1)
            position=body%curve%cmp_Xg(t(1))
        case(2)
            position=body%surface%cmp_Xg(t(:2))
        case(3)
            position=body%volume%cmp_Xg(t)
        case default
            return
        end select
        error='The selected point is unavailable.'
        if (size(position)/=3) return
        if (.not.all(ieee_is_finite(position))) return
        xyz=position
        error=''
    end subroutine

    subroutine select_boundary(body,side,output,error)
        type(geometry), intent(in) :: body
        integer, intent(in) :: side
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        integer :: axis,n
        real(rk) :: lo,hi,normal(3),corner(2)
        real(rk), allocatable :: dx(:),origin(:)
        logical :: ok,wrapped

        n=dimension(body)
        error='Missing boundary. Choose a valid U, V or W side.'
        if (side<1.or.side>2*n) return
        axis=(side+1)/2
        if (n<3) then
            call domain(body,axis,lo,hi,wrapped)
            error='A wrapped seam has no distinct exterior sides.'
            if (wrapped) return
        end if
        error=''
        select case(n)
        case(1)
            call locate_point(body,[real(side-1,rk)],output%frame%origin,error)
        case(2)
            output%curve=body%surface%slice(axis,merge(lo,hi,mod(side,2)==1))
        case(3)
            call body%volume%outward_face_normal(side,normal,ok,output%surface)
            error='Cannot establish a unique outward frame for this face.'
            if (.not.ok) return
            call domain(output,1,corner(1),hi,wrapped)
            call domain(output,2,corner(2),hi,wrapped)
            origin=output%surface%cmp_Xg(corner)
            dx=output%surface%cmp_Xg(corner,[1,0])
            if (size(origin)/=3.or.size(dx)/=3) return
            call make_coordinate_frame(origin,dx,normal,output%frame,ok)
            if (ok) error=''
        case default
            error='Expected a curve, surface or volume.'
        end select
    end subroutine

    subroutine place_instance(self,parent,index,output,error)
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: parent,index
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        real(rk) :: linear(3,3),offset(3),pivot(3)

        error='Select a pattern and one of its additional copies.'
        if (self%nodes(parent)%rule%op/=pattern) return
        associate(rule=>self%nodes(parent)%rule)
            call pattern_placement(rule%placement,index,linear,offset,pivot,error)
            if (len(error)/=0) return
            ! Copy just the selected shape. The source's input dimensions
            ! belong to its own rebuild key, never to the instance.
            associate(source=>self%nodes(rule%source)%output)
                if (allocated(source%curve)) then
                    output%curve=source%curve
                    call apply_pattern_placement(output%curve,rule%placement,index,error)
                else if (allocated(source%surface)) then
                    output%surface=source%surface
                    call apply_pattern_placement(output%surface,rule%placement,index,error)
                else
                    output%volume=source%volume
                    call apply_pattern_placement(output%volume,rule%placement,index,error)
                end if
            end associate
            associate(frame=>output%frame)
                frame%origin=matmul(linear,frame%origin-pivot)+pivot+offset
                frame%axes=matmul(linear,frame%axes)
                if (rule%placement%mode==mirror_copy) frame%axes(:,2)=-frame%axes(:,2)
                if (.not.frame%valid()) error='The placed frame is invalid.'
            end associate
        end associate
    end subroutine

    !> Reuse Core's exact constructors. An unchanged derived dimension
    !! (for example a clamped radius) can keep its existing geometry.
    subroutine build_output(self,id,output,error)
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: id
        type(geometry), allocatable, intent(out) :: output
        character(:), allocatable, intent(out) :: error
        type(quantity) :: q
        real(rk) :: lengths(3),vector(3),linear(3,3),offset(3),pivot(3)
        integer :: i,parent
        logical :: changed,valid
        real(rk), parameter :: zero(3)=0.0_rk

        error=''
        lengths=0
        associate(item=>self%nodes(id),rule=>self%nodes(id)%rule)
            do i=1,size(rule%args)
                call evaluate_expression(rule%args(i),self%numbers,q,error)
                if (len(error)/=0) return
                if (q%powers(2)/=0.or.q%powers(1)<0.or.q%powers(1)>1) then
                    error='Expected a length in model units.'
                    return
                end if
                if (q%value==0.or.(q%value<0.and.rule%op/=extrusion)) then
                    error='Use positive dimensions or a nonzero signed extrusion distance.'
                    return
                end if
                lengths(i)=q%value
            end do
            parent=rule%source
            changed=item%editing.or..not.allocated(item%output)
            if (parent>0) changed=changed.or.self%nodes(parent)%revision>self%generation
            if (.not.changed) then
                if (all(lengths==item%output%lengths)) return
            end if
            allocate(output)
            output%frame=rule%frame
            output%lengths=lengths
            if (parent>0) then
                if (self%nodes(parent)%rule%op==pattern.and.rule%op/=instance) then
                    error='Ambiguous pattern reference. Select one instance by index.'
                    return
                end if
                if (any(rule%op==[rectangle,circle,box]).and.self%nodes(parent)%rule%op/=work_frame) then
                    error='Use a named working frame for placement.'
                    return
                end if
                output%frame=self%nodes(parent)%output%frame
            end if
            select case(rule%op)
            case(work_frame)
                return
            case(point)
                call locate_point(self%nodes(parent)%output,rule%parameters(:rule%selector),output%frame%origin,error)
                return
            case(boundary)
                call select_boundary(self%nodes(parent)%output,rule%selector,output,error)
                if (len(error)/=0.or.dimension(output)==0) return
            case(pattern)
                if (dimension(self%nodes(parent)%output)==0) then
                    error='Choose a curve, surface or volume as the pattern source.'
                    return
                end if
                call pattern_placement(rule%placement,rule%placement%copies,linear,offset,pivot,error)
                return
            case(instance)
                call place_instance(self,parent,rule%selector,output,error)
                if (len(error)/=0) return
            case(rectangle)
                allocate(output%surface)
                call output%surface%set_tetragon(lengths(1:2),[2,2],frame=output%frame)
            case(circle)
                allocate(output%curve)
                call output%curve%set_circle(zero,lengths(1),frame=output%frame)
            case(box)
                allocate(output%volume)
                call output%volume%set_hexahedron(lengths,[2,2,2],frame=output%frame)
            case(extrusion)
                vector=lengths(1)*output%frame%axes(:,3)
                associate(profile=>self%nodes(parent)%output)
                    if (allocated(profile%curve)) then
                        output%surface=extrude(profile%curve,vector)
                    else if (allocated(profile%surface)) then
                        if (self%nodes(parent)%rule%op==extrusion.or.self%nodes(parent)%rule%op==instance) then
                            call profile%surface%plane_normal(offset,valid)
                            if (.not.valid) then
                                error='Extrusion needs a planar surface.'
                                return
                            end if
                        end if
                        output%volume=extrude(profile%surface,vector)
                    else
                        error='Extrusion needs a planar curve or surface in its working frame.'
                        return
                    end if
                end associate
            case(end_face)
                associate(body=>self%nodes(parent)%output)
                    if (.not.allocated(body%volume).or.self%nodes(parent)%rule%op/=extrusion) then
                        error='Choose an extruded volume for its end face.'
                        return
                    end if
                    ! Extrusion uses [0,1] along W, including signed distances.
                    output%surface=body%volume%slice(3,1.0_rk)
                    output%frame%origin=body%frame%origin+body%lengths(1)*body%frame%axes(:,3)
                end associate
            case default
                error='Unsupported construction operation.'
                return
            end select
        end associate
        valid=.false.
        if (allocated(output%curve)) valid=output%curve%err%ok.and.output%curve%is_valid()
        if (allocated(output%surface)) valid=output%surface%err%ok.and.output%surface%is_valid()
        if (allocated(output%volume)) valid=output%volume%err%ok.and.output%volume%is_valid()
        if (.not.valid) error='Construction returned invalid NURBS geometry.'
    end subroutine

    !> Return independent native geometry for the existing direct API.
    subroutine get_curve(self,name,curve)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        type(nurbs_curve), intent(out) :: curve
        integer :: id
        id=self%names%find(name)
        if (id>0) then
            if (allocated(self%nodes(id)%output)) then
                if (allocated(self%nodes(id)%output%curve)) then
                    curve=self%nodes(id)%output%curve
                    return
                end if
            end if
        end if
        call fail(self,'Expected a curve named '//trim(name))
    end subroutine

    subroutine get_surface(self,name,surface)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        type(nurbs_surface), intent(out) :: surface
        integer :: id
        id=self%names%find(name)
        if (id>0) then
            if (allocated(self%nodes(id)%output)) then
                if (allocated(self%nodes(id)%output%surface)) then
                    surface=self%nodes(id)%output%surface
                    return
                end if
            end if
        end if
        call fail(self,'Expected a surface named '//trim(name))
    end subroutine

    subroutine get_volume(self,name,volume)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        type(nurbs_volume), intent(out) :: volume
        integer :: id
        id=self%names%find(name)
        if (id>0) then
            if (allocated(self%nodes(id)%output)) then
                if (allocated(self%nodes(id)%output%volume)) then
                    volume=self%nodes(id)%output%volume
                    return
                end if
            end if
        end if
        call fail(self,'Expected a volume named '//trim(name))
    end subroutine

    !> Revision of a named result (zero if absent) or the complete design.
    integer(int64) function revision(self,name)
        class(parametric_model), intent(in) :: self
        character(*), optional, intent(in) :: name
        integer :: id
        revision=self%generation
        if (.not.present(name)) return
        id=self%names%find(name)
        revision=0
        if (id>0) revision=self%nodes(id)%revision
    end function

    !> Work committed by the last setter, excluding rolled back attempts.
    subroutine statistics(self,evaluated,rebuilt)
        class(parametric_model), intent(in) :: self
        integer, intent(out) :: evaluated,rebuilt
        evaluated=self%evaluated
        rebuilt=self%rebuilt
    end subroutine

    !> Write a native Core checkpoint to a caller-owned unformatted stream.
    !! Active rules are stored once in handle order. No tessellation, adjacency
    !! lists or derived geometry are saved. Only detached outputs need NURBS data.
    subroutine write_design(self,unit)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: unit
        integer :: i,j,status
        character(:), allocatable :: label,formula
        real(rk) :: value

        if (.not.self%err%ok) return
        write(unit,iostat=status) signature,storage_size(0.0_rk),precision(0.0_rk),self%unit,self%count
        do i=1,self%count
            if (status/=0) exit
            label=self%name(i)
            associate(rule=>self%nodes(i)%rule)
                write(unit,iostat=status) len(label),label,rule%op,rule%source,rule%selector,merge(1,0,rule%detached)
            end associate
        end do
        do i=1,self%count
            if (status/=0) exit
            associate(rule=>self%nodes(i)%rule)
                if (rule%detached) then
                    call write_snapshot(unit,self%nodes(i)%output,status)
                    cycle
                end if
                if (rule%source==0.and.rule%op/=scalar) then
                    write(unit,iostat=status) rule%frame%origin,rule%frame%axes
                else if (rule%op==point) then
                    write(unit,iostat=status) rule%parameters
                else if (rule%op==pattern) then
                    write(unit,iostat=status) rule%placement
                end if
                if (status/=0) exit
                do j=1,size(rule%args)
                    if (status/=0) exit
                    if (allocated(rule%args(j)%text)) then
                        formula=rule%args(j)%text
                    else
                        call self%get_parameter(self%name(i),value,formula)
                    end if
                    write(unit,iostat=status) len(formula),formula
                end do
            end associate
        end do
        if (status/=0) call fail(self,'Could not write the design stream.')
    end subroutine

    !> Read into an empty model, or import with an optional prefix. Source
    !! handles are mapped to destination handles in id_map. Never bind a
    !! missing reference to a similarly named definition in the destination.
    subroutine read_design(self,unit,prefix,id_map)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: unit
        character(*), optional, intent(in) :: prefix
        integer, allocatable, optional, intent(out) :: id_map(:)
        type(parametric_model) :: incoming
        type(edit), allocatable :: changes(:)
        character(:), allocatable :: error,label,base
        integer :: old_count,i,j,id,n,last

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        call decode_design(incoming,unit,error)
        if (len(error)/=0) then
            call fail(self,error)
            return
        end if
        old_count=self%count
        n=incoming%count
        if (old_count>0.and.self%scale/=incoming%scale) then
            call fail(self,'Import requires matching model units.')
            return
        end if
        base=''
        if (present(prefix)) base=trim(prefix)
        do i=1,n
            label=base//incoming%name(i)
            if (self%id(label)/=0.or.index(label,' ')==1) then
                call fail(self,'Choose a distinct name prefix for '//label)
                return
            end if
            if (incoming%nodes(i)%rule%op==scalar.and..not.valid_parameter_name(label)) then
                call fail(self,'Invalid imported parameter name '//label)
                return
            end if
        end do
        if (n>shiftr(huge(n),1)-old_count) then
            call fail(self,'Too many definitions for this model.')
            return
        end if
        last=old_count+n
        call reserve(self,last)
        allocate(changes(n))
        do i=1,n
            call self%names%insert(base//incoming%name(i),id)
            changes(i)%id=id
            call move_alloc(incoming%nodes(i)%rule,changes(i)%rule)
            call move_alloc(incoming%nodes(i)%output,self%nodes(id)%output)
        end do
        self%count=last
        if (old_count>0.or.len(base)>0) then
            do i=1,n
                associate(rule=>changes(i)%rule)
                    if (rule%source>0) rule%source=rule%source+old_count
                    rule%parents=rule%parents+old_count
                    do j=1,size(rule%args)
                        call remap_expression(rule%args(j),self%names,old_count)
                    end do
                end associate
            end do
        end if
        call finish_edit(self,changes,old_count,error)
        if (.not.self%err%ok) then
            do i=old_count+1,last
                if (allocated(self%nodes(i)%output)) deallocate(self%nodes(i)%output)
                self%nodes(i)%revision=0
            end do
            return
        end if
        self%unit=incoming%unit
        self%scale=incoming%scale
        if (present(id_map)) id_map=[(old_count+i,i=1,n)]
    end subroutine

    ! Validate string sizes against the remaining stream before allocation.
    logical function fits_stream(unit,n)
        integer, intent(in) :: unit
        integer(int64), intent(in) :: n
        integer(int64) :: bytes,pos
        integer :: status
        inquire(unit=unit,size=bytes,pos=pos,iostat=status)
        fits_stream=.false.
        if (status==0) fits_stream=n>=0.and.bytes-pos+1>=n
    end function

    subroutine read_text(unit,text,status)
        integer, intent(in) :: unit
        character(:), allocatable, intent(out) :: text
        integer, intent(out) :: status
        integer :: n

        read(unit,iostat=status) n
        if (status/=0) return
        status=1
        if (n<1.or..not.fits_stream(unit,int(n,int64))) return
        allocate(character(n) :: text,stat=status)
        if (status==0) read(unit,iostat=status) text
        if (status/=0) return
    end subroutine

    subroutine decode_design(model,unit,error)
        type(parametric_model), intent(out) :: model
        integer, intent(in) :: unit
        character(:), allocatable, intent(out) :: error
        character(len(signature)) :: header
        character(:), allocatable :: label
        integer :: n,i,op,source,selector,frozen,id,status,bits,digits

        error='Invalid or incomplete design stream.'
        read(unit,iostat=status) header,bits,digits,model%unit,n
        if (status/=0) return
        if (header/=signature.or.bits/=storage_size(0.0_rk).or.digits/=precision(0.0_rk)) return
        model%scale=length_scale(model%unit)
        if (model%scale<0.or.n<0.or.n>shiftr(huge(n),1)) return
        if (.not.fits_stream(unit,5_int64*n*(storage_size(n)/8))) return
        do i=1,n
            call read_text(unit,label,status)
            if (status/=0) return
            if (index(label,' ')==1.or.model%id(label)/=0) return
            read(unit,iostat=status) op,source,selector,frozen
            if (status/=0) return
            if (op<scalar.or.op>instance.or.source<0.or.source>n.or.frozen<0.or.frozen>1) return
            if (op==scalar.and.(source/=0.or..not.valid_parameter_name(label))) return
            if (frozen==1) then
                if (source/=0.or..not.any(op==[end_face,boundary,point,work_frame,instance])) return
            else
                if (source==0.and.any(op==[extrusion,end_face,boundary,point,pattern,instance])) return
                if (op==point.and.(selector<1.or.selector>3)) return
            end if
            call reserve(model,i)
            call model%names%insert(label,id)
            model%count=id
            allocate(model%nodes(i)%rule)
            associate(rule=>model%nodes(i)%rule)
                rule%op=op
                rule%source=source
                rule%selector=selector
                rule%detached=frozen==1
            end associate
        end do
        do i=1,n
            call decode_rule(model,i,unit,error)
            if (len(error)/=0) return
        end do
        error=''
    end subroutine

    subroutine decode_rule(model,id,unit,error)
        type(parametric_model), intent(inout) :: model
        integer, intent(in) :: id,unit
        character(:), allocatable, intent(out) :: error
        type(expression) :: text(3)
        integer, parameter :: arity(*)=[1,2,1,3,1,0,0,0,0,0,0]
        integer :: i,n,status,width
        character(:), allocatable :: formulas(:)

        error='Invalid definition of '//model%name(id)
        associate(rule=>model%nodes(id)%rule)
            if (rule%detached) then
                allocate(rule%parents(0),rule%args(0),model%nodes(id)%output)
                call read_snapshot(unit,rule%op,model%nodes(id)%output,status)
                if (status==0) error=''
                return
            end if
            if (rule%source>0) then
                if (model%nodes(rule%source)%rule%op==scalar) return
            else if (rule%op/=scalar) then
                read(unit,iostat=status) rule%frame%origin,rule%frame%axes
                if (status/=0) return
                if (.not.rule%frame%valid()) return
            end if
            if (rule%op==point) then
                read(unit,iostat=status) rule%parameters
                if (status/=0) return
            end if
            if (rule%op==pattern) then
                allocate(rule%placement)
                read(unit,iostat=status) rule%placement
                if (status/=0) return
            end if
            n=arity(rule%op)
            width=1
            do i=1,n
                call read_text(unit,text(i)%text,status)
                if (status/=0) return
                width=max(width,len(text(i)%text))
            end do
            allocate(character(width) :: formulas(n))
            do i=1,n
                formulas(i)=text(i)%text
            end do
            call compile_inputs(model,rule,formulas,error)
        end associate
    end subroutine

    ! Only a detached reference owns its shape. Reconstruct it with the
    ! standard NURBS setters so invalid knots and weights are rejected.
    subroutine write_snapshot(unit,body,status)
        integer, intent(in) :: unit
        type(geometry), intent(in) :: body
        integer, intent(out) :: status
        real(rk), allocatable :: controls(:,:),weights(:),u(:),v(:),w(:)
        integer :: degree(3),nc(3),n
        logical :: wrap(3)

        n=dimension(body)
        write(unit,iostat=status) body%frame%origin,body%frame%axes,n
        if (status/=0.or.n==0) return
        select case(n)
        case(1)
            associate(c=>body%curve)
                nc(1)=c%get_nc()
                degree(1)=c%get_degree()
                wrap(1)=c%get_parameter_wrapping()
                u=c%get_knot()
                controls=c%get_Xc()
                weights=c%get_Wc()
            end associate
        case(2)
            associate(s=>body%surface)
                nc(:2)=s%get_nc()
                degree(:2)=s%get_degree()
                wrap(:2)=s%get_parameter_wrapping([1,2])
                u=s%get_knot(1)
                v=s%get_knot(2)
                controls=s%get_Xc()
                weights=s%get_Wc()
            end associate
        case(3)
            associate(b=>body%volume)
                nc=b%get_nc()
                degree=b%get_degree()
                wrap=b%get_parameter_wrapping([1,2,3])
                u=b%get_knot(1)
                v=b%get_knot(2)
                w=b%get_knot(3)
                controls=b%get_Xc()
                weights=b%get_Wc()
            end associate
        case default
            status=1
            return
        end select
        write(unit,iostat=status) nc(:n),degree(:n),wrap(:n),size(weights),controls,weights,u
        if (status==0.and.n>=2) write(unit,iostat=status) v
        if (status==0.and.n==3) write(unit,iostat=status) w
        if (status/=0) return
    end subroutine

    subroutine read_snapshot(unit,op,body,status)
        integer, intent(in) :: unit,op
        type(geometry), intent(out) :: body
        integer, intent(out) :: status
        real(rk), allocatable :: controls(:,:),weights(:),u(:),v(:),w(:)
        integer :: degree(3),nc(3),n,nw,i,knots(3),count
        logical :: wrap(3),valid
        integer(int64) :: reals

        read(unit,iostat=status) body%frame%origin,body%frame%axes,n
        if (status/=0) return
        status=1
        if (.not.body%frame%valid().or.n<0.or.n>3) return
        if (op==end_face.and.n/=2.or.op==boundary.and.n>2.or.op==instance.and.n==0) return
        if (any(op==[point,work_frame]).and.n/=0) return
        if (n==0) then
            status=0
            return
        end if
        read(unit,iostat=status) nc(:n),degree(:n),wrap(:n),nw
        if (status/=0) return
        status=1
        knots=0
        count=1
        do i=1,n
            if (nc(i)<1.or.nc(i)>shiftr(huge(n),1).or.degree(i)<0.or.degree(i)>=nc(i)) return
            if (count>huge(count)/nc(i)) return
            count=count*nc(i)
            knots(i)=nc(i)+degree(i)+1
        end do
        if (nw/=0.and.nw/=count) return
        reals=3_int64*count+nw+sum(int(knots,int64))
        if (.not.fits_stream(unit,reals*(storage_size(0.0_rk)/8))) return
        allocate(controls(count,3),stat=status)
        if (status==0) allocate(weights(nw),stat=status)
        if (status==0) allocate(u(knots(1)),stat=status)
        if (status==0) allocate(v(knots(2)),stat=status)
        if (status==0) allocate(w(knots(3)),stat=status)
        if (status/=0) return
        read(unit,iostat=status) controls,weights,u,v,w
        if (status/=0) return
        if (nw==0) deallocate(weights)
        select case(n)
        case(1)
            allocate(body%curve)
            call body%curve%set(u,controls,weights,degree(1),wrap(1))
            valid=body%curve%is_valid()
        case(2)
            allocate(body%surface)
            call body%surface%set(u,v,controls,weights,degree(:2),wrap(:2))
            valid=body%surface%is_valid()
        case(3)
            allocate(body%volume)
            call body%volume%set(u,v,w,controls,weights,degree,wrap)
            valid=body%volume%is_valid()
        case default
            valid=.false.
        end select
        if (.not.valid) status=1
    end subroutine
end module forcad_model
