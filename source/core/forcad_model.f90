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
module forcad_model
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fordebug, only: debug
    use forcad_kinds, only: rk
    use forcad_parameters, only: name_index, expression, quantity, compile_expression, evaluate_expression, &
        length_scale, valid_parameter_name, replace_literal
    use forcad_utils, only: coordinate_frame
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume
    use forcad_nurbs_construction, only: extrude
    implicit none
    private
    public :: parametric_model

    integer, parameter :: scalar=1, rectangle=2, circle=3, box=4, extrusion=5, end_face=6

    type :: id_list
        integer, allocatable :: ids(:)
        integer :: count=0
    contains
        procedure :: append
        procedure :: remove
    end type

    type :: definition
        integer :: op=scalar, source=0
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
        class(parametric_model), intent(in) :: self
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
        allocate(rule%parents(parents%count))
        if (parents%count>0) rule%parents=parents%ids(:parents%count)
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

    !> Register a profile in a fixed working frame. Inputs can be literal
    !! lengths, named parameters or complete expressions.
    subroutine define_rectangle(self,name,width,height,frame)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,width,height
        type(coordinate_frame), optional, intent(in) :: frame
        character(max(len(width),len(height))) :: formulas(2)
        formulas(1)=width
        formulas(2)=height
        call define_feature(self,name,rectangle,formulas,frame)
    end subroutine

    subroutine define_circle(self,name,radius,frame)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,radius
        type(coordinate_frame), optional, intent(in) :: frame
        call define_feature(self,name,circle,[radius],frame)
    end subroutine

    subroutine define_box(self,name,width,depth,height,frame)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,width,depth,height
        type(coordinate_frame), optional, intent(in) :: frame
        character(max(len(width),len(depth),len(height))) :: formulas(3)
        formulas(1)=width
        formulas(2)=depth
        formulas(3)=height
        call define_feature(self,name,box,formulas,frame)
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

    subroutine define_feature(self,name,op,formulas,frame,source)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,formulas(:)
        integer, intent(in) :: op
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: source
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
        if (a%source/=b%source.or.size(a%args)/=size(b%args)) return
        if (any(a%frame%origin/=b%frame%origin).or.any(a%frame%axes/=b%frame%axes)) return
        do i=1,size(a%args)
            if (a%args(i)%text/=b%args(i)%text) return
        end do
        same_inputs=.true.
    end function

    ! Each reference has a matching reverse edge, including repeated uses
    ! of one parameter. Exchanging a definition again undoes the rewire.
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
                if (item%rule%op==scalar) then
                    call evaluate_expression(item%rule%args(1),self%numbers,value,error)
                    if (len(error)/=0) exit
                    self%numbers(id)=value
                else
                    call build_output(self,id,output,error)
                    if (len(error)/=0) exit
                    if (.not.allocated(output)) cycle
                    call move_alloc(item%output,saved(i)%output)
                    call move_alloc(output,item%output)
                    self%rebuilt=self%rebuilt+1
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

    !> Reuse Core's exact constructors. An unchanged derived dimension
    !! (for example a clamped radius) can keep its existing geometry.
    subroutine build_output(self,id,output,error)
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: id
        type(geometry), allocatable, intent(out) :: output
        character(:), allocatable, intent(out) :: error
        type(quantity) :: q
        real(rk) :: lengths(3),vector(3)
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
            if (parent>0) output%frame=self%nodes(parent)%output%frame
            select case(rule%op)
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
                    else if (allocated(profile%surface).and.self%nodes(parent)%rule%op/=extrusion) then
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
end module forcad_model
